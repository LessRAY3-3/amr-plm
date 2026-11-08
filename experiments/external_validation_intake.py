#!/usr/bin/env python3
"""Accession-only intake audit; never reads AST values or computes performance.

Raw responses are immutable and checksummed. A missing match is deliberately not
an independence verdict: patient identity and sequence comparisons are separate.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ACCESSION = re.compile(r"(?:SAM[NED][A-Z]?\d+|[SED]R[RSX]\d+|GC[AF]_\d+\.\d+)")
FIELDS = ["run_accession", "sample_accession", "secondary_sample_accession", "study_accession"]
BV_FIELDS = ('genome_id,genome_name,biosample_accession,assembly_accession,'
             'bioproject_accession,sra_accession,collection_date,collection_year')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def aliases(record):
    # Do not use study accessions or strain names as proof of sample identity.
    return set(ACCESSION.findall(" ".join(str(record.get(k, "")) for k in (
        "biosample_accession", "assembly_accession", "sra_accession", "run_accession",
        "sample_accession", "secondary_sample_accession"))))


def load_bvbrc(root):
    records = {}
    pagination = defaultdict(list)
    for path in sorted((root / "raw/bvbrc").glob("bvbrc_*.json")):
        if ".source." in path.name:
            continue
        source = json.loads(path.with_suffix(".source.json").read_text())
        if sha(path) != source["sha256"]:
            raise ValueError(f"source hash mismatch: {path}")
        rows = json.loads(path.read_text())
        taxon, offset = path.stem.split('_')[1:]
        headers = {k.lower(): v for k, v in source['headers'].items()}
        total = int(headers['content-range'].split('/')[-1])
        pagination[taxon].append((int(offset), len(rows), total))
        for row in rows:
            key = row["genome_id"]
            if key in records:
                raise ValueError(f"duplicate genome across pages: {key}")
            records[key] = row
    if not records:
        raise ValueError("no BV-BRC metadata")
    for taxon in ('562', '573'):
        pages = sorted(pagination[taxon])
        next_offset = 0
        totals = set()
        for offset, size, total in pages:
            if offset != next_offset:
                raise ValueError(f'gap in BV-BRC pagination: {taxon}')
            next_offset += size
            totals.add(total)
        if len(totals) != 1 or next_offset != next(iter(totals)):
            raise ValueError(f'incomplete or changing BV-BRC total: {taxon}')
    return records


def fetch_bvbrc(root):
    dest = root / 'raw/bvbrc'
    dest.mkdir(parents=True, exist_ok=True)
    for taxon in (562, 573):
        offset = 0
        while offset <= 500_000:
            path = dest / f'bvbrc_{taxon}_{offset}.json'
            meta_path = path.with_suffix('.source.json')
            url = (f'https://www.bv-brc.org/api/genome/?eq(taxon_lineage_ids,{taxon})'
                   f'&select({BV_FIELDS})&sort(+genome_id)&limit(10000,{offset})')
            if path.exists():
                meta = json.loads(meta_path.read_text())
                if meta['url'] != url or meta['sha256'] != sha(path):
                    raise ValueError('resume source mismatch')
                rows = json.loads(path.read_text())
            else:
                req = urllib.request.Request(url, headers={'Accept': 'application/json'})
                with urllib.request.urlopen(req, timeout=90) as response:
                    data = response.read(30_000_001)
                    headers = dict(response.headers)
                if len(data) > 30_000_000:
                    raise ValueError('BV-BRC response exceeds size limit')
                rows = json.loads(data)
                if not isinstance(rows, list) or len(rows) > 10_000:
                    raise ValueError('unexpected BV-BRC response')
                with path.open('xb') as stream:
                    stream.write(data)
                meta_path.write_text(json.dumps({'url': url, 'sha256': sha(path),
                    'utc': datetime.now(timezone.utc).isoformat(), 'bytes': len(data),
                    'headers': headers}, indent=2) + '\n')
            print(taxon, offset, len(rows), flush=True)
            if len(rows) < 10_000:
                break
            offset += len(rows)
        else:
            raise ValueError('BV-BRC pagination exceeds safety limit')
    load_bvbrc(root)


def read_csv(path, delimiter=","):
    with Path(path).open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def write_csv(path, records, fields):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)


def resolve_ena(root, old_ids, records):
    # Some BV-BRC biosample_accession fields contain ERS/SRS, not SAM accessions.
    # Resolve by accession type, never by the non-emptiness of the field name.
    already_mapped = set()
    for path in (root / "raw/ena_aliases").glob("*.tsv"):
        meta = json.loads(path.with_suffix(".source.json").read_text())
        if sha(path) != meta['sha256']:
            raise ValueError(f"ENA hash mismatch: {path}")
        for row in read_csv(path, "\t"):
            ids = aliases(row)
            if any(a.startswith('SAM') for a in ids):
                already_mapped.update(ids)
    wanted = sorted({a for g in old_ids for a in aliases(records.get(g, {}))
                     if not any(v.startswith('SAM') for v in aliases(records.get(g, {})))
                     and not (aliases(records.get(g, {})) & already_mapped)
                     and re.fullmatch(r"[SED]R[RS]\d+", a)})
    dest = root / "raw/ena_aliases"
    dest.mkdir(parents=True, exist_ok=True)
    for start in range(0, len(wanted), 75):
        batch = wanted[start:start + 75]
        query = " OR ".join(f'{"run_accession" if a[2] == "R" else "secondary_sample_accession"}="{a}"'
                            for a in batch)
        url = "https://www.ebi.ac.uk/ena/portal/api/search?" + urllib.parse.urlencode({
            "result": "read_run", "query": query, "fields": ",".join(FIELDS),
            "format": "tsv", "limit": "0"})
        path = dest / f"query_{hashlib.sha256(url.encode()).hexdigest()[:16]}.tsv"
        meta_path = path.with_suffix(".source.json")
        if path.exists():
            meta = json.loads(meta_path.read_text())
            if meta["url"] != url or meta["sha256"] != sha(path):
                raise ValueError(f"resume contract changed: {path}")
            continue
        for attempt in range(3):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "amr-plm-intake/1"})
                with urllib.request.urlopen(req, timeout=45) as response:
                    data = response.read(20_000_001)
                if len(data) > 20_000_000:
                    raise ValueError("unexpected response size")
                reader = csv.DictReader(io.StringIO(data.decode()), delimiter="\t")
                if reader.fieldnames != FIELDS:
                    raise ValueError(f"unexpected ENA schema: {reader.fieldnames}")
                rows = list(reader)
                # Reject unrelated records rather than silently accepting a broad query.
                if any(not (aliases(row) & set(batch)) for row in rows):
                    raise ValueError("ENA response contains unrequested identifiers")
                with path.open("xb") as stream:
                    stream.write(data)
                meta_path.write_text(json.dumps({"url": url, "requested": batch,
                    "utc": datetime.now(timezone.utc).isoformat(), "sha256": sha(path),
                    "rows": len(rows)}, indent=2) + "\n")
                print(start, len(batch), len(rows), flush=True)
                break
            except (OSError, ValueError) as error:
                if attempt == 2:
                    raise RuntimeError(f"failed batch {start}: {error}") from error
                time.sleep(1 + attempt)


def build_report(root, old_ids, records, feasibility, output):
    output.mkdir(parents=True, exist_ok=False)
    alias_rows = []
    for path in sorted((root / "raw/ena_aliases").glob("*.tsv")):
        meta = json.loads(path.with_suffix(".source.json").read_text())
        if sha(path) != meta["sha256"]:
            raise ValueError(f"ENA hash mismatch: {path}")
        alias_rows.extend(read_csv(path, "\t"))
    expansion = defaultdict(set)
    for row in alias_rows:
        ids = aliases(row)
        for key in ids:
            expansion[key].update(ids)
    index = defaultdict(set)
    old_rows = []
    for genome in sorted(old_ids):
        row = records.get(genome, {})
        direct = aliases(row)
        extended = direct | {v for key in direct for v in expansion[key]}
        for key in extended:
            index[key].add(genome)
        biosamples = {v for v in extended if v.startswith("SAM")}
        old_rows.append({"genome_id": genome, "genome_name": row.get("genome_name", ""),
            "biosamples": ";".join(sorted(biosamples)), "all_accessions": ";".join(sorted(extended)),
            "status": "BIOSAMPLE_MAPPED" if biosamples else "ACCESSION_ONLY" if extended
                      else "NO_PUBLIC_ACCESSION", "metadata_present": genome in records})
    write_csv(output / "historical_crosswalk.csv", old_rows, list(old_rows[0]))
    cohorts = []
    candidate_rows = []
    for study in ("PRJEB39943", "PRJEB51224", "PRJEB10018"):
        data = read_csv(feasibility / f"{study}.tsv", "\t")
        samples = defaultdict(list)
        for row in data:
            samples[row["sample_accession"]].append(row)
        for sample, rows in sorted(samples.items()):
            ids = set().union(*(aliases(row) for row in rows))
            hits = set().union(*(index.get(key, set()) for key in ids))
            candidate_rows.append({"study": study, "sample_accession": sample,
                "species": rows[0]["scientific_name"], "runs": ";".join(sorted({r['run_accession'] for r in rows})),
                "old_genome_ids": ";".join(sorted(hits)),
                "status": "EXCLUDE_KNOWN_EXPOSURE" if hits else "NO_DIRECT_MATCH_PENDING_SEQUENCE_AND_IDENTITY",
                "sequence_overlap_checked": False, "independent_accepted": False})
        current = [r for r in candidate_rows if r['study'] == study]
        cohorts.append({"study": study, "n_samples": len(current),
            "direct_overlap": sum(bool(r['old_genome_ids']) for r in current),
            "ecoli_samples": sum(r['species'] == 'Escherichia coli' for r in current),
            "ecoli_direct_overlap": sum(r['species'] == 'Escherichia coli' and bool(r['old_genome_ids']) for r in current)})
    write_csv(output / "candidate_identity_screen.csv", candidate_rows, list(candidate_rows[0]))
    report = {"utc": datetime.now(timezone.utc).isoformat(), "n_public_bvbrc": len(records),
        "n_historical": len(old_ids), "metadata_mapped": sum(g in records for g in old_ids),
        "identity_status": dict(Counter(r['status'] for r in old_rows)), "cohorts": cohorts,
        "independent_cohort_accepted": False, "sequence_overlap_checked": False,
        "ast_linkage_complete": False, "performance_computed": False,
        "meaning": "Accession screen only; negative match is not evidence of independent sampling."}
    (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    inputs = sorted((root / 'raw').rglob('*')) + sorted(feasibility.glob('*.tsv')) + [feasibility / 'historical_exposure_genomes.csv']
    (output / "input_hashes.json").write_text(json.dumps({str(p): sha(p) for p in inputs if p.is_file()}, indent=2) + "\n")
    print(json.dumps(report, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=['fetch-bvbrc', 'resolve', 'report'])
    parser.add_argument('--root', type=Path, default=Path('results/external_validation_20261108'))
    parser.add_argument('--feasibility', type=Path, default=Path('results/external_validation_feasibility_20261108'))
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if args.command == 'fetch-bvbrc':
        fetch_bvbrc(args.root)
        return
    records = load_bvbrc(args.root)
    old_ids = {r['genome_id'] for r in read_csv(args.feasibility / 'historical_exposure_genomes.csv')}
    if args.command == 'resolve':
        resolve_ena(args.root, old_ids, records)
    else:
        build_report(args.root, old_ids, records, args.feasibility, args.output or args.root / 'identity_audit')


if __name__ == '__main__':
    main()
