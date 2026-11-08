#!/usr/bin/env python3
"""Screen completed external genomes against the verified historical panel.

Reports exact assembly-content matches separately from Mash near relatives.
Does not assert patient independence or screen all historical exposure samples.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

from external_sequence_fingerprints import fingerprint


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1024*1024), b""):
            h.update(b)
    return h.hexdigest()


def record_pair(seen, reference_index, query_index, ref, query, distance, pvalue):
    """Require each Cartesian reference/query pair exactly once, not only a total count."""
    if (ref not in reference_index or query not in query_index or
            not math.isfinite(distance) or not math.isfinite(pvalue) or
            not (0 <= distance <= 1 and 0 <= pvalue <= 1)):
        raise ValueError("unexpected identity or invalid Mash statistic")
    slot = query_index[query] * len(reference_index) + reference_index[ref]
    if seen[slot]:
        raise ValueError("duplicate Mash reference/query pair")
    seen[slot] = 1


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--calling", type=Path, required=True)
    ap.add_argument("--historical", type=Path, required=True)
    ap.add_argument("--sketch", type=Path, required=True)
    ap.add_argument("--mash", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--expected-historical", type=int, choices=(13555, 22866), default=13555)
    ap.add_argument("--expected-external", type=int, default=762)
    args = ap.parse_args()
    qc = json.loads((args.calling / "genome_qc.json").read_text())
    if (args.expected_external < 1 or len(qc) != args.expected_external
            or len({r["genome_id"] for r in qc}) != args.expected_external
            or len({r["sample_alias"] for r in qc}) != args.expected_external):
        raise ValueError("external sequence set incomplete")
    with args.historical.open() as f:
        old = list(csv.DictReader(f))
    if len(old) != args.expected_historical or len({r["genome_id"] for r in old}) != args.expected_historical:
        raise ValueError("historical fingerprint panel incomplete")
    args.out.mkdir(parents=True, exist_ok=False)
    historical = {}
    for row in old:
        historical.setdefault(row["canonical_sha256"], []).append(row["genome_id"])
    external, by_alias = [], {}
    for row in qc:
        path = args.calling / "genomes" / (row["sample_alias"] + ".fna")
        if sha(path) != row["sha256"]:
            raise ValueError("external file changed")
        f = fingerprint(path.read_bytes())
        external.append(dict(row, canonical_sha256=f["canonical_sha256"],
                             exact_historical_matches=";".join(historical.get(f["canonical_sha256"], []))))
        by_alias[row["sample_alias"]] = row["genome_id"]
    input_list = args.out / "query_inputs.list"
    input_list.write_text("".join(str(args.calling / "genomes" / (r["sample_alias"]+".fna"))+"\n" for r in qc))
    prefix = args.out / "query"
    cmd = [str(args.mash), "sketch", "-l", str(input_list), "-k", "21", "-s", "1000", "-p", "4", "-o", str(prefix)]
    with (args.out / "sketch.log").open("w") as log:
        subprocess.run(cmd, check=True, stdout=log, stderr=log)
    cmd_dist = [str(args.mash), "dist", "-p", "4", str(args.sketch), str(prefix.with_suffix(".msh"))]
    nearest, counts, pairs = {}, {}, 0
    reference_index = {r["genome_id"]: i for i, r in enumerate(old)}
    query_index = {r["genome_id"]: i for i, r in enumerate(qc)}
    seen = bytearray(len(old) * len(qc))
    with (args.out / "near_pairs.tsv").open("w") as near, (args.out / "dist.log").open("w") as log:
        near.write("historical_genome\texternal_genome\tmash_distance\tp_value\tshared_hashes\n")
        proc = subprocess.Popen(cmd_dist, stdout=subprocess.PIPE, stderr=log, text=True)
        for line in proc.stdout:
            reference, query, distance, pvalue, shared = line.rstrip().split("\t")
            ref, q = Path(reference).stem, by_alias[Path(query).stem]
            d, p = float(distance), float(pvalue)
            record_pair(seen, reference_index, query_index, ref, q, d, p)
            pairs += 1
            if q not in nearest or (d, ref) < (nearest[q][0], nearest[q][1]):
                nearest[q] = (d, ref, p, shared)
            if d <= .01 and p <= 1e-5:
                counts[q] = counts.get(q, 0) + 1
                near.write(f"{ref}\t{q}\t{distance}\t{pvalue}\t{shared}\n")
        if proc.wait() != 0:
            raise RuntimeError("Mash distance failed")
    if pairs != len(qc)*len(old) or set(nearest) != {r["genome_id"] for r in qc}:
        raise ValueError("pairwise comparison incomplete")
    rows = []
    for row in external:
        d, ref, p, shared = nearest[row["genome_id"]]
        rows.append(dict(**row, nearest_historical_genome=ref, nearest_mash_distance=d,
                         nearest_pvalue=p, nearest_shared_hashes=shared,
                         near_historical_count=counts.get(row["genome_id"], 0)))
    with (args.out / "sample_screen.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    summary = dict(n_external=len(qc), n_historical=len(old), n_pairs=pairs,
                   n_exact_assembly_matches=sum(bool(r["exact_historical_matches"]) for r in rows),
                   n_near_historical_candidates=len(counts),
                   independent_validation_passed=False,
                   scope=("all22866_historical_manifest_ids_latest_files; earlier_versions_and_patient_independence_require_separate_audit"
                          if len(old) == 22866 else
                          "13502_development_plus53_unmapped_historical; not_all22866_exposure"),
                   mash_version=subprocess.check_output([str(args.mash), "--version"], text=True).strip(),
                   k=21, sketch_size=1000, near_distance_max=.01, near_pvalue_max=1e-5,
                   commands=[cmd, cmd_dist], historical_fingerprint_sha256=sha(args.historical),
                   historical_sketch_sha256=sha(args.sketch), query_sketch_sha256=sha(prefix.with_suffix(".msh")),
                   screen_sha256=sha(args.out / "sample_screen.csv"))
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
