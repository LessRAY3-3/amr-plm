#!/usr/bin/env python3
"""H2 generalization: recover the NON-beta-lactam acquired space from the raw
per-genome AMRFinder reports, and extract its observed protein sequences.

``scripts/05_amrfinder_call.py`` (load_variant_rows) keeps only ``bla*`` symbols
and point mutations when it turns the per-genome reports into
``data/processed/amrfinder_variants.csv`` / ``audit_v3/gene_inventory.csv``.
Every downstream presence and embedding channel is therefore blind to the
acquired non-bla space (aac/aph/ant/aadA, sul, dfr, qnr, ...) *by construction*,
not because those genomes lack the genes. The raw reports survived on the
calling machine (``~/bvbrc_assemblies/amrfinder/<genome_id>.tsv``), so the
non-bla calls are recovered here by re-parsing — re-calling is never needed.

subcommands
  aggregate : reports -> locus-level TSV. Emits every ``Type == AMR`` row
              (acquired protein calls AND chromosomal point mutations) with the
              14号 ``call_kind`` vocabulary extended by one new value,
              ``acquired_amr_protein``:
                is_point & is_bla -> bla_promoter_point
                is_point          -> chromosomal_point
                is_bla            -> bla_protein
                else              -> acquired_amr_protein
              ``feature_eligible`` and ``sequence_id`` follow the 14号 rules
              exactly (coverage >= 90, method not PARTIAL/INTERNAL_STOP;
              sequence_id = genome|contig|start|stop|symbol), so the bla rows of
              this table are byte-comparable with the frozen inventory and the
              re-parse can be cross-checked instead of trusted.
  extract   : locus TSV + ``<genome_id>.fna`` -> observed CDS read at the report
              coordinates, reverse-complemented on the minus strand and
              translated with the bacterial code; a locus is emitted only when
              the translated length equals the report's ``Target length``
              (35号 cross-check). Nothing is substituted from a reference allele.
  selfcheck : pure-logic assertions on synthetic inputs; reads no file.

Only the standard library is used, so both subcommands run with the plain
system python3 wherever the assemblies live (win4070).

Usage (on the machine holding ~/bvbrc_assemblies):
  python3 scripts/37_nonbla_amr_calls.py aggregate \
      --raw-dir ~/bvbrc_assemblies --out /tmp/nonbla_calls.tsv
  python3 scripts/37_nonbla_amr_calls.py extract \
      --raw-dir ~/bvbrc_assemblies --calls /tmp/nonbla_calls.tsv \
      --symbols /tmp/sxt_symbols.txt --out /tmp/nonbla_proteins.fa \
      --manifest /tmp/nonbla_proteins_manifest.tsv
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

REQUIRED_COLUMNS = [
    "Contig id", "Start", "Stop", "Strand", "Element symbol", "Element name",
    "Type", "Subclass", "Class", "Method", "Target length",
    "Reference sequence length", "% Coverage of reference",
    "% Identity to reference", "Alignment length",
    "Closest reference accession",
]
OPTIONAL_COLUMNS = ["Protein id", "Subtype", "HMM accession"]
CALL_COLUMNS = [
    "genome_id", "contig", "start", "stop", "strand", "gene_symbol",
    "element_name", "element_subtype", "class", "subclass", "method",
    "target_length", "reference_length", "coverage", "identity",
    "alignment_length", "closest_reference_accession", "protein_id",
    "is_bla", "is_point", "call_kind", "feature_eligible", "sequence_id",
]
MANIFEST_COLUMNS = [
    "sequence_id", "genome_id", "contig", "start", "stop", "strand",
    "gene_symbol", "class", "subclass", "method", "call_kind",
    "nt_length", "aa_length", "target_length_report", "coverage_report",
    "identity_report", "closest_reference_accession", "protein_sha256",
    "status", "reason",
]
# NCBI translation table 11: its sense codons are identical to the standard
# code and every translation here is gated on length == report Target length,
# so alternative start codons never enter (same reasoning as 35号).
STANDARD_CODE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L",
    "CTA": "L", "CTG": "L", "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "TCT": "S", "TCC": "S",
    "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A",
    "GCA": "A", "GCG": "A", "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N",
    "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R",
    "CGA": "R", "CGG": "R", "AGA": "R", "AGG": "R", "AGT": "S", "AGC": "S",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
AA20 = set("ACDEFGHIKLMNPQRSTVWY")
ELIGIBLE_MIN_COVERAGE = 90.0


def sha256_bytes(data: bytes) -> str:
    import hashlib

    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    import hashlib

    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_sidecar(path: Path) -> str:
    digest = sha256_file(path)
    Path(str(path) + ".sha256").write_text(f"{digest}  {path.name}\n")
    return digest


def open_maybe_gzip(path: Path):
    path = Path(path)
    if str(path.name).endswith(".gz"):
        return gzip.open(path, "rt", newline="")
    return open(path, newline="")


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def translate_cds(cds: str) -> str:
    """Table-11 translation with the terminal stop dropped; raises on anything
    that is not a clean observed protein (3'5号 rule)."""
    if len(cds) % 3:
        raise ValueError(f"CDS length {len(cds)} is not a multiple of 3")
    codons = [cds[i:i + 3] for i in range(0, len(cds), 3)]
    aas: list[str] = []
    for idx, codon in enumerate(codons):
        aa = STANDARD_CODE.get(codon)
        if aa is None:
            raise ValueError(f"ambiguous or unknown codon {codon!r} at index {idx}")
        if aa == "*":
            if idx == len(codons) - 1:
                break
            raise ValueError(f"internal stop at codon {idx + 1}")
        aas.append(aa)
    return "".join(aas)


def classify_row(symbol: str, subtype: str, method: str) -> dict:
    """call_kind / flags / feature eligibility from one report row (pure)."""
    is_bla = str(symbol).lower().startswith("bla")
    is_point = ("point" in str(subtype).lower()) or str(method).lower().startswith("point")
    if is_point:
        call_kind = "bla_promoter_point" if is_bla else "chromosomal_point"
    elif is_bla:
        call_kind = "bla_protein"
    else:
        call_kind = "acquired_amr_protein"
    return {"is_bla": int(is_bla), "is_point": int(is_point), "call_kind": call_kind}


def feature_eligible(coverage: str, method: str) -> bool:
    """14号 rule verbatim: coverage >= 90 and method not PARTIAL/INTERNAL_STOP."""
    text = str(method).upper()
    if "PARTIAL" in text or "INTERNAL_STOP" in text:
        return False
    try:
        return float(coverage) >= ELIGIBLE_MIN_COVERAGE
    except (TypeError, ValueError):
        return False


def sequence_id(genome_id: str, contig: str, start: str, stop: str, symbol: str) -> str:
    return "|".join([str(genome_id), str(contig), str(start), str(stop), str(symbol)])


def parse_report(path: Path, genome_id: str) -> tuple[list[dict], list[str]]:
    """All Type==AMR rows of one report, in the CALL_COLUMNS vocabulary."""
    rows: list[dict] = []
    notes: list[str] = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        missing = [c for c in REQUIRED_COLUMNS if c not in idx]
        if missing:
            raise ValueError(f"{path.name} missing columns: {missing}")
        for line in fh:
            if not line.strip():
                continue
            v = line.rstrip("\n").split("\t")

            def get(col: str, default: str = "NA") -> str:
                i = idx.get(col)
                if i is None or i >= len(v):
                    return default
                value = v[i]
                return value if value != "" else default

            if get("Type") != "AMR":
                notes.append("non_amr_type")
                continue
            symbol = get("Element symbol")
            subtype = get("Subtype", "")
            method = get("Method")
            kind = classify_row(symbol, subtype, method)
            coverage = get("% Coverage of reference")
            rows.append({
                "genome_id": genome_id,
                "contig": get("Contig id"),
                "start": get("Start"),
                "stop": get("Stop"),
                "strand": get("Strand"),
                "gene_symbol": symbol,
                "element_name": get("Element name"),
                "element_subtype": subtype,
                "class": get("Class"),
                "subclass": get("Subclass"),
                "method": method,
                "target_length": get("Target length"),
                "reference_length": get("Reference sequence length"),
                "coverage": coverage,
                "identity": get("% Identity to reference"),
                "alignment_length": get("Alignment length"),
                "closest_reference_accession": get("Closest reference accession"),
                "protein_id": get("Protein id", ""),
                "is_bla": kind["is_bla"],
                "is_point": kind["is_point"],
                "call_kind": kind["call_kind"],
                "feature_eligible": str(feature_eligible(coverage, method)).lower(),
                "sequence_id": sequence_id(genome_id, get("Contig id"), get("Start"),
                                           get("Stop"), symbol),
            })
    return rows, notes


def cmd_aggregate(args: argparse.Namespace) -> int:
    raw_dir = Path(args.raw_dir).expanduser()
    report_dir = raw_dir / "amrfinder"
    reports = sorted(report_dir.glob("*.tsv"))
    if not reports:
        raise SystemExit(f"no reports under {report_dir}")
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(out_path) + ".tmp")

    start = time.time()
    bad: list[str] = []
    counts: Counter[str] = Counter()
    class_genomes: dict[str, set[str]] = defaultdict(set)
    symbol_genomes: dict[str, set[str]] = defaultdict(set)
    kind_rows: Counter[str] = Counter()
    with open(tmp, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=CALL_COLUMNS, delimiter="\t")
        writer.writeheader()
        for i, tsv in enumerate(reports, 1):
            gid = tsv.stem
            try:
                rows, notes = parse_report(tsv, gid)
            except Exception as exc:  # noqa: BLE001 - fail-closed, recorded
                bad.append(f"{gid}: {exc}")
                continue
            counts["genomes_parsed"] += 1
            counts["non_amr_rows_dropped"] += sum(1 for n in notes if n == "non_amr_type")
            seen_symbol: set[str] = set()
            for r in rows:
                writer.writerow(r)
                counts["rows"] += 1
                kind_rows[r["call_kind"]] += 1
                class_genomes[r["class"]].add(gid)
                if r["call_kind"] == "acquired_amr_protein":
                    seen_symbol.add(r["gene_symbol"])
                    if r["feature_eligible"] == "true":
                        symbol_genomes[r["gene_symbol"]].add(gid)
            counts["genomes_with_acquired_nonbla"] += int(bool(seen_symbol))
            if i % 2000 == 0:
                print(f"[37] {i}/{len(reports)} reports "
                      f"({time.time() - start:.0f}s)", flush=True)

    summary = {
        "generated_by": "scripts/37_nonbla_amr_calls.py aggregate",
        "raw_dir": str(raw_dir),
        "reports_total": len(reports),
        "reports_parsed": counts["genomes_parsed"],
        "reports_unparseable": len(bad),
        "rows": counts["rows"],
        "non_amr_rows_dropped": counts["non_amr_rows_dropped"],
        "genomes_with_acquired_nonbla": counts["genomes_with_acquired_nonbla"],
        "rows_by_call_kind": dict(kind_rows),
        "genomes_by_class": {k: len(v) for k, v in sorted(
            class_genomes.items(), key=lambda kv: -len(kv[1]))},
        "genomes_by_acquired_symbol_top": {k: len(v) for k, v in sorted(
            symbol_genomes.items(), key=lambda kv: -len(kv[1]))[:400]},
        "elapsed_s": round(time.time() - start, 1),
    }
    tmp.replace(out_path)
    out_summary = Path(args.summary) if args.summary else Path(str(out_path) + ".summary.json")
    out_summary.write_text(json.dumps(summary, indent=2) + "\n")
    if bad:
        Path(str(out_summary) + ".unparseable.txt").write_text("\n".join(bad) + "\n")
    print(json.dumps({k: v for k, v in summary.items()
                      if k not in ("genomes_by_acquired_symbol_top",)}, indent=2))
    print(f"[37] wrote {out_path} ({out_path.stat().st_size} bytes)", flush=True)
    return 0


def read_calls(path: Path, symbols: set[str] | None, genomes: set[str] | None,
               call_kinds: set[str] | None) -> list[dict]:
    keep: list[dict] = []
    with open_maybe_gzip(Path(path)) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if symbols is not None and r["gene_symbol"] not in symbols:
                continue
            if genomes is not None and r["genome_id"] not in genomes:
                continue
            if call_kinds is not None and r["call_kind"] not in call_kinds:
                continue
            keep.append(r)
    return keep


def load_list_file(path: Path | None) -> set[str] | None:
    if path is None:
        return None
    items = {line.strip() for line in Path(path).read_text().splitlines()
             if line.strip() and not line.startswith("#")}
    if not items:
        raise SystemExit(f"--{path.name}: empty list file")
    return items


def read_contigs(fna: Path, wanted: set[str]) -> dict[str, str]:
    """Single streaming pass over one assembly; keeps only wanted contigs."""
    seqs: dict[str, list[str]] = {}
    current: str | None = None
    with open(fna) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                current = name if name in wanted else None
                if current is not None:
                    seqs.setdefault(current, [])
                continue
            if current is not None:
                seqs[current].append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}


def extract_one(row: dict, contigs: dict[str, str]) -> tuple[str, str]:
    """Return (protein, nt) or raise ValueError with the exclusion reason."""
    contig = row["contig"]
    if contig not in contigs:
        raise ValueError("contig_not_in_assembly")
    start, stop = int(row["start"]), int(row["stop"])
    if start < 1 or stop < start:
        raise ValueError("bad_interval")
    strand = str(row["strand"]).strip()
    if strand not in ("+", "-"):
        raise ValueError("unknown_strand")
    cds = contigs[contig][start - 1:stop]
    if strand == "-":
        cds = revcomp(cds)
    prot = translate_cds(cds)
    try:
        target = int(float(row["target_length"]))
    except (TypeError, ValueError):
        raise ValueError("target_length_unreadable") from None
    if len(prot) != target:
        raise ValueError(f"length_mismatch:{len(prot)}!={target}")
    if set(prot) - AA20:
        raise ValueError("noncanonical_residue")
    return prot, cds


def cmd_extract(args: argparse.Namespace) -> int:
    raw_dir = Path(args.raw_dir).expanduser()
    symbols = load_list_file(args.symbols)
    genomes = load_list_file(args.genomes)
    kinds = {"acquired_amr_protein"} if args.acquired_only else None
    rows = read_calls(Path(args.calls), symbols, genomes, kinds)
    if args.eligible_only:
        rows = [r for r in rows if r["feature_eligible"] == "true"]
    if not rows:
        raise SystemExit("no loci selected for extraction")
    rows.sort(key=lambda r: r["sequence_id"])
    by_genome: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        by_genome[r["genome_id"]].append(r)
    if args.limit:
        keep: dict[str, list[dict]] = {}
        n = 0
        for gid in sorted(by_genome):
            keep[gid] = by_genome[gid]
            n += len(by_genome[gid])
            if n >= args.limit:
                break
        by_genome = keep

    out_fasta = Path(args.out)
    manifest_path = Path(args.manifest) if args.manifest else None
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    tmp_fasta = Path(str(out_fasta) + ".tmp")
    records: list[tuple[str, str]] = []
    manifest: list[dict] = []
    counts: Counter[str] = Counter()
    start = time.time()
    for i, gid in enumerate(sorted(by_genome), 1):
        fna = raw_dir / f"{gid}.fna"
        if not fna.is_file():
            for r in by_genome[gid]:
                counts["excluded_missing_assembly"] += 1
                manifest.append({**{c: r[c] for c in (
                    "sequence_id", "genome_id", "contig", "start", "stop", "strand",
                    "gene_symbol", "class", "subclass", "method", "call_kind")},
                    "nt_length": "", "aa_length": "", "target_length_report": r["target_length"],
                    "coverage_report": r["coverage"], "identity_report": r["identity"],
                    "closest_reference_accession": r["closest_reference_accession"],
                    "protein_sha256": "", "status": "excluded", "reason": "missing_assembly"})
            continue
        wanted = {r["contig"] for r in by_genome[gid]}
        contigs = read_contigs(fna, wanted)
        for r in by_genome[gid]:
            base = {c: r[c] for c in ("sequence_id", "genome_id", "contig", "start", "stop",
                                      "strand", "gene_symbol", "class", "subclass", "method",
                                      "call_kind")}
            try:
                prot, cds = extract_one(r, contigs)
            except ValueError as exc:
                counts["excluded"] += 1
                manifest.append({**base, "nt_length": "", "aa_length": "",
                                 "target_length_report": r["target_length"],
                                 "coverage_report": r["coverage"],
                                 "identity_report": r["identity"],
                                 "closest_reference_accession": r["closest_reference_accession"],
                                 "protein_sha256": "", "status": "excluded",
                                 "reason": str(exc)})
                continue
            counts["extracted"] += 1
            counts[f"extracted_symbol:{r['gene_symbol']}"] += 1
            records.append((r["sequence_id"], prot))
            manifest.append({**base, "nt_length": len(cds), "aa_length": len(prot),
                             "target_length_report": r["target_length"],
                             "coverage_report": r["coverage"], "identity_report": r["identity"],
                             "closest_reference_accession": r["closest_reference_accession"],
                             "protein_sha256": sha256_bytes(prot.encode()),
                             "status": "ok", "reason": ""})
        if i % 500 == 0:
            print(f"[37] {i}/{len(by_genome)} assemblies "
                  f"({time.time() - start:.0f}s)", flush=True)

    with open(tmp_fasta, "w") as fh:
        for sid, prot in records:
            fh.write(f">{sid}\n{prot}\n")
    tmp_fasta.replace(out_fasta)
    if manifest_path is not None:
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        with open(manifest_path, "w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=MANIFEST_COLUMNS, delimiter="\t")
            writer.writeheader()
            writer.writerows(manifest)
        write_sidecar(manifest_path)
    summary = {
        "generated_by": "scripts/37_nonbla_amr_calls.py extract",
        "calls": str(args.calls),
        "symbols_file": str(args.symbols) if args.symbols else None,
        "genomes_file": str(args.genomes) if args.genomes else None,
        "loci_selected": len(records) + counts["excluded"] + counts["excluded_missing_assembly"],
        "n_extracted": counts["extracted"],
        "n_excluded": counts["excluded"],
        "n_excluded_missing_assembly": counts["excluded_missing_assembly"],
        "n_genomes": len(by_genome),
        "unique_protein_sequences": len({p for _, p in records}),
        "extracted_by_symbol": {k.split(":", 1)[1]: v for k, v in sorted(
            counts.items()) if k.startswith("extracted_symbol:")},
        "elapsed_s": round(time.time() - start, 1),
    }
    out_summary = Path(args.summary) if args.summary else Path(str(out_fasta) + ".summary.json")
    out_summary.write_text(json.dumps(summary, indent=2) + "\n")
    write_sidecar(out_fasta)
    print(json.dumps({k: v for k, v in summary.items()
                      if k != "extracted_by_symbol"}, indent=2))
    print(f"[37] wrote {out_fasta} ({len(records)} records)", flush=True)
    return 0


def self_check(*_args, **_kw) -> int:
    """Pure-logic assertions on synthetic inputs; no file is read."""
    assert classify_row("blaCTX-M-15", "CTXM", "EXACT")["call_kind"] == "bla_protein"
    assert classify_row("blaTEM-1B", "blaTEM-1B", "POINT")["call_kind"] == "bla_promoter_point"
    assert classify_row("gyrA", "gyrA_S83L", "POINT")["call_kind"] == "chromosomal_point"
    assert classify_row("sul1", "AMR", "BLASTX")["call_kind"] == "acquired_amr_protein"
    assert classify_row("aph(3'')-Ib", "APH3", "EXACT")["call_kind"] == "acquired_amr_protein"
    assert classify_row("mph(A)", "MACROLIDE", "EXACT")["is_bla"] == 0
    # feature_eligible: 14号 coverage/method gate
    assert feature_eligible("100.00", "BLASTX")
    assert feature_eligible("90.0", "EXACT")
    assert not feature_eligible("89.9", "EXACT")
    assert not feature_eligible("100.00", "PARTIALEXACT")
    assert not feature_eligible("100.00", "BLASTX_INTERNAL_STOP")
    assert not feature_eligible("NA", "BLASTX")
    assert sequence_id("g1", "c1", "10", "20", "sul1") == "g1|c1|10|20|sul1"

    # translation + strand + length cross-check (MKFGQ + terminal stop = 18 nt)
    cds = "ATGAAATTTGGGCAGTAA"
    plus_row = {"contig": "c", "start": "1", "stop": str(len(cds)),
                "strand": "+", "target_length": "5"}
    prot, nt = extract_one(plus_row, {"c": cds})
    assert prot == "MKFGQ" and nt == cds, (prot, nt)
    minus = revcomp(cds)
    prot2, nt2 = extract_one({**plus_row, "strand": "-"}, {"c": minus})
    assert prot2 == "MKFGQ" and nt2 == cds, (prot2, nt2)
    for bad_row, reason in (
        ({"contig": "missing", "start": "1", "stop": "18", "strand": "+",
          "target_length": "5"}, "contig_not_in_assembly"),
        ({"contig": "c", "start": "1", "stop": "17", "strand": "+",
          "target_length": "5"}, "not a multiple of 3"),
        ({"contig": "c", "start": "2", "stop": "1", "strand": "+",
          "target_length": "5"}, "bad_interval"),
        ({"contig": "c", "start": "1", "stop": "18", "strand": "+",
          "target_length": "9"}, "length_mismatch"),
        ({"contig": "c", "start": "1", "stop": "18", "strand": "x",
          "target_length": "5"}, "unknown_strand"),
    ):
        try:
            extract_one(bad_row, {"c": cds})
        except ValueError as exc:
            assert reason in str(exc), (reason, str(exc))
        else:
            raise AssertionError(f"extract_one accepted {bad_row!r}")
    # internal stop is never a usable observed protein
    try:
        translate_cds("ATGTAAATG")
    except ValueError as exc:
        assert "internal stop" in str(exc)
    else:
        raise AssertionError("translate_cds accepted an internal stop")
    # ambiguous codon (N) is never smuggled in
    try:
        translate_cds("ATGTGN")
    except ValueError as exc:
        assert "ambiguous" in str(exc)
    else:
        raise AssertionError("translate_cds accepted an ambiguous codon")
    print("SELF-CHECK OK")
    return 0


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if "--self-check" in argv:  # harness convention (tests/test_era_matched.py)
        return self_check()
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)

    a1 = sub.add_parser("aggregate", help="raw reports -> locus TSV")
    a1.add_argument("--raw-dir", required=True, help="dir with amrfinder/<gid>.tsv")
    a1.add_argument("--out", required=True, help="output locus-level TSV")
    a1.add_argument("--summary", default=None, help="summary JSON path")
    a1.set_defaults(fn=cmd_aggregate)

    a2 = sub.add_parser("extract", help="locus TSV + fna -> observed proteins")
    a2.add_argument("--raw-dir", required=True, help="dir with <gid>.fna")
    a2.add_argument("--calls", required=True, help="aggregate output TSV (.tsv or .tsv.gz)")
    a2.add_argument("--symbols", default=None, help="file of gene_symbol allowlist")
    a2.add_argument("--genomes", default=None, help="file of genome_id allowlist")
    a2.add_argument("--out", required=True, help="output protein FASTA")
    a2.add_argument("--manifest", default=None, help="per-locus manifest TSV")
    a2.add_argument("--summary", default=None, help="summary JSON path")
    a2.add_argument("--eligible-only", action="store_true",
                    help="keep feature_eligible rows only (14号 gate)")
    a2.add_argument("--acquired-only", action="store_true",
                    help="keep call_kind == acquired_amr_protein only")
    a2.add_argument("--limit", type=int, default=None, help="first N genomes (smoke)")
    a2.set_defaults(fn=cmd_extract)

    a3 = sub.add_parser("selfcheck", help="pure-logic self-test, reads nothing")
    a3.set_defaults(fn=self_check)

    args = ap.parse_args(argv)
    return args.fn(args)


if __name__ == "__main__":
    raise SystemExit(main())
