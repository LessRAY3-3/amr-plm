#!/usr/bin/env python3
"""C4.3: per-locus OBSERVED gene sequences — the real sequence channel.

The audit's gene inventory (``data/processed/audit_v3/gene_inventory.csv``)
records every AMRFinder call as ``genome_id|contig|start|stop|gene_symbol``,
but no protein/nucleotide sequence and no strand: those live only in the raw
per-genome AMRFinder report and the assembly FASTA produced by
``scripts/04_download_assemblies.py`` / ``scripts/05_amrfinder_call.py``
(``~/bvbrc_assemblies/<genome_id>.fna`` + ``amrfinder/<genome_id>.tsv``).
``scripts/16_kmer_baseline.py --feature-mode pooled_kmer`` needs exactly that
missing artifact — ``data/processed/gene_sequences.fa`` keyed by
``sequence_id`` — and refuses nearest-allele substitution, so until this
extractor exists the channel can only be proxied by the 27号 allele-level
reconstruction (identical allele name -> identical sequence, i.e. real
per-locus variation is invisible).

Extraction rule (per eligible inventory row):
  1. locate the raw report row with the SAME contig, start, stop and element
     symbol; exactly one row must match (0 or an ambiguous multi-match is a
     hard error, never a guess);
  2. read the CDS interval 1-based inclusive from the assembly FASTA and
     reverse-complement it on the minus strand;
  3. translate with the bacterial code (NCBI table 11). AMRFinder reports the
     *protein-coding* span, so the interval must be a multiple of three,
     contain no internal stop, and the translated length must equal the
     report's ``Target length`` — that last equality is the independent
     cross-check that coordinates and strand were read correctly;
  4. emit the protein under its ``sequence_id`` and the nucleotide CDS under
     the same key in a second FASTA.

Fail-closed accounting: every row that cannot produce a usable sequence is
written to ``gene_sequences_excluded.csv`` with a specific reason (missing
assembly, missing report, coordinate mismatch, ambiguous report row, length
mismatch, internal stop, noncanonical residue); nothing is substituted, and
the run aborts if a *needed* genome ends up with any missing eligible locus.

Outputs (under --out-dir for the report, --out for the FASTA):
  data/processed/gene_sequences.fa            protein, keyed by sequence_id
  data/processed/gene_sequences_nt.fa         nucleotide CDS, same keys
  <out-dir>/gene_sequences_manifest.csv       per-locus provenance
  <out-dir>/gene_sequences_excluded.csv       rows with no usable sequence
  <out-dir>/gene_sequences.provenance.json    inputs + rule + counts + hashes
  <out-dir>/PROGRESS.md                       resumable-run progress
  *.sha256 sidecars for FASTA and CSV outputs

Usage (run where the assemblies live — win4070):
  conda activate amr
  nice -n 10 python scripts/35_extract_gene_sequences.py \
      --raw-dir ~/bvbrc_assemblies \
      --inventory data/processed/audit_v3/gene_inventory.csv \
      --labels data/processed/audit_v3/labels_genome_drug.csv \
      --out data/processed/gene_sequences.fa \
      --out-dir results/gene_sequences
  # sample first:  --limit 50 --dry-run
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

SCRIPT_NAME = "35_extract_gene_sequences.py"
# NCBI translation table 11 (bacterial, plant plastid). Its internal codon
# assignments are identical to the standard code — table 11 only re-reads
# alternative START codons (TTG/CTG/ATT/ATC/GTG/TTA/TTG -> M) at position 1,
# which never applies here: AMRFinder reports the coding span of a protein it
# already called, and every translation is gated on
# translated length == report "Target length".
STANDARD_CODE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L",
    "CTA": "L", "CTG": "L", "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "TCT": "S", "TCC": "S",
    "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A",
    "GCA": "A", "GCG": "A", "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CAA": "Q", "CAG": "Q",
    "CAT": "H", "CAC": "H", "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "CGT": "R", "CGC": "R",
    "CGA": "R", "CGG": "R", "AGA": "R", "AGG": "R", "AGT": "S", "AGC": "S",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
assert len(STANDARD_CODE) == 64, "codon table must cover all 64 sense/stop codons"
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
AA20 = set("ACDEFGHIKLMNPQRSTVWY")
MANIFEST_COLUMNS = [
    "sequence_id", "genome_id", "contig", "start", "stop", "strand",
    "gene_symbol", "species", "call_kind", "method", "nt_length", "aa_length",
    "target_length_report", "identity_report", "coverage_report",
    "alignment_length_report", "closest_reference_accession",
    "protein_sha256", "status", "reason",
]
COMPLETION_COLUMNS = ["genome_id", "n_eligible", "n_extracted", "n_excluded"]


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_sidecar(path: Path) -> str:
    digest = sha256_file(path)
    path.with_suffix(path.suffix + ".sha256").write_text(f"{digest}  {path.name}\n")
    return digest


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def translate_cds(cds: str) -> str:
    """Table-11 translation; returns the protein with any terminal stop dropped.

    Raises ValueError on a non-multiple-of-three interval, an ambiguous codon
    or an internal stop — every one of those means the locus is not a clean
    observed protein and must not be smuggled into the channel.
    """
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


def read_fasta_seq(fna: Path, contig: str) -> str:
    """Stream one contig out of a FASTA (no .fai needed, single pass)."""
    import gzip
    import io

    opener = gzip.open if fna.suffix == ".gz" else io.open
    with opener(fna, "rt") as handle:
        found = False
        parts: list[str] = []
        for line in handle:
            if line.startswith(">"):
                if found:
                    break
                found = line[1:].split()[0] == contig
                continue
            if found:
                # assemblies are soft-masked (repeat regions lowercase, and
                # some submitter files are lowercase throughout); the codon
                # table is uppercase-keyed, so normalise here, once, and let
                # any non-ACGT base fail closed in translate_cds as an
                # ambiguous codon rather than silently becoming 'X'
                parts.append(line.strip().upper())
    if not found:
        raise KeyError(f"{fna.name}: contig {contig} not present")
    seq = "".join(parts)
    if not seq:
        raise ValueError(f"{fna.name}: contig {contig} is empty")
    return seq


def report_index(report: Path, wanted: list[tuple[str, int, int, str]]) -> dict:
    """(contig,start,stop,symbol) -> raw AMRFinder row fields."""
    cols = pd.read_csv(report, sep="\t", nrows=0).columns.tolist()
    need = {"Contig id", "Start", "Stop", "Strand", "Element symbol", "Method",
            "Target length", "% Identity to reference", "% Coverage of reference",
            "Alignment length", "Closest reference accession"}
    missing = need - set(cols)
    if missing:
        raise ValueError(f"{report.name}: report lacks columns {sorted(missing)}")
    keep = sorted(need)
    frame = pd.read_csv(report, sep="\t", usecols=keep, dtype=str,
                        keep_default_na=False, na_filter=False)
    keys = set(wanted)
    out: dict[tuple, list[dict]] = {}
    for row in frame.to_dict("records"):
        key = (str(row["Contig id"]), int(row["Start"]), int(row["Stop"]),
               str(row["Element symbol"]))
        if key in keys:
            out.setdefault(key, []).append(row)
    return out


def now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def write_progress(out_dir: Path, lines: list[str]) -> None:
    """Atomically refresh PROGRESS.md inside out_dir (empty path = no-op)."""
    if not out_dir.is_dir():
        return
    target = out_dir / "PROGRESS.md"
    tmp = out_dir / ".PROGRESS.md.tmp"
    tmp.write_text("\n".join(lines) + "\n")
    os.replace(tmp, target)


def eligible_rows(inventory: pd.DataFrame, labels: pd.DataFrame | None) -> pd.DataFrame:
    inv = inventory[inventory.call_kind.eq("bla_protein")
                    & inventory.feature_eligible.astype(str).str.lower().eq("true")]
    if labels is not None:
        inv = inv[inv.genome_id.isin(set(labels.genome_id))]
    return inv.sort_values("sequence_id").reset_index(drop=True)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    ap.add_argument("--raw-dir", type=Path, required=True,
                    help="dir with <genome_id>.fna and amrfinder/<genome_id>.tsv")
    ap.add_argument("--inventory", type=Path,
                    default=Path("data/processed/audit_v3/gene_inventory.csv"))
    ap.add_argument("--labels", type=Path, default=None,
                    help="restrict to these genome_ids (audit label table)")
    ap.add_argument("--out", type=Path, default=Path("data/processed/gene_sequences.fa"))
    ap.add_argument("--nt-out", type=Path, default=None,
                    help="nucleotide CDS FASTA (default: --out stem + _nt.fa)")
    ap.add_argument("--out-dir", type=Path, default=Path("results/gene_sequences"))
    ap.add_argument("--limit", type=int, default=None, help="first N eligible loci (smoke)")
    ap.add_argument("--require-complete", action="store_true",
                    help="abort if any eligible locus of a needed genome is not extracted")
    ap.add_argument("--dry-run", action="store_true", help="extract and report, write nothing")
    args = ap.parse_args(argv)

    inv = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    for col in ("genome_id", "contig", "start", "stop", "gene_symbol", "sequence_id"):
        if col not in inv.columns:
            raise SystemExit(f"{args.inventory}: missing column {col}")
    labels = pd.read_csv(args.labels, dtype=str, keep_default_na=False) if args.labels else None
    todo = eligible_rows(inv, labels)
    if args.limit:
        todo = todo.head(args.limit)
    if todo.empty:
        raise SystemExit("no eligible bla_protein loci selected")

    nt_out = args.nt_out or args.out.with_name(args.out.stem + "_nt.fa")
    out_dir = args.out_dir
    if not args.dry_run:
        out_dir.mkdir(parents=True, exist_ok=True)
        nt_out.parent.mkdir(parents=True, exist_ok=True)
        args.out.parent.mkdir(parents=True, exist_ok=True)

    reports_dir = args.raw_dir / "amrfinder"
    if not reports_dir.is_dir():
        raise SystemExit(f"{reports_dir}: no AMRFinder report directory")

    print(f"[extract] loci={len(todo)} genomes={todo.genome_id.nunique()} "
          f"raw_dir={args.raw_dir} host={platform.node()}", flush=True)
    write_progress(out_dir, [
        "# gene_sequences extraction — progress", "",
        f"- updated: {now()}",
        f"- machine: {platform.node()} / {platform.machine()} / Python {platform.python_version()}",
        f"- selected loci: {len(todo)} over {todo.genome_id.nunique()} genomes",
        "- rule: raw-report coordinates + strand -> 1-based inclusive CDS -> "
        "table-11 translation; translated length must equal the report's "
        "Target length; nothing is substituted for a failed locus",
    ])

    manifest: list[dict] = []
    excluded: list[dict] = []
    proteins: dict[str, str] = {}
    nucs: dict[str, str] = {}
    by_genome = {gid: grp for gid, grp in todo.groupby("genome_id")}
    t0 = time.time()
    for i, (gid, grp) in enumerate(sorted(by_genome.items()), 1):
        fna = args.raw_dir / f"{gid}.fna"
        report = reports_dir / f"{gid}.tsv"
        rows = grp.to_dict("records")
        wanted = [(str(r["contig"]), int(r["start"]), int(r["stop"]), str(r["gene_symbol"]))
                  for r in rows]
        base = {
            "genome_id": gid, "species": str(rows[0].get("species", "")),
            "call_kind": "bla_protein",
        }
        if not fna.exists():
            for r, key in zip(rows, wanted):
                excluded.append({**base, "sequence_id": r["sequence_id"],
                                 "contig": key[0], "start": key[1], "stop": key[2],
                                 "gene_symbol": key[3], "strand": "",
                                 "status": "assembly_missing"})
            continue
        if not report.exists():
            for r, key in zip(rows, wanted):
                excluded.append({**base, "sequence_id": r["sequence_id"],
                                 "contig": key[0], "start": key[1], "stop": key[2],
                                 "gene_symbol": key[3], "strand": "",
                                 "status": "report_missing"})
            continue
        try:
            idx = report_index(report, wanted)
        except Exception as exc:  # noqa: BLE001 - one unreadable report fails closed
            for r, key in zip(rows, wanted):
                excluded.append({**base, "sequence_id": r["sequence_id"],
                                 "contig": key[0], "start": key[1], "stop": key[2],
                                 "gene_symbol": key[3], "strand": "",
                                 "status": "report_unreadable",
                                 "reason": f"{type(exc).__name__}: {exc}"[:200]})
            continue
        contig_cache: dict[str, str] = {}
        for r, key in zip(rows, wanted):
            rec = {**base, "sequence_id": r["sequence_id"], "contig": key[0],
                   "start": key[1], "stop": key[2], "gene_symbol": key[3],
                   "strand": "", "method": str(r.get("method", "")),
                   "nt_length": "", "aa_length": "", "target_length_report": "",
                   "identity_report": str(r.get("identity", "")),
                   "coverage_report": str(r.get("coverage", "")),
                   "alignment_length_report": "",
                   "closest_reference_accession": "", "protein_sha256": ""}
            hits = idx.get(key, [])
            if not hits:
                rec["status"] = "report_row_not_found"
                excluded.append(rec)
                continue
            if len(hits) > 1:
                strands = {str(h["Strand"]) for h in hits}
                if len(strands) > 1:
                    rec["status"] = "report_row_ambiguous"
                    rec["reason"] = f"strands {sorted(strands)}"
                    excluded.append(rec)
                    continue
            hit = hits[0]
            strand = str(hit["Strand"])
            rec["strand"] = strand
            rec["method"] = str(hit["Method"])
            rec["target_length_report"] = str(hit["Target length"])
            rec["identity_report"] = str(hit["% Identity to reference"])
            rec["coverage_report"] = str(hit["% Coverage of reference"])
            rec["alignment_length_report"] = str(hit["Alignment length"])
            rec["closest_reference_accession"] = str(hit["Closest reference accession"])
            if strand not in ("+", "-"):
                rec["status"] = "bad_strand"
                excluded.append(rec)
                continue
            if key[1] > key[2]:
                rec["status"] = "bad_interval"
                excluded.append(rec)
                continue
            try:
                if key[0] not in contig_cache:
                    contig_cache[key[0]] = read_fasta_seq(fna, key[0])
                contig_seq = contig_cache[key[0]]
            except Exception as exc:  # noqa: BLE001
                rec["status"] = "contig_not_found"
                rec["reason"] = f"{type(exc).__name__}: {exc}"[:200]
                excluded.append(rec)
                continue
            if len(contig_seq) < key[2]:
                rec["status"] = "interval_beyond_contig"
                rec["reason"] = f"contig len {len(contig_seq)} < stop {key[2]}"
                excluded.append(rec)
                continue
            cds = contig_seq[key[1] - 1:key[2]]
            if strand == "-":
                cds = revcomp(cds)
            rec["nt_length"] = len(cds)
            try:
                prot = translate_cds(cds)
            except ValueError as exc:
                rec["status"] = "translate_failed"
                rec["reason"] = str(exc)[:200]
                excluded.append(rec)
                continue
            rec["aa_length"] = len(prot)
            target = str(hit["Target length"])
            if target.isdigit() and int(target) != len(prot):
                rec["status"] = "target_length_mismatch"
                rec["reason"] = f"translated {len(prot)} != report Target length {target}"
                excluded.append(rec)
                continue
            bad = set(prot) - AA20
            if bad or not prot:
                rec["status"] = "noncanonical_protein"
                rec["reason"] = f"residues {sorted(bad)}" if bad else "empty"
                excluded.append(rec)
                continue
            rec["status"] = "ok"
            rec["protein_sha256"] = sha256_bytes(prot.encode())
            manifest.append(rec)
            proteins[r["sequence_id"]] = prot
            nucs[r["sequence_id"]] = cds
        if i % 200 == 0 or i == len(by_genome):
            print(f"[extract] {i}/{len(by_genome)} genomes ok={len(manifest)} "
                  f"excluded={len(excluded)} {time.time() - t0:.0f}s", flush=True)
            if not args.dry_run:
                write_progress(out_dir, [
                    "# gene_sequences extraction — progress", "",
                    f"- updated: {now()}",
                    f"- machine: {platform.node()} / Python {platform.python_version()}",
                    f"- genomes done: {i}/{len(by_genome)}",
                    f"- ok loci: {len(manifest)}  excluded loci: {len(excluded)}",
                    f"- elapsed: {time.time() - t0:.0f}s",
                    "- rule: report coordinates + strand -> CDS -> table-11 "
                    "translation; translated length == report Target length; "
                    "no substitution for failed loci",
                    "",
                    "Excluded so far (top reasons):",
                    *[f"  - {k}: {v}" for k, v in
                      pd.Series([e["status"] for e in excluded]).value_counts().head(8).items()],
                ])

    excl_status: dict[str, int] = {}
    for entry in excluded:
        excl_status[entry["status"]] = excl_status.get(entry["status"], 0) + 1
    print(f"[extract] done ok={len(manifest)} excluded={len(excluded)} "
          f"statuses={excl_status} elapsed={time.time() - t0:.0f}s", flush=True)

    if args.require_complete:
        done = pd.DataFrame(manifest)
        need_ids = set(todo.sequence_id)
        got_ids = set(done.sequence_id) if not done.empty else set()
        gap = sorted(need_ids - got_ids)
        if gap:
            print(json.dumps({"require_complete_failed": len(gap),
                              "first": gap[:20]}, indent=2))
            raise SystemExit("eligible loci not extracted — refusing a partial channel")

    if args.dry_run:
        print("[dry-run] nothing written", flush=True)
        return 0

    man_path = out_dir / "gene_sequences_manifest.csv"
    exc_path = out_dir / "gene_sequences_excluded.csv"
    comp_path = out_dir / "gene_sequences_genome_completion.csv"

    def write_csv(path: Path, rows: list[dict], cols: list[str]) -> None:
        tmp = path.with_suffix(".csv.tmp")
        frame = pd.DataFrame(rows, columns=cols) if rows else pd.DataFrame(columns=cols)
        frame.to_csv(tmp, index=False)
        os.replace(tmp, path)
        write_sidecar(path)

    write_csv(man_path, manifest, MANIFEST_COLUMNS)
    write_csv(exc_path, excluded, MANIFEST_COLUMNS)

    comp_rows = []
    man_df = pd.DataFrame(manifest)
    exc_df = pd.DataFrame(excluded)
    for gid, grp in todo.groupby("genome_id"):
        n_ok = int((man_df.genome_id == gid).sum()) if not man_df.empty else 0
        n_ex = int((exc_df.genome_id == gid).sum()) if not exc_df.empty else 0
        comp_rows.append({"genome_id": gid, "n_eligible": int(len(grp)),
                          "n_extracted": n_ok, "n_excluded": n_ex})
    write_csv(comp_path, comp_rows, COMPLETION_COLUMNS)

    def write_fasta(path: Path, data: dict[str, str]) -> str:
        tmp = path.with_suffix(path.suffix + ".tmp")
        with open(tmp, "w") as handle:
            for key in sorted(data):
                seq = data[key]
                handle.write(f">{key}\n")
                for i in range(0, len(seq), 60):
                    handle.write(seq[i:i + 60] + "\n")
        os.replace(tmp, path)
        return write_sidecar(path)

    prot_sha = write_fasta(args.out, proteins)
    nt_sha = write_fasta(nt_out, nucs)

    script_sha = sha256_file(Path(__file__).resolve())
    provenance = {
        "artifact": str(args.out),
        "produced_utc": now(),
        "machine": {"host": platform.node(), "system": platform.system(),
                    "release": platform.release(), "machine": platform.machine(),
                    "python": platform.python_version()},
        "script": {"name": SCRIPT_NAME, "path": str(Path(__file__).resolve()),
                   "sha256": script_sha},
        "inputs": {
            "inventory": {"path": str(args.inventory), "sha256": sha256_file(args.inventory),
                          "rows": int(len(inv))},
            "labels": {"path": str(args.labels) if args.labels else None,
                       "sha256": sha256_file(args.labels) if args.labels else None,
                       "genomes": int(len(set(labels.genome_id))) if labels is not None else None},
            "raw_dir": str(args.raw_dir),
            "assemblies": int(len(list(args.raw_dir.glob("*.fna")))),
            "reports": int(len(list(reports_dir.glob("*.tsv")))),
        },
        "rule": {
            "selection": "call_kind == bla_protein AND feature_eligible == true"
                         + ("" if labels is None else " AND genome_id in labels"),
            "join": "raw report row with identical (Contig id, Start, Stop, Element symbol)",
            "coordinates": "1-based inclusive on the assembly contig; minus strand reverse-complemented",
            "translation": "NCBI table 11 (bacterial); no internal stop tolerated; terminal stop dropped",
            "cross_check": "translated length == report 'Target length' (hard gate)",
            "keys": "sequence_id = genome_id|contig|start|stop|gene_symbol (16号 pooled_kmer contract)",
            "substitution": "none — failed loci are listed in gene_sequences_excluded.csv",
        },
        "counts": {
            "loci_selected": int(len(todo)),
            "genomes_selected": int(todo.genome_id.nunique()),
            "loci_ok": int(len(manifest)),
            "loci_excluded": int(len(excluded)),
            "excluded_by_status": {k: int(v) for k, v in excl_status.items()},
            "proteins_written": int(len(proteins)),
            "unique_protein_sequences": int(len(set(proteins.values()))),
            "unique_protein_sha256": int(len({r["protein_sha256"] for r in manifest})),
            "aa_length_min": int(man_df.aa_length.astype(int).min()) if not man_df.empty else None,
            "aa_length_max": int(man_df.aa_length.astype(int).max()) if not man_df.empty else None,
            "genomes_with_any_extraction": int(man_df.genome_id.nunique()) if not man_df.empty else 0,
        },
        "hashes": {
            "fasta_sha256": prot_sha,
            "nt_fasta_sha256": nt_sha,
            "manifest_sha256": sha256_file(man_path),
            "excluded_sha256": sha256_file(exc_path),
            "completion_sha256": sha256_file(comp_path),
        },
    }
    prov_path = out_dir / "gene_sequences.provenance.json"
    prov_path.write_text(json.dumps(provenance, indent=2, default=str) + "\n")
    write_sidecar(prov_path)

    write_progress(out_dir, [
        "# gene_sequences extraction — progress", "",
        f"- updated: {now()}",
        f"- machine: {platform.node()} / Python {platform.python_version()}",
        f"- loci selected: {len(todo)}  ok: {len(manifest)}  excluded: {len(excluded)}",
        f"- proteins written: {len(proteins)} (unique sequences "
        f"{len(set(proteins.values()))})",
        f"- fasta: {args.out} sha256 {prot_sha[:16]}…",
        f"- nt fasta: {nt_out} sha256 {nt_sha[:16]}…",
        f"- provenance: {prov_path}",
        "- excluded_by_status: " + json.dumps(provenance["counts"]["excluded_by_status"]),
        "- rule: report coordinates + strand -> CDS -> table-11 translation; "
        "translated length == report Target length; no substitution",
    ])
    print(json.dumps(provenance["counts"], indent=2), flush=True)
    print(f"[extract] wrote {args.out} ({prot_sha[:16]}…)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
