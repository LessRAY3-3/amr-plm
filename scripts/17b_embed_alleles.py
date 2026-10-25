#!/usr/bin/env python3
"""Build data/processed/allele_seqs.fa: unique bla protein alleles -> sequences.

Allele set comes from data/processed/amrfinder_variants.csv: rows whose
gene_symbol starts with "bla", element_subtype == "AMR" (protein/gene allele
calls; POINT rows such as blaSHV_C-112A are mutations, not alleles) minus
promoter symbols containing "p_" (e.g. blaTEMp_C32T) and the bare "bla".

Sequence sources, in priority order:
  1. data/raw/bldb_cache_fasta/<CLASS>-<allele>-prot.fasta  (BLDB scrape cache)
  2. optional --amrprot AMRProt.fa (AMRFinderPlus DB; win4070 bootstrap fills
     the m4-missing alleles by indexing headers on the allele name)

Each resolved allele is tagged with the source that actually supplied its
sequence: ``src=bldb:<file>`` only when the BLDB record is a valid
single-sequence FASTA, ``src=amrprot`` whenever the AMRProt fallback was the
one that resolved it (e.g. BLDB file present but noncanonical/empty).

Unresolved alleles are written one-per-line to data/processed/missing_alleles.txt
(empty file when everything resolved). Noncanonical residues (anything outside
ACDEFGHIKLMNPQRSTVWY after stripping a trailing stop) count as missing rather
than poisoning the embedding step.

Pure logic, no torch; embed_02 reuses allele_id()/protein_allele_rows().
Usage (repo root): .venv/bin/python scripts/17b_embed_alleles.py [--amrprot PATH]
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import pandas as pd

from amr_contract import read_fasta, sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_VARIANTS = REPO / "data/processed/amrfinder_variants.csv"
DEFAULT_BLDB = REPO / "data/raw/bldb_cache_fasta"
DEFAULT_OUT = REPO / "data/processed/allele_seqs.fa"
DEFAULT_MISSING = REPO / "data/processed/missing_alleles.txt"

BLA_PREFIX = "bla"
AMR_SUBTYPE = "AMR"
PROMOTER_RE = re.compile(r"p_")
AA = set("ACDEFGHIKLMNPQRSTVWY")
FASTA_WIDTH = 60


def allele_id(gene_symbol: object) -> str | None:
    """'blaTEM-1' -> 'TEM-1'; None for non-bla, promoter (p_) or empty ids."""
    sym = str(gene_symbol if gene_symbol is not None else "").strip()
    if not sym.startswith(BLA_PREFIX):
        return None
    if PROMOTER_RE.search(sym):
        return None
    allele = sym[len(BLA_PREFIX):]
    return allele or None


def protein_allele_rows(variants: pd.DataFrame) -> pd.DataFrame:
    """bla protein-allele call rows with a stable ``allele_id`` column."""
    need = {"genome_id", "gene_symbol", "element_subtype"}
    if not need <= set(variants.columns):
        raise ValueError(f"variants table missing columns {sorted(need - set(variants.columns))}")
    rows = variants[variants["gene_symbol"].astype(str).str.startswith(BLA_PREFIX)].copy()
    rows = rows[rows["element_subtype"].astype(str).eq(AMR_SUBTYPE)]
    rows["allele_id"] = rows["gene_symbol"].map(allele_id)
    rows = rows[rows["allele_id"].notna()]
    return rows.reset_index(drop=True)


def extract_allele_ids(variants: pd.DataFrame) -> list[str]:
    """Sorted unique bla protein allele ids (promoter/POINT rows excluded)."""
    return sorted(set(protein_allele_rows(variants)["allele_id"]))


def bldb_key(filename: str) -> str | None:
    """'A-TEM-1-prot.fasta' -> 'TEM-1'; None when the name is not <CLS>-<allele>-prot.fasta."""
    if not filename.endswith("-prot.fasta"):
        return None
    stem = filename[: -len("-prot.fasta")]
    head, sep, rest = stem.partition("-")
    if not sep or len(head) != 1 or not rest:
        return None
    return rest


def bldb_index(bldb_dir: Path) -> dict[str, Path]:
    """allele id -> FASTA path (first class wins; names are unique per allele)."""
    index: dict[str, Path] = {}
    for path in sorted(Path(bldb_dir).glob("*-prot.fasta")):
        key = bldb_key(path.name)
        if key:
            index.setdefault(key, path)
    return index


def _sanitize(seq: str) -> str | None:
    seq = "".join(seq.split()).upper().rstrip("*")
    if not seq or (set(seq) - AA):
        return None
    return seq


def single_sequence(path: Path) -> str | None:
    """Sequence of a one-record FASTA; None when empty or noncanonical."""
    records = read_fasta(path)
    if len(records) != 1:
        return None
    return _sanitize(next(iter(records.values())))


def _header_keys(header: str) -> set[str]:
    """Candidate lookup keys for one AMRProt header (pipe/bla variants)."""
    keys: set[str] = set()
    for field in re.split(r"[|\s]+", header):
        field = field.strip()
        if not field:
            continue
        keys.add(field)
        if field.startswith(BLA_PREFIX) and len(field) > len(BLA_PREFIX):
            keys.add(field[len(BLA_PREFIX):])
        else:
            keys.add(BLA_PREFIX + field)
    return keys


def amrprot_index(path: Path) -> dict[str, str]:
    """Map every header-derived allele key to its sequence (first record wins)."""
    index: dict[str, str] = {}
    header: str | None = None
    chunks: list[str] = []

    def flush() -> None:
        if header is None:
            return
        seq = _sanitize("".join(chunks))
        if seq is None:
            return
        for key in _header_keys(header):
            index.setdefault(key, seq)

    with Path(path).open() as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                flush()
                header, chunks = line[1:].strip(), []
            elif header is not None:
                chunks.append(line.strip())
    flush()
    return index


def resolve_sequences(
    alleles: list[str],
    bldb: dict[str, Path],
    amrprot: dict[str, str] | None = None,
) -> tuple[dict[str, str], list[str], dict[str, str]]:
    """BLDB first, then AMRProt; return (resolved in input order, missing, sources).

    ``sources`` records the source that actually supplied each sequence:
    ``bldb:<file>`` only when the BLDB record yields a valid sequence, else
    ``amrprot`` when the AMRProt fallback rescued it.
    """
    resolved: dict[str, str] = {}
    sources: dict[str, str] = {}
    missing: list[str] = []
    for allele in alleles:
        seq = None
        src = None
        path = bldb.get(allele)
        if path is not None:
            seq = single_sequence(path)
            if seq is not None:
                src = f"bldb:{path.name}"
        if seq is None and amrprot:
            seq = amrprot.get(allele) or amrprot.get(BLA_PREFIX + allele)
            if seq is not None:
                src = "amrprot"
        if seq is None:
            missing.append(allele)
        else:
            resolved[allele] = seq
            sources[allele] = src
    return resolved, missing, sources


def format_fasta(records: dict[str, str], sources: dict[str, str] | None = None) -> str:
    lines: list[str] = []
    for name, seq in records.items():
        desc = f" src={sources[name]}" if sources and name in sources else ""
        lines.append(f">{name}{desc}")
        lines.extend(seq[i:i + FASTA_WIDTH] for i in range(0, len(seq), FASTA_WIDTH))
    return "\n".join(lines) + "\n"


def build(
    variants_path: Path = DEFAULT_VARIANTS,
    bldb_dir: Path = DEFAULT_BLDB,
    amrprot_path: Path | None = None,
    out_fa: Path = DEFAULT_OUT,
    missing_path: Path = DEFAULT_MISSING,
) -> dict:
    variants = pd.read_csv(variants_path, dtype=str, keep_default_na=False)
    alleles = extract_allele_ids(variants)
    bldb = bldb_index(bldb_dir)
    amrprot = amrprot_index(amrprot_path) if amrprot_path else None
    resolved, missing, sources = resolve_sequences(alleles, bldb, amrprot)

    out_fa.parent.mkdir(parents=True, exist_ok=True)
    out_fa.write_text(format_fasta({a: resolved[a] for a in alleles if a in resolved}, sources))
    missing_path.parent.mkdir(parents=True, exist_ok=True)
    missing_path.write_text("".join(f"{a}\n" for a in missing))

    stats = {
        "alleles_requested": len(alleles),
        "built": len(resolved),
        "missing": len(missing),
        "from_bldb": sum(1 for a in resolved if sources.get(a, "").startswith("bldb:")),
        "from_amrprot": sum(1 for a in resolved if sources.get(a) == "amrprot"),
        "out_fa": str(out_fa),
        "out_sha256": sha256_file(out_fa),
        "missing_path": str(missing_path),
        "amrprot": str(amrprot_path) if amrprot_path else None,
    }
    return stats


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--variants", type=Path, default=DEFAULT_VARIANTS)
    ap.add_argument("--bldb-dir", type=Path, default=DEFAULT_BLDB)
    ap.add_argument("--amrprot", type=Path, default=None,
                    help="AMRFinder AMRProt.fa fallback source (win4070)")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--missing", type=Path, default=DEFAULT_MISSING)
    args = ap.parse_args(argv)

    if not args.variants.is_file():
        raise SystemExit(f"variants table not found: {args.variants}")
    if args.amrprot is not None and not args.amrprot.is_file():
        raise SystemExit(f"AMRProt.fa not found: {args.amrprot}")
    stats = build(args.variants, args.bldb_dir, args.amrprot, args.out, args.missing)
    print(
        "[17b] alleles={alleles_requested} built={built} "
        "(bldb={from_bldb} amrprot={from_amrprot}) missing={missing} "
        "sha256={out_sha256}".format(**stats),
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
