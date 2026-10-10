#!/usr/bin/env python3
"""Stage 4 step 1: build gene-genome x drug labels (AMRFinder variants x BV-BRC AST).

Sample unit = one (genome, allele) gene-genome pair; the output carries one row
per gene-genome pair x G1 drug that has an AST record for that genome.

Inputs:
  data/processed/amrfinder_variants.csv   long table (bla gene rows + point
      mutation rows): genome_id, species, contig, start, stop, gene_symbol,
      allele_name, class, identity, coverage, point_mutation, method
  data/processed/bvbrc_ast_raw.csv        genome-level AST (20 cols, 388k rows)

AST aggregation (genome_id x drug, genome-level -> gene-genome level):
  per record the label is SIR_MAP[sir], falling back to MIC -> breakpoint
  conversion; then "any R -> R, else any I -> I, else S". Groups whose records
  resolve to >1 distinct label get conflict_flag=True (counts land in the run
  log). Groups with no resolvable label (empty SIR and no usable MIC) are
  dropped and counted.

MIC -> S/I/R hook: BREAKPOINTS below are hard-coded Enterobacterales
placeholders for the G1 main-table drugs (E. coli / K. pneumoniae share one
table here) -- **CLSI/EUCAST version pending methodology sign-off**; override
or extend with --breakpoints {drug: [s_max, r_min]} (mg/L) once the official
table is fixed. The numeric MIC is compared to the breakpoints as reported
(censored signs <=, >, ... are not re-interprebed); Nonsusceptible is mapped
to R and Susceptible-dose dependent to I (both pending methodology).

Output: data/processed/labels_gene_drug.csv
  gene_seq_id (=genome_id|allele), genome_id, species, gene_symbol,
  allele_name, drug, sir, mic (group max, mg/L, audit only), n_records,
  conflict_flag, collection_year, family (TEM/SHV/CTX-M/KPC/OXA from the
  allele name, unparseable -> OTHER).

Usage (repo root):
  .venv/bin/python scripts/14_build_labels.py
  .venv/bin/python scripts/14_build_labels.py --breakpoints bp.json --all-drugs
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
DEFAULT_VARIANTS = REPO / "data" / "processed" / "amrfinder_variants.csv"
DEFAULT_AST = REPO / "data" / "processed" / "bvbrc_ast_raw.csv"
DEFAULT_OUT = REPO / "data" / "processed" / "labels_gene_drug.csv"
DEFAULT_LOG = REPO / "logs" / "14_build_labels.log"

VARIANT_COLUMNS = [
    "genome_id", "species", "contig", "start", "stop", "gene_symbol",
    "allele_name", "class", "identity", "coverage", "point_mutation", "method",
]
LABEL_COLUMNS = [
    "gene_seq_id", "genome_id", "species", "gene_symbol", "allele_name",
    "drug", "sir", "mic", "n_records", "conflict_flag", "collection_year",
    "family",
]

# G1 main-table drugs (proposal s5): nine shared + two K. pneumoniae additions.
# The >=300-annotation-per-species gate is an analysis-time filter, not here.
G1_DRUGS = {
    "ampicillin",
    "piperacillin/tazobactam",
    "cefotaxime",
    "ceftazidime",
    "ceftriaxone",
    "aztreonam",
    "meropenem",
    "imipenem",
    "ertapenem",
    "cefpodoxime",
    "ceftazidime/avibactam",
}

# SIR string -> S/I/R (case-insensitive); None = no label from this record.
# Nonsusceptible -> R, SDD -> I (placeholder mappings, pending methodology).
SIR_MAP = {
    "resistant": "R",
    "susceptible": "S",
    "intermediate": "I",
    "nonsusceptible": "R",
    "susceptible-dose dependent": "I",
    "not defined": None,
    "": None,
}

# Placeholder breakpoints (mg/L) for the G1 main-table drugs, Enterobacterales,
# CLSI-M100-style values -- **version/acceptance pending methodology**.
# {drug: (s_max, r_min)}: S if mic <= s_max, R if mic >= r_min, else I.
BREAKPOINTS: dict[str, tuple[float, float]] = {
    "ampicillin": (8.0, 32.0),
    "piperacillin/tazobactam": (8.0, 32.0),
    "cefotaxime": (1.0, 4.0),
    "ceftazidime": (1.0, 4.0),
    "ceftriaxone": (1.0, 4.0),
    "aztreonam": (1.0, 4.0),
    "meropenem": (1.0, 4.0),
    "imipenem": (1.0, 4.0),
    "ertapenem": (0.5, 2.0),
    "cefpodoxime": (1.0, 4.0),
    "ceftazidime/avibactam": (8.0, 32.0),
}

# family tokens tried in order (CTX-M before any accidental TEM-like substring)
FAMILY_PATTERNS = (
    ("CTX-M", re.compile(r"CTX[\s_-]?M")),
    ("TEM", re.compile(r"TEM")),
    ("SHV", re.compile(r"SHV")),
    ("KPC", re.compile(r"KPC")),
    ("OXA", re.compile(r"OXA")),
)

MIC_UNITS_OK = {"", "mg/l", "ug/ml", "mcg/ml"}  # 1 ug/mL == 1 mg/L


def normalize_drug(name: str) -> str:
    """Lowercase + '_'/'-' -> '/' (same normalisation as scripts/03 pull)."""
    return re.sub(r"[_-]", "/", name.strip().lower())


def parse_family(allele: str | None, gene_symbol: str | None = None) -> str:
    """TEM/SHV/CTX-M/KPC/OXA from the allele name (fallback gene_symbol)."""
    for candidate in (allele, gene_symbol):
        if not candidate:
            continue
        up = candidate.upper()
        for family, pat in FAMILY_PATTERNS:
            if pat.search(up):
                return family
    return "OTHER"


def mic_to_sir(
    value: float,
    sign: str,
    unit: str,
    species: str,
    drug: str,
    breakpoints: dict[str, tuple[float, float]] | None = None,
) -> str | None:
    """MIC (mg/L) -> S/I/R via the breakpoint table; None = no conversion.

    `species` selects a future per-species table (shared Enterobacterales
    placeholder today); `sign` is recorded but the reported value is compared
    as-is (documented placeholder behaviour).
    """
    del species  # per-species tables hook in here later
    table = BREAKPOINTS if breakpoints is None else breakpoints
    unit_norm = (unit or "").strip().lower().replace("\u00b5", "u").replace("\u03bc", "u")
    if unit_norm not in MIC_UNITS_OK:
        return None
    bp = table.get(normalize_drug(drug))
    if bp is None:
        return None
    s_max, r_min = bp
    if value <= s_max:
        return "S"
    if value >= r_min:
        return "R"
    return "I"


def resolve_record(
    sir_raw: str,
    mic_raw: str,
    sign_raw: str,
    unit_raw: str,
    species: str,
    drug: str,
    breakpoints: dict[str, tuple[float, float]] | None = None,
) -> str | None:
    """One AST record -> S/I/R (SIR string first, MIC breakpoints as fallback)."""
    lab = SIR_MAP.get(sir_raw.strip().lower())
    if lab is not None:
        return lab
    try:
        value = float(mic_raw)
    except (TypeError, ValueError):
        return None
    return mic_to_sir(value, sign_raw, unit_raw, species, drug, breakpoints)


def aggregate_labels(record_labels: list[str | None]) -> tuple[str | None, bool]:
    """any-R -> R, else any-I -> I, else S; conflict = >1 distinct label."""
    resolved = [lab for lab in record_labels if lab]
    if not resolved:
        return None, False
    conflict = len(set(resolved)) > 1
    if "R" in resolved:
        return "R", conflict
    if "I" in resolved:
        return "I", conflict
    return "S", conflict


def _allele_of(row: dict[str, str]) -> str:
    """allele_name, else point_mutation, else gene_symbol (never empty key)."""
    return row.get("allele_name") or row.get("point_mutation") or row.get("gene_symbol") or "NA"


def build_labels(
    variants: pd.DataFrame,
    ast: pd.DataFrame,
    drug_allowlist: set[str] | None = G1_DRUGS,
    breakpoints: dict[str, tuple[float, float]] | None = None,
) -> tuple[pd.DataFrame, dict[str, int]]:
    """Join gene-genome pairs with genome x drug AST aggregates.

    Returns (labels_df with LABEL_COLUMNS, run stats dict).
    """
    missing_v = [c for c in VARIANT_COLUMNS if c not in variants.columns]
    missing_a = [c for c in ("genome_id", "drug", "sir", "mic_value") if c not in ast.columns]
    if missing_v:
        raise ValueError(f"variants table missing columns: {missing_v}")
    if missing_a:
        raise ValueError(f"AST table missing columns: {missing_a}")

    # --- gene-genome pairs (unique genome x allele) ------------------------
    v = variants.copy()
    v["allele"] = [_allele_of(row) for row in v.to_dict("records")]
    pairs = v[["genome_id", "species", "gene_symbol", "allele"]].drop_duplicates()
    pairs = pairs.drop_duplicates(subset=["genome_id", "allele"], keep="first")
    pairs["gene_seq_id"] = pairs["genome_id"] + "|" + pairs["allele"]
    pairs["family"] = [
        parse_family(a, g) for a, g in zip(pairs["allele"], pairs["gene_symbol"], strict=True)
    ]

    # --- genome x drug AST aggregates -------------------------------------
    stats = {"ast_records": len(ast), "groups": 0, "conflict_groups": 0,
             "unresolved_groups": 0, "mic_fallback_groups": 0}
    agg_rows = []
    for (genome_id, drug_raw), grp in ast.groupby(["genome_id", "drug"], sort=True):
        drug = normalize_drug(str(drug_raw))
        if drug_allowlist is not None and drug not in drug_allowlist:
            continue
        species = str(grp["species"].iloc[0]) if "species" in grp.columns else ""
        labels, mics, years = [], [], []
        had_sir = False
        for rec in grp.to_dict("records"):
            if str(rec.get("sir", "")).strip():
                had_sir = True
            labels.append(
                resolve_record(
                    str(rec.get("sir", "")), str(rec.get("mic_value", "")),
                    str(rec.get("mic_sign", "")), str(rec.get("mic_unit", "")),
                    species, drug, breakpoints,
                )
            )
            try:
                mics.append(float(rec.get("mic_value", "")))
            except (TypeError, ValueError):
                pass
            year = str(rec.get("collection_year", "") or "").strip()
            if year:
                years.append(year)
        stats["groups"] += 1
        sir, conflict = aggregate_labels(labels)
        if sir is None:
            stats["unresolved_groups"] += 1
            continue
        if conflict:
            stats["conflict_groups"] += 1
        if not had_sir:
            stats["mic_fallback_groups"] += 1  # label came from MIC breakpoints only
        agg_rows.append({
            "genome_id": str(genome_id),
            "drug": drug,
            "sir": sir,
            "mic": max(mics) if mics else math.nan,
            "n_records": len(grp),
            "conflict_flag": conflict,
            "collection_year": years[0] if years else "",
        })
    aggs = pd.DataFrame(agg_rows)
    if aggs.empty:
        return pd.DataFrame(columns=LABEL_COLUMNS), stats

    # --- expand pairs x AST of the same genome ----------------------------
    merged = pairs.merge(aggs, on="genome_id", how="inner")
    labels = merged.rename(columns={"allele": "allele_name"})[
        ["gene_seq_id", "genome_id", "species", "gene_symbol", "allele_name",
         "drug", "sir", "mic", "n_records", "conflict_flag",
         "collection_year", "family"]
    ]
    labels = labels.sort_values(["gene_seq_id", "drug"], kind="mergesort").reset_index(drop=True)
    stats["label_rows"] = len(labels)
    return labels, stats


def write_log(log_path: Path, stats: dict, out: Path) -> None:
    stamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
    line = (
        f"{stamp} out={out} rows={stats.get('label_rows', 0)} "
        f"groups={stats['groups']} conflicts={stats['conflict_groups']} "
        f"unresolved={stats['unresolved_groups']} "
        f"mic_fallback={stats.get('mic_fallback_groups', 0)} "
        f"ast_records={stats['ast_records']}\n"
    )
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("a", encoding="utf-8") as fh:
        fh.write(line)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="build gene-genome x drug labels (stage 4 step 14)")
    ap.add_argument("--variants", type=Path, default=DEFAULT_VARIANTS,
                    help="amrfinder_variants.csv (long table)")
    ap.add_argument("--ast", type=Path, default=DEFAULT_AST, help="bvbrc_ast_raw.csv")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT, help="output labels csv")
    ap.add_argument("--log", type=Path, default=DEFAULT_LOG, help="run log (append)")
    ap.add_argument("--all-drugs", action="store_true",
                    help="keep every AST drug instead of the G1 main-table list")
    ap.add_argument("--breakpoints", type=Path, default=None,
                    help='JSON {drug: [s_max, r_min]} (mg/L) overriding the placeholders')
    args = ap.parse_args(argv)

    for path in (args.variants, args.ast):
        if not path.is_file():
            print(f"ERROR: input not found: {path}", file=sys.stderr)
            return 2

    breakpoints = dict(BREAKPOINTS)
    if args.breakpoints is not None:
        override = json.loads(args.breakpoints.read_text(encoding="utf-8"))
        if isinstance(override, dict) and "breakpoints" in override:
            override = override["breakpoints"]
        breakpoints.update({normalize_drug(k): (float(v[0]), float(v[1]))
                            for k, v in override.items()})

    variants = pd.read_csv(args.variants, dtype=str, keep_default_na=False)
    ast = pd.read_csv(args.ast, dtype=str, keep_default_na=False)
    allowlist = None if args.all_drugs else G1_DRUGS
    labels, stats = build_labels(variants, ast, drug_allowlist=allowlist,
                                 breakpoints=breakpoints)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    labels.to_csv(args.out, index=False)
    write_log(args.log, stats, args.out)
    print(f"[14] {len(labels)} label rows -> {args.out}")
    print(f"[14] AST groups={stats['groups']} conflict={stats['conflict_groups']} "
          f"unresolved_dropped={stats['unresolved_groups']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
