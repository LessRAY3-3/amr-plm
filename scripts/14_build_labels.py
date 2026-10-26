#!/usr/bin/env python3
"""Build conservative GENOME x drug labels, never gene-level phenotype labels.

Only explicitly laboratory evidence is eligible. Prediction markers in ANY source
field win. Unknown evidence is quarantined, conflicting S/I/R groups are excluded,
and Intermediate/SDD/Nonsusceptible are not relabelled as binary S/R. MIC-only rows
require an explicit, versioned breakpoint configuration; there are no defaults.
All original rows stay in the input snapshot; audit outputs refer to its SHA256.

Genome labels never hold out KPC carriers: study A (strain-level main table)
keeps every accepted genome x drug row. The study B red line (D179Y and other
Ω-loop variants, proposal §2) is enforced at the ALLELE level instead, via
study_b_d179y_exclusion.csv generated here from bla_variant_labels.csv — an
input for stage 7, never a genome-level filter of this table.
"""
from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path

import pandas as pd

from amr_contract import classify_source, collection_year, normalize_drug, sha256_file

REPO = Path(__file__).resolve().parents[1]
PROCESSED = REPO / "data/processed"
G1_DRUGS = {
    "ampicillin", "piperacillin/tazobactam", "cefotaxime", "ceftazidime",
    "ceftriaxone", "aztreonam", "meropenem", "imipenem", "ertapenem",
    "cefpodoxime", "ceftazidime/avibactam",
}
SIR_MAP = {"resistant": "R", "susceptible": "S", "intermediate": "I",
           "r": "R", "s": "S", "i": "I"}
LABEL_COLUMNS = ["genome_id", "species", "drug", "sir", "collection_year", "families",
                 "holdout_reason", "n_records", "n_resolved", "testing_standards"]
EXCLUSION_COLUMNS = ["allele", "gene_family", "exclusion_reason", "variants_json"]
# Sequential window (inclusive) of the class-A Ω-loop in bla_variant_labels.csv
# numbering; KPC sequential D178Y equals the literature Ambler D179Y.
OMEGA_LOOP_WINDOW = range(163, 183)
KPC_D179Y_REASON = "kpc_d178y_equals_ambler_d179y"
OMEGA_REASON = "omega_loop_sequential_163_182"


def parse_family(allele: str | None, gene_symbol: str | None = None) -> str:
    for value in (gene_symbol, allele):
        for family, pattern in (("CTX-M", r"CTX[ _-]?M"), ("TEM", r"TEM"),
                                ("SHV", r"SHV"), ("KPC", r"KPC"), ("OXA", r"OXA")):
            if re.search(pattern, (value or "").upper()):
                return family
    return "OTHER"


def mic_to_sir(value, sign, unit, species, drug, breakpoints=None):
    """Classify an entire censored interval only when all its values agree.

    breakpoints is an explicitly supplied {(species, drug): (S_max, R_min)}.
    Values between the bounds are I; unknown units/signs or spanning intervals
    are unresolved. No rounding to a dilution step or assumed assay range.
    """
    if not breakpoints or not math.isfinite(value) or value < 0:
        return None
    unit = str(unit).strip().lower().replace("µ", "u").replace("μ", "u")
    if unit not in {"mg/l", "ug/ml", "mcg/ml"}:
        return None
    bp = breakpoints.get((species, normalize_drug(drug)))
    if bp is None:
        return None
    s, r = bp
    sign = str(sign).strip().replace("≤", "<=").replace("≥", ">=")
    if sign in {"", "="}:
        return "S" if value <= s else "R" if value >= r else "I"
    if sign in {"<", "<="}:
        return "S" if value <= s else None
    if sign in {">", ">="}:
        return "R" if value >= r else None
    return None


def load_breakpoints(path):
    """Require provenance and exact species/standard matching for MIC fallback."""
    if path is None:
        return None
    cfg = json.loads(Path(path).read_text())
    for key in ("standard", "version", "source_url", "entries"):
        if not cfg.get(key):
            raise ValueError(f"breakpoint config requires {key}")
    if not str(cfg["source_url"]).startswith("https://"):
        raise ValueError("breakpoints require an HTTPS source URL")
    seen = set()
    for entry in cfg["entries"]:
        key = (entry["species"], normalize_drug(entry["drug"]))
        s, r = float(entry["s_max"]), float(entry["r_min"])
        if key in seen or not all(map(math.isfinite, (s, r))) or not 0 <= s < r:
            raise ValueError("duplicate or invalid breakpoint entry")
        seen.add(key)
    return cfg


def resolve_record(rec, cfg=None):
    raw = str(rec.get("sir", "")).strip().lower()
    if raw in SIR_MAP:
        return SIR_MAP[raw], "reported_sir"
    # These categories are not equivalent to R or S, and MIC must not override them.
    if raw not in {"", "not defined"}:
        return None, "unsupported_phenotype"
    if cfg is None:
        return None, "mic_requires_versioned_breakpoints"
    standard = str(rec.get("testing_standard", "")).strip().lower()
    if standard != str(cfg["standard"]).strip().lower():
        return None, "breakpoint_standard_mismatch"
    try:
        value = float(rec.get("mic_value", ""))
    except (TypeError, ValueError):
        return None, "invalid_mic"
    table = {(e["species"], normalize_drug(e["drug"])):
             (float(e["s_max"]), float(e["r_min"])) for e in cfg["entries"]}
    lab = mic_to_sir(value, rec.get("mic_sign", ""), rec.get("mic_unit", ""),
                     rec["species"], rec["drug"], table)
    return lab, "mic_converted" if lab else "mic_unresolved"


def aggregate_labels(values):
    labels = set(x for x in values if x)
    if len(labels) > 1:
        return None, True
    return (next(iter(labels)) if labels else None), False


def gene_inventory(variants):
    """Calling annotations are features, not per-gene AST labels."""
    required = {"genome_id", "species", "gene_symbol", "contig", "start", "stop",
                "point_mutation", "method", "coverage", "identity"}
    if required - set(variants):
        raise ValueError(f"variants missing {sorted(required - set(variants))}")
    v = variants.copy()
    keys = ["genome_id", "contig", "start", "stop", "gene_symbol"]
    if v.duplicated(keys).any():
        raise ValueError("duplicate calling locus")
    v["sequence_id"] = v[keys].agg("|".join, axis=1)
    point = v.point_mutation.eq("1") | v.method.str.startswith("POINT")
    bla = v.gene_symbol.str.startswith("bla")
    v["call_kind"] = "chromosomal_point"
    v.loc[bla & ~point, "call_kind"] = "bla_protein"
    v.loc[bla & point, "call_kind"] = "bla_promoter_point"
    v["family"] = [parse_family(None, s) if b else "OTHER"
                   for s, b in zip(v.gene_symbol, bla & ~point, strict=True)]
    coverage = pd.to_numeric(v.coverage, errors="raise")
    v["feature_eligible"] = ((coverage >= 90) & ~v.method.str.contains("PARTIAL|INTERNAL_STOP"))
    return v.sort_values(keys, kind="stable").reset_index(drop=True)


def build_labels(variants, ast, breakpoint_config=None, drug_allowlist=G1_DRUGS):
    required = {"genome_id", "species", "drug", "sir", "evidence", "method"}
    if required - set(ast):
        raise ValueError(f"AST missing {sorted(required - set(ast))}")
    inv = gene_inventory(variants)
    a = ast.copy().reset_index(drop=True)
    a["raw_row_index"] = a.index
    a["drug"] = a.drug.map(normalize_drug)
    records = a.to_dict("records")
    a["source_status"] = [classify_source(r) for r in records]
    resolved = [resolve_record(r, breakpoint_config) if s == "confirmed_laboratory"
                else (None, s) for r, s in zip(records, a.source_status, strict=True)]
    a["resolved_label"] = [v[0] or "" for v in resolved]
    a["reason"] = [v[1] for v in resolved]
    a["parsed_year"] = [collection_year(r) for r in records]
    meta = {}
    for genome, g in a.groupby("genome_id", sort=True):
        if g.species.nunique() != 1:
            raise ValueError(f"inconsistent species: {genome}")
        years = set(g.parsed_year) - {""}
        meta[genome] = {"species": g.species.iloc[0],
                        "collection_year": next(iter(years)) if len(years) == 1 else ""}
    family_map = inv[inv.call_kind.eq("bla_protein")].groupby("genome_id").family.agg(
        lambda s: ";".join(sorted(set(s)))).to_dict()
    # v4 ruling: KPC carriers stay in the study A development table; the study B
    # D179Y/Ω-loop red line is allelic (study_b_d179y_exclusion.csv), not a
    # genome holdout here.
    if set(inv.genome_id) - set(meta):
        raise ValueError("calling genomes absent from AST cohort")
    # Use the entire AST cohort, including zero-hit genomes; never inner-join on hits.
    rows, groups = [], []
    n_partial_groups = 0
    eligible = a[a.source_status.eq("confirmed_laboratory")]
    for (genome, drug), g in eligible.groupby(["genome_id", "drug"], sort=True):
        if drug_allowlist is not None and drug not in drug_allowlist:
            continue
        sir, conflict = aggregate_labels(g.resolved_label)
        reason = "conflict" if conflict else "unresolved" if sir is None else (
            "intermediate" if sir == "I" else "accepted")
        standards = ";".join(sorted(set(g.testing_standard) - {""}))
        n_resolved = int(g.resolved_label.ne("").sum())
        if n_resolved < len(g):
            n_partial_groups += 1
        groups.append({"genome_id": genome, "species": meta[genome]["species"],
                       "drug": drug, "reason": reason, "sir": sir or "",
                       "n_records": len(g), "testing_standards": standards})
        if reason != "accepted":
            continue
        rows.append({"genome_id": genome, **meta[genome], "drug": drug, "sir": sir,
                     "families": family_map.get(genome, ""),
                     "holdout_reason": "",
                     "n_records": len(g), "n_resolved": n_resolved,
                     "testing_standards": standards})
    labels = pd.DataFrame(rows, columns=LABEL_COLUMNS)
    audit = a[["raw_row_index", "genome_id", "drug", "source_status", "resolved_label", "reason"]]
    stats = {"sample_unit": "genome_id x drug", "ast_records": len(a),
             "ast_genomes": a.genome_id.nunique(), "source_rows": a.source_status.value_counts().to_dict(),
             "source_genomes": a.groupby("source_status").genome_id.nunique().to_dict(),
             "label_rows": len(labels), "label_genomes": labels.genome_id.nunique(),
             "intermediate_policy": "drop", "conflict_policy": "drop",
             "mic_policy": "disabled" if breakpoint_config is None else breakpoint_config,
             "holdout_policy": "none at genome level; study B D179Y/Ω-loop red line is "
                              "allelic (study_b_d179y_exclusion.csv)",
             "group_outcomes": pd.Series([g["reason"] for g in groups], dtype=str).value_counts().to_dict(),
             "groups_n_resolved_lt_n_records": n_partial_groups,
             "calling": {"rows": len(inv), "genomes_with_hits": inv.genome_id.nunique(),
                         "zero_hit_genomes": len(set(meta) - set(inv.genome_id)),
                         "methods": inv.method.value_counts().to_dict(),
                         "feature_ineligible_rows": int((~inv.feature_eligible).sum())}}
    return labels, inv, audit, pd.DataFrame(groups), stats


def gate_counts(labels):
    rows = []
    for species in ("Escherichia coli", "Klebsiella pneumoniae"):
        for drug in sorted(G1_DRUGS):
            g = labels[labels.species.eq(species) & labels.drug.eq(drug)]
            development = g[g.holdout_reason.eq("")]
            nr, ns = int(development.sir.eq("R").sum()), int(development.sir.eq("S").sum())
            # Feasibility only; this is not evidence of independent clone counts.
            verdict = "COUNT_PASS_PENDING_CLONE_QC" if len(development) >= 300 and min(nr, ns) >= 30 else "CASE_ONLY"
            rows.append({"species": species, "drug": drug, "n_genomes": len(g),
                         "n_development": len(development), "n_R": nr, "n_S": ns,
                         "n_reserved": len(g) - len(development), "verdict": verdict})
    return pd.DataFrame(rows)


def parse_variants_json(allele: str, raw: object) -> list:
    """variants_json -> variant list; blank/'null' means a 0-variant allele.

    WT/reference alleles legitimately carry zero variants (bla_variant_labels
    records "[]" for them). They are covered as not_applicable, never a
    failure. Malformed JSON fails with the allele named instead of an
    anonymous traceback.
    """
    text = "" if raw is None else str(raw).strip()
    if text in ("", "null", "None"):
        return []
    try:
        variants = json.loads(text)
    except json.JSONDecodeError as exc:
        raise ValueError(f"{allele}: malformed variants_json ({exc})") from exc
    if variants is None:
        return []
    if not isinstance(variants, list):
        raise ValueError(
            f"{allele}: variants_json must be a list, got {type(variants).__name__}")
    return variants


def study_b_exclusion(bla_labels):
    """Alleles barred from study B supervised training (stage 7 input).

    Two criteria on bla_variant_labels.csv (sequential positions, the numbering
    the file already carries): KPC-family alleles carrying D178Y — the
    literature Ambler D179Y — plus every allele with any variant inside the
    Ω-loop window 163-182. Reasons join with ";" when both match; each row keeps
    the full variants_json. 0-variant WT/reference alleles carry nothing to
    exclude and stay out of the table. Genome-level labels are never filtered
    by this table.
    """
    required = {"allele", "gene_family", "variants_json"}
    if required - set(bla_labels):
        raise ValueError(f"bla variant labels missing {sorted(required - set(bla_labels))}")
    rows = []
    for rec in bla_labels.to_dict("records"):
        variants = parse_variants_json(rec["allele"], rec["variants_json"])
        reasons = []
        if rec["gene_family"] == "KPC" and any(
                v.get("pos") == 178 and v.get("ref_aa") == "D" and v.get("mut_aa") == "Y"
                for v in variants):
            reasons.append(KPC_D179Y_REASON)
        if any(v.get("pos") in OMEGA_LOOP_WINDOW for v in variants):
            reasons.append(OMEGA_REASON)
        if reasons:
            rows.append({"allele": rec["allele"], "gene_family": rec["gene_family"],
                         "exclusion_reason": ";".join(reasons),
                         "variants_json": rec["variants_json"]})
    table = pd.DataFrame(rows, columns=EXCLUSION_COLUMNS)
    table = table.sort_values(["gene_family", "allele"], kind="stable").reset_index(drop=True)
    if table.allele.duplicated().any():
        raise ValueError("duplicate allele in study B exclusion table")
    return table


def omega_exclusion_coverage(bla_labels, table) -> dict:
    """Explainable Ω-loop exclusion coverage report; fail-closed on real holes.

    Coverage = every allele whose variants hit the red line (KPC D178Y or any
    Ω-loop window position) sits in the exclusion table. A 0-variant
    WT/reference allele has nothing to cover: it is reported as
    not_applicable and can never fail this check. A genuine hole (or an
    exclusion row without a red-line variant) raises with the alleles named.
    """
    excluded = set(table["allele"]) if len(table) else set()
    scanned = with_variants = 0
    zero_variant: list[str] = []
    hits: list[str] = []
    for rec in bla_labels.to_dict("records"):
        scanned += 1
        variants = parse_variants_json(rec["allele"], rec.get("variants_json"))
        if not variants:
            zero_variant.append(rec["allele"])
            continue
        with_variants += 1
        kpc_d178y = rec["gene_family"] == "KPC" and any(
            v.get("pos") == 178 and v.get("ref_aa") == "D" and v.get("mut_aa") == "Y"
            for v in variants)
        if kpc_d178y or any(v.get("pos") in OMEGA_LOOP_WINDOW for v in variants):
            hits.append(rec["allele"])
    uncovered = sorted(set(hits) - excluded)
    if uncovered:
        raise ValueError(
            "omega-loop exclusion coverage incomplete (uncovered alleles): "
            + ", ".join(uncovered))
    unsound = sorted(excluded - set(hits))
    if unsound:
        raise ValueError(
            "omega-loop exclusion lists alleles without a red-line variant: "
            + ", ".join(unsound))
    return {
        "window": "sequential 163-182 inclusive (class-A omega-loop conservative superset)",
        "alleles_scanned": scanned,
        "alleles_with_variants": with_variants,
        "zero_variant_not_applicable": sorted(zero_variant),
        "zero_variant_policy": "0-variant WT/reference alleles have nothing to "
                               "exclude: not_applicable, never a failure",
        "red_line_hits": sorted(hits),
        "covered_in_exclusion_table": sorted(hits),
        "uncovered": [],
        "status": "ok",
    }


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--variants", type=Path, default=PROCESSED / "amrfinder_variants.csv")
    ap.add_argument("--ast", type=Path, default=PROCESSED / "bvbrc_ast_raw.csv")
    ap.add_argument("--out-dir", type=Path, default=PROCESSED / "audit_v3")
    ap.add_argument("--breakpoints", type=Path)
    ap.add_argument("--bla-variants", type=Path, default=PROCESSED / "bla_variant_labels.csv")
    ap.add_argument("--exclusion-out", type=Path,
                    default=PROCESSED / "study_b_d179y_exclusion.csv")
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    cfg = load_breakpoints(args.breakpoints)
    v = pd.read_csv(args.variants, dtype=str, keep_default_na=False)
    a = pd.read_csv(args.ast, dtype=str, keep_default_na=False)
    labels, inv, audit, groups, stats = build_labels(v, a, cfg)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    outputs = {"labels_genome_drug.csv": labels, "gene_inventory.csv": inv,
               "ast_record_audit.csv": audit, "ast_group_audit.csv": groups,
               "g1_counts.csv": gate_counts(labels)}
    for name, df in outputs.items():
        df.to_csv(args.out_dir / name, index=False)
    bla = pd.read_csv(args.bla_variants, dtype=str, keep_default_na=False)
    exclusion = study_b_exclusion(bla)
    args.exclusion_out.parent.mkdir(parents=True, exist_ok=True)
    exclusion.to_csv(args.exclusion_out, index=False)
    stats["study_b_exclusion"] = {
        "source": str(args.bla_variants), "source_sha256": sha256_file(args.bla_variants),
        "output": str(args.exclusion_out), "output_sha256": sha256_file(args.exclusion_out),
        "rows": len(exclusion),
        "by_reason": exclusion.exclusion_reason.value_counts().to_dict(),
        "by_family": exclusion.gene_family.value_counts().to_dict(),
        "omega_coverage": omega_exclusion_coverage(bla, exclusion),
        "role": "stage-7 study B allelic input; genome labels are not filtered by this table"}
    stats["inputs"] = {str(p): sha256_file(p) for p in (args.ast, args.variants)}
    stats["outputs"] = {name: {"sha256": sha256_file(args.out_dir / name), "rows": len(df)}
                        for name, df in outputs.items()}
    stats["G1"] = {"criterion": "per species/drug development genomes >=300; R>=30; S>=30; clone QC required",
                   "verdict": "PENDING_CLONE_QC", "read_unit": "independent genomes, not expanded rows"}
    stats["G1.5"] = {"verdict": "PENDING", "reason": "catalog detectability is not a phenotype benchmark",
                     "criterion": "per species/drug confirmed R>=30,S>=30,n>=300; callable negatives and clone QC required"}
    (args.out_dir / "data_audit.json").write_text(json.dumps(stats, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps({k: stats[k] for k in ("source_rows", "label_rows", "label_genomes", "group_outcomes")}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
