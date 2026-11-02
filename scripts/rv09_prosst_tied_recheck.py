#!/usr/bin/env python
"""Erratum 2026-11-02: before/after comparison for the ProSST tied-LM-head recompute.

The pre-fix ProSST artifacts were scored on a randomly initialised masked-LM head
(``scripts/23_prosst_score.py`` docstring); the recompute re-scores the identical
structure tokens with the head tied to the checkpoint's input embeddings. This
script puts the two side by side — scan, panel, G3b AUROC口径, top-40 enrichment,
the D178Y rank that the case report leans on, and the panel percentile claims — and
writes ``results/prosst_untied_erratum/recheck_summary.{csv,md}`` plus a provenance
JSON for the erratum.

口径 is validated first: the ESM2/ESMC-600M/ESMC-6B AUROC and top40 numbers are
recomputed here from the existing scan + eval-detail files and must reproduce
``results/g3b_kpc2/g3b_auroc_summary_v2.csv`` exactly, so any ProSST difference is
attributable to the head, not to a different statistic.

Usage (no torch needed — .venv-ci layer):
    .venv-ci/bin/python scripts/rv09_prosst_tied_recheck.py
"""
from __future__ import annotations

import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import roc_auc_score

REPO = Path(__file__).resolve().parents[1]
G3B_DIR = REPO / "results" / "g3b_kpc2"
PANEL_DIR = REPO / "results" / "prosst_kpc_panel"
OUT_DIR = REPO / "results" / "prosst_untied_erratum"
DETAIL = G3B_DIR / "esmc-6b__kpc2_eval_detail.csv"
SUMMARY_V2 = G3B_DIR / "g3b_auroc_summary_v2.csv"
ERRATUM_ID = "prosst_untied_head_2026-11-02"
#: alleles the report narrative names explicitly (docs/case_report_numbers.md)
NAMED_ALLELES = [
    "KPC-2", "KPC-3", "KPC-31", "KPC-33", "KPC-47", "KPC-84", "KPC-110",
    "KPC-125", "KPC-134", "KPC-203", "KPC-10",
]
#: the design-check value for S181T quoted in docs (cannot be recomputed here:
#: those structures live on m3), kept only to locate it in the panel distribution
DESIGN_S181T = 0.764249


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_scan(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    if df["mutant"].duplicated().any():
        raise SystemExit(f"duplicate mutants in {path}")
    return df


def load_labels() -> pd.DataFrame:
    detail = pd.read_csv(DETAIL)
    if detail["mutant"].duplicated().any():
        raise SystemExit(f"duplicate mutants in {DETAIL}")
    return detail[["mutant", "label"]].astype({"label": int})


def auroc_and_top40(scan: pd.DataFrame, labels: pd.DataFrame) -> dict:
    """zs_02_g3_stats口径: inner join on mutant, AUROC + top40_by_dllr_enrichment."""
    merged = scan[["mutant", "dllr"]].merge(labels, on="mutant", how="inner",
                                            validate="one_to_one")
    if len(merged) != len(scan):
        raise SystemExit(f"join lost rows: scan={len(scan)} joined={len(merged)}")
    y = merged["label"].to_numpy(dtype=int)
    s = merged["dllr"].to_numpy(dtype=float)
    beneficial = set(merged.loc[y == 1, "mutant"])
    top40 = set(merged.nlargest(40, "dllr")["mutant"])
    return {
        "n": int(len(merged)),
        "n_beneficial": int(y.sum()),
        "auroc": float(roc_auc_score(y, s)),
        "top40_hits": int(len(top40 & beneficial)),
        "top40_fraction": float(len(top40 & beneficial) / 40),
    }


def rank_desc(df: pd.DataFrame, mutant: str) -> tuple[int, int]:
    """Descending rank of `mutant` by dllr (1 = highest) and the number of rows."""
    order = df.sort_values("dllr", ascending=False).reset_index(drop=True)
    idx = order.index[order["mutant"] == mutant]
    if len(idx) == 0:
        raise SystemExit(f"{mutant} not in scan")
    return int(idx[0]) + 1, len(order)


def pctile(values: pd.Series, x: float) -> float:
    """Fraction of `values` strictly below x (percentile of x in that sample)."""
    arr = values.to_numpy(dtype=float)
    return float((arr < x).mean() * 100.0)


def compare_scan(old: pd.DataFrame, new: pd.DataFrame, labels: pd.DataFrame,
                 rows: list[dict]) -> dict:
    if list(old["mutant"]) != list(new["mutant"]):
        note = "mutant set/order differs between runs"
    else:
        note = "identical mutant set and row order"
    delta = new["dllr"].to_numpy(dtype=float) - old["dllr"].to_numpy(dtype=float)
    stats = {
        "rows_old": int(len(old)),
        "rows_new": int(len(new)),
        "mean_old": float(old["dllr"].mean()),
        "mean_new": float(new["dllr"].mean()),
        "std_old": float(old["dllr"].std()),
        "std_new": float(new["dllr"].std()),
        "min_old": float(old["dllr"].min()),
        "min_new": float(new["dllr"].min()),
        "max_old": float(old["dllr"].max()),
        "max_new": float(new["dllr"].max()),
        "abs_delta_mean": float(np.abs(delta).mean()),
        "abs_delta_max": float(np.abs(delta).max()),
        "pearson_r": float(pearsonr(old["dllr"], new["dllr"]).statistic),
        "spearman_rho": float(spearmanr(old["dllr"], new["dllr"]).statistic),
    }
    paired = (("rows", "rows_old", "rows_new"), ("mean", "mean_old", "mean_new"),
              ("std", "std_old", "std_new"), ("min", "min_old", "min_new"),
              ("max", "max_old", "max_new"))
    for name, ok, nk in paired:
        rows.append({"section": "scan", "metric": name, "old": stats[ok],
                     "new": stats[nk], "value": stats[nk], "note": note})
    for key in ("abs_delta_mean", "abs_delta_max", "pearson_r", "spearman_rho"):
        rows.append({"section": "scan", "metric": key, "old": "", "new": "",
                     "value": stats[key],
                     "note": "new - old, over the same 5567 mutants"
                             if key.startswith("abs") else "old vs new"})
    a_old = auroc_and_top40(old, labels)
    a_new = auroc_and_top40(new, labels)
    rows.append({"section": "scan", "metric": "auroc", "old": a_old["auroc"],
                 "new": a_new["auroc"], "value": a_new["auroc"],
                 "note": f"n={a_new['n']} beneficial={a_new['n_beneficial']} "
                         f"(point estimate; CI comes from rv01)"})
    rows.append({"section": "scan", "metric": "top40_hits", "old": a_old["top40_hits"],
                 "new": a_new["top40_hits"], "value": a_new["top40_hits"],
                 "note": f"fraction old={a_old['top40_fraction']:.4f} "
                         f"new={a_new['top40_fraction']:.4f} of 40"})
    for mutant in ("D178Y", "D178N", "S181T"):
        o = old.loc[old["mutant"] == mutant, "dllr"]
        n = new.loc[new["mutant"] == mutant, "dllr"]
        if o.empty or n.empty:
            rows.append({"section": "scan", "metric": f"{mutant}_dllr",
                         "old": "missing", "new": "missing", "value": "",
                         "note": "mutant not in scan"})
            continue
        r_old, nrows = rank_desc(old[["mutant", "dllr"]], mutant)
        r_new, _ = rank_desc(new[["mutant", "dllr"]], mutant)
        rows.append({"section": "scan", "metric": f"{mutant}_dllr",
                     "old": float(o.iloc[0]), "new": float(n.iloc[0]),
                     "value": float(n.iloc[0]),
                     "note": f"desc rank {r_old}/{nrows} -> {r_new}/{nrows}"})
    return {"stats": stats, "auroc_old": a_old, "auroc_new": a_new,
            "join_note": note}


def compare_panel(old: pd.DataFrame, new: pd.DataFrame, rows: list[dict]) -> dict:
    old_ok = old[old["status"] == "ok"].copy()
    new_ok = new[new["status"] == "ok"].copy()
    old_ok["prosst_score"] = old_ok["prosst_score"].astype(float)
    new_ok["prosst_score"] = new_ok["prosst_score"].astype(float)
    joined = old_ok[["variant", "prosst_score"]].merge(
        new_ok[["variant", "prosst_score"]], on="variant", suffixes=("_old", "_new"))
    joined["delta"] = joined["prosst_score_new"] - joined["prosst_score_old"]
    joined["pctile_old"] = [pctile(old_ok["prosst_score"], v)
                            for v in joined["prosst_score_old"]]
    joined["pctile_new"] = [pctile(new_ok["prosst_score"], v)
                            for v in joined["prosst_score_new"]]
    delta = joined["delta"].to_numpy(dtype=float)
    summary = {
        "rows_old": int(len(old)), "rows_new": int(len(new)),
        "ok_old": int(len(old_ok)), "ok_new": int(len(new_ok)),
        "error_old": int((old["status"] != "ok").sum()),
        "error_new": int((new["status"] != "ok").sum()),
        "mean_old": float(old_ok["prosst_score"].mean()),
        "mean_new": float(new_ok["prosst_score"].mean()),
        "std_old": float(old_ok["prosst_score"].std()),
        "std_new": float(new_ok["prosst_score"].std()),
        "min_old": float(old_ok["prosst_score"].min()),
        "min_new": float(new_ok["prosst_score"].min()),
        "max_old": float(old_ok["prosst_score"].max()),
        "max_new": float(new_ok["prosst_score"].max()),
        "abs_delta_mean": float(np.abs(delta).mean()),
        "abs_delta_max": float(np.abs(delta).max()),
        "pearson_r": float(pearsonr(joined["prosst_score_old"],
                                    joined["prosst_score_new"]).statistic),
        "spearman_rho": float(spearmanr(joined["prosst_score_old"],
                                        joined["prosst_score_new"]).statistic),
    }
    for base in ("rows", "ok", "error", "mean", "std", "min", "max"):
        rows.append({"section": "panel", "metric": base,
                     "old": summary[f"{base}_old"], "new": summary[f"{base}_new"],
                     "value": summary[f"{base}_new"], "note": ""})
    for key in ("abs_delta_mean", "abs_delta_max", "pearson_r", "spearman_rho"):
        rows.append({"section": "panel", "metric": key, "old": "", "new": "",
                     "value": summary[key], "note": "new - old, over variants "
                                                    "scored ok in both runs"})
    top_new = new_ok.nlargest(5, "prosst_score")
    rows.append({"section": "panel", "metric": "top5_variants_new", "value": "",
                 "note": ", ".join(f"{r.variant}={r.prosst_score:.6f}"
                                   for r in top_new.itertuples())})
    top_old = old_ok.nlargest(5, "prosst_score")
    rows.append({"section": "panel", "metric": "top5_variants_old", "value": "",
                 "note": ", ".join(f"{r.variant}={r.prosst_score:.6f}"
                                   for r in top_old.itertuples())})
    return {"summary": summary, "table": joined}


def validate_kou_jing(rows: list[dict]) -> list[dict]:
    """Recompute the ESM rows and confirm they match summary_v2 (口径 check)."""
    labels = load_labels()
    v2 = pd.read_csv(SUMMARY_V2)
    checks = []
    for model in ("esm2-650m", "esmc-600m", "esmc-6b"):
        scan = load_scan(G3B_DIR / f"{model}__kpc2_full_scan.csv")
        got = auroc_and_top40(scan, labels)
        ref_auc = v2[(v2["model"] == model) &
                     (v2["baseline"] == "masked_marginal_dllr")]["auroc"]
        ref_top = v2[(v2["model"] == model) &
                     (v2["baseline"] == "top40_by_dllr_enrichment")]["auroc"]
        ok_auc = bool(len(ref_auc)) and abs(float(ref_auc.iloc[0]) - got["auroc"]) < 1e-12
        ok_top = bool(len(ref_top)) and abs(float(ref_top.iloc[0])
                                            - got["top40_fraction"]) < 1e-12
        checks.append({"model": model, "auroc": got["auroc"],
                       "auroc_matches_summary_v2": ok_auc,
                       "top40_fraction": got["top40_fraction"],
                       "top40_matches_summary_v2": ok_top})
        rows.append({"section": "口径", "metric": f"{model}_auroc_reproduced",
                     "value": got["auroc"],
                     "note": f"auroc match={ok_auc} top40 match={ok_top}"})
    if not all(c["auroc_matches_summary_v2"] and c["top40_matches_summary_v2"]
               for c in checks):
        raise SystemExit(f"口径 validation failed: {checks}")
    return checks


def md_table(df: pd.DataFrame, columns: list[str], header: str) -> list[str]:
    lines = [f"### {header}", "", "| " + " | ".join(columns) + " |",
             "|" + "---|" * len(columns)]
    for row in df[columns].itertuples(index=False):
        cells = []
        for value in row:
            if isinstance(value, (float, np.floating)):
                cells.append(f"{value:.6f}")
            else:
                cells.append("" if value is None else str(value))
        lines.append("| " + " | ".join(cells) + " |")
    lines.append("")
    return lines


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--out-dir", type=Path, default=OUT_DIR)
    p.add_argument("--old-scan", type=Path,
                   default=G3B_DIR / "prosst-2048__kpc2_full_scan.csv")
    p.add_argument("--new-scan", type=Path,
                   default=G3B_DIR / "prosst-2048__kpc2_full_scan_tied.csv")
    p.add_argument("--control-scan", type=Path,
                   default=G3B_DIR / "prosst-2048__kpc2_full_scan_tied2.csv")
    p.add_argument("--old-panel", type=Path, default=PANEL_DIR / "scores.csv")
    p.add_argument("--new-panel", type=Path, default=PANEL_DIR / "scores_tied.csv")
    p.add_argument("--control-panel", type=Path,
                   default=PANEL_DIR / "scores_tied2.csv")
    p.add_argument("--old-ci", type=Path, default=G3B_DIR / "prosst_g3b_ci_B10000.csv")
    p.add_argument("--new-ci", type=Path,
                   default=G3B_DIR / "prosst_g3b_ci_B10000_tied.csv")
    p.add_argument("--allow-overwrite", action="store_true")
    args = p.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    outputs = {
        "csv": out_dir / "recheck_summary.csv",
        "md": out_dir / "recheck_summary.md",
        "pairs": out_dir / "recheck_panel_pairs.csv",
        "prov": out_dir / "recheck_provenance.json",
    }
    for path in outputs.values():
        if path.exists() and not args.allow_overwrite:
            raise SystemExit(f"refusing to overwrite {path} (use --allow-overwrite)")

    rows: list[dict] = []
    checks = validate_kou_jing(rows)

    labels = load_labels()
    old_scan = load_scan(args.old_scan)
    new_scan = load_scan(args.new_scan)
    scan_result = compare_scan(old_scan, new_scan, labels, rows)

    old_panel = pd.read_csv(args.old_panel)
    new_panel = pd.read_csv(args.new_panel)
    panel_result = compare_panel(old_panel, new_panel, rows)
    pairs = panel_result["table"]
    named = pairs[pairs["variant"].isin(NAMED_ALLELES)].copy()
    named["rank_old"] = [
        int((pairs["prosst_score_old"] > v).sum()) + 1
        for v in named["prosst_score_old"]
    ]
    named["rank_new"] = [
        int((pairs["prosst_score_new"] > v).sum()) + 1
        for v in named["prosst_score_new"]
    ]
    n_scores = len(pairs)
    for row in named.itertuples(index=False):
        rows.append({"section": "panel_allele", "metric": row.variant,
                     "old": float(row.prosst_score_old),
                     "new": float(row.prosst_score_new),
                     "value": float(row.prosst_score_new),
                     "note": (f"pctile {row.pctile_old:.2f}->{row.pctile_new:.2f}; "
                              f"rank {row.rank_old}->{row.rank_new}/{n_scores}")})
    new_ok_scores = new_panel[new_panel["status"] == "ok"]["prosst_score"].astype(float)
    design_pctile_new = pctile(new_ok_scores, DESIGN_S181T)
    rows.append({"section": "panel_allele", "metric": "design_S181T_reference",
                 "old": DESIGN_S181T, "new": "not recomputed",
                 "value": design_pctile_new,
                 "note": f"uncitable: this value came from the untied head and its "
                         f"design structures are not on this machine; where that "
                         f"number sits in the new panel distribution = "
                         f"{design_pctile_new:.2f} percentile"})

    # reproducibility controls: second independent tied load must be byte-identical
    for label, fixed, control in (("scan", args.new_scan, args.control_scan),
                                  ("panel", args.new_panel, args.control_panel)):
        control = Path(control)
        if not control.is_file():
            rows.append({"section": "reproducibility", "metric": f"{label}_control",
                         "value": "", "note": "control run missing"})
            continue
        a, b = sha256_file(Path(fixed)), sha256_file(control)
        rows.append({"section": "reproducibility", "metric": f"{label}_sha_identical",
                     "value": a == b, "note": f"{a[:12]} vs {b[:12]}"})

    if args.new_ci and Path(args.new_ci).is_file():
        old_ci = pd.read_csv(args.old_ci)
        new_ci = pd.read_csv(args.new_ci)
        for name, frame in (("old", old_ci), ("new", new_ci)):
            row = frame.iloc[0]
            rows.append({"section": "g3b_ci_B10000", "metric": f"{name}_row",
                         "value": float(row["auroc"]),
                         "note": f"ci=[{row['ci_lo']:.6f}, {row['ci_hi']:.6f}]"})

    summary = pd.DataFrame(rows, columns=["section", "metric", "old", "new",
                                          "value", "note"])
    summary.to_csv(outputs["csv"], index=False)

    md = [f"# ProSST tied-head recheck — old vs new ({ERRATUM_ID})", "",
          f"produced {time.strftime('%Y-%m-%dT%H:%M:%S%z')} by "
          "`scripts/rv09_prosst_tied_recheck.py`.", "",
          "口径 validation (recomputed from the existing ESM scans, must match "
          "`g3b_auroc_summary_v2.csv`): "
          + "; ".join(f"{c['model']} AUROC={c['auroc']:.6f} "
                      f"top40={c['top40_fraction']:.4f} "
                      f"(match={c['auroc_matches_summary_v2']})"
                      for c in checks),
          "", "## G3b full scan", ""]
    md += md_table(summary[summary["section"] == "scan"], ["metric", "old", "new",
                                                           "value", "note"],
                   "scan metrics")
    md += ["## KPC panel", ""]
    md += md_table(summary[summary["section"] == "panel"],
                   ["metric", "old", "new", "value", "note"], "panel metrics")
    md += ["### Named alleles (old -> new)", ""]
    md += md_table(named[["variant", "prosst_score_old", "prosst_score_new", "delta",
                          "pctile_old", "pctile_new", "rank_old", "rank_new"]],
                   ["variant", "prosst_score_old", "prosst_score_new", "delta",
                    "pctile_old", "pctile_new", "rank_old", "rank_new"],
                   "named alleles")
    md += ["## Reproducibility controls / G3b CI", ""]
    md += md_table(summary[summary["section"].isin(["reproducibility",
                                                    "g3b_ci_B10000"])],
                   ["section", "metric", "value", "note"], "controls")
    outputs["md"].write_text("\n".join(md) + "\n")
    pairs.to_csv(outputs["pairs"], index=False)

    provenance = {
        "erratum": ERRATUM_ID,
        "produced_utc": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "script": {"path": str(Path(__file__).resolve()),
                   "sha256": sha256_file(Path(__file__).resolve())},
        "inputs": {str(Path(p).name): sha256_file(Path(p))
                   for p in (args.old_scan, args.new_scan, args.control_scan,
                             args.old_panel, args.new_panel, args.control_panel,
                             args.old_ci, args.new_ci, DETAIL, SUMMARY_V2)
                   if p and Path(p).is_file()},
        "outputs": {k: {"path": str(v), "sha256": sha256_file(v)}
                    for k, v in outputs.items() if k != "prov"},
        "auroc_new": scan_result["auroc_new"]["auroc"],
        "auroc_old": scan_result["auroc_old"]["auroc"],
        "join_note": scan_result["join_note"],
    }
    text = json.dumps(provenance, indent=2, ensure_ascii=False) + "\n"
    outputs["prov"].write_text(text)
    (out_dir / "recheck_provenance.sha256").write_text(
        f"{sha256_file(outputs['prov'])}  {outputs['prov'].name}\n")
    print(json.dumps({"outputs": {k: str(v) for k, v in outputs.items()},
                      "auroc_old": provenance["auroc_old"],
                      "auroc_new": provenance["auroc_new"]}, indent=2))


if __name__ == "__main__":
    main()
