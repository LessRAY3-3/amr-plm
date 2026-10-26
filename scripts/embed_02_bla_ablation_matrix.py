#!/usr/bin/env python3
"""Bla-ablation judgment matrix for family-split win cells (mechanism check).

Merges the canonical family paired-delta (full embedding) with the no-bla and
bla-only ablation runs (21_g2_paired_delta, logreg/rf, seeds 42/43/44) and
prints:
  - presence-side re-fit QC (max |auroc_presence| drift vs canonical, gate
    1e-3): any drift above the gate — or no comparable OK rows — aborts with a
    non-zero exit before the matrix is written
  - per win cell (pip-tazo / ertapenem / ampicillin): full vs no-bla vs bla-only
    delta AUROC + embedding-side chance excess (auroc_embedding - 0.5)
  - retention ratio = delta_only / delta_full
Mechanism criterion: no-bla embedding excess collapses to ~0 while bla-only
retains >=60% of the full increment.

Usage (repo root): ~/miniforge3/envs/amr/bin/python scripts/embed_02_bla_ablation_matrix.py
"""
from __future__ import annotations

import math
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
FULL = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
NO = REPO / "results/embed_baseline/paired_delta_vs_presence_family_no_bla.csv"
ONLY = REPO / "results/embed_baseline/paired_delta_vs_presence_family_bla_only.csv"
KEY = ["split", "species", "drug", "model"]
WIN_DRUGS = ("piperacillin/tazobactam", "ertapenem", "ampicillin")
DRIFT_GATE = 1e-3


def presence_drift(full: pd.DataFrame, other: pd.DataFrame, key=KEY) -> tuple[float, int]:
    """(max |Δ auroc_presence|, n OK rows) on jointly-OK re-fit rows.

    NaN when no row is comparable on both sides — there is then no evidence
    the presence side re-fit identically.
    """
    mm = full.merge(other, on=list(key), suffixes=("_f", "_o"))
    ok = mm[mm.status_f.eq("OK") & mm.status_o.eq("OK")]
    if ok.empty:
        return math.nan, 0
    drift = float((ok.auroc_presence_f - ok.auroc_presence_o).abs().max())
    return drift, int(len(ok))


def assert_drift_within_gate(drift: float, gate: float = DRIFT_GATE) -> None:
    """Fail-closed ablation QC: non-finite or above-gate drift must abort.

    The presence side is re-fit per ablation arm; if it moved, the ablation
    deltas are not comparable and the matrix must not be produced at all.
    """
    if not math.isfinite(drift):
        raise ValueError(
            f"presence re-fit drift is not finite ({drift}); no comparable OK rows")
    if drift > gate:
        raise ValueError(
            f"presence re-fit drift {drift:.3e} exceeds gate {gate:.3e}")


def main() -> int:
    full = pd.read_csv(FULL)
    no = pd.read_csv(NO)
    only = pd.read_csv(ONLY)
    full = full[full.model.isin(["logreg", "rf"])].copy()

    print("== presence re-fit QC (gate: max|Δ| <= 1e-3, fail-closed) ==")
    failures = []
    for tag, other in (("no_bla", no), ("bla_only", only)):
        drift, n_ok = presence_drift(full, other)
        try:
            assert_drift_within_gate(drift)
            verdict = "PASS"
        except ValueError as exc:
            verdict = "FAIL"
            failures.append(f"{tag}: {exc}")
        print(f"  {tag}: max|Δauroc_presence|={drift:.3e} over {n_ok} OK rows  "
              f"{verdict}")
    if failures:
        # abort non-zero before any judgment-matrix output is produced
        raise SystemExit(
            "ablation presence re-fit drift gate failed: " + "; ".join(failures))

    m = (
        full.merge(no, on=KEY, suffixes=("_full", "_no"))
        .merge(only.rename(columns={c: c + "_only" for c in only.columns if c not in KEY}), on=KEY)
    )
    ec = m[m.species.eq("Escherichia coli")]
    ev = ec[ec.status_full.eq("OK")]
    drugs = sorted(ev.drug.unique())
    print(f"\n== Ec evaluable cells ({len(drugs)}): {drugs} ==")

    cols = [
        "drug", "model", "n_test_full",
        "auroc_presence_full", "auroc_embedding_full", "delta_auroc_full", "delta_ci_lo_full", "delta_ci_hi_full",
        "auroc_embedding_no", "delta_auroc_no", "delta_ci_lo_no", "delta_ci_hi_no",
        "auroc_embedding_only", "delta_auroc_only", "delta_ci_lo_only", "delta_ci_hi_only",
    ]
    pd.set_option("display.width", 320)
    print("\n== full Ec 8-cell table (logreg/rf) ==")
    print(ev[cols].sort_values(["drug", "model"]).to_string(index=False))

    print("\n== win-cell judgment matrix ==")
    header = (
        f"{'drug':28s} {'model':6s} {'Δfull':>8s} {'Δno-bla':>8s} {'Δbla-only':>9s} "
        f"{'retain':>6s} {'exc-full':>8s} {'exc-no':>7s} {'exc-only':>8s} {'verdict':>8s}"
    )
    print(header)
    rows = []
    for drug in WIN_DRUGS:
        for model in ("logreg", "rf"):
            r = ev[(ev.drug == drug) & (ev.model == model)]
            if r.empty:
                continue
            r = r.iloc[0]
            df_, dn, do = r.delta_auroc_full, r.delta_auroc_no, r.delta_auroc_only
            exc_f = r.auroc_embedding_full - 0.5
            exc_n = r.auroc_embedding_no - 0.5
            exc_o = r.auroc_embedding_only - 0.5
            retain = do / df_ if df_ else float("nan")
            ok = (abs(exc_n) <= 0.01) and (abs(do / df_) >= 0.6 if df_ else False)
            verdict = "PASS" if ok else "CHECK"
            print(
                f"{drug:28s} {model:6s} {df_:+8.4f} {dn:+8.4f} {do:+9.4f} "
                f"{retain:6.2f} {exc_f:+8.4f} {exc_n:+7.4f} {exc_o:+8.4f} {verdict:>8s}"
            )
            rows.append(
                {
                    "drug": drug, "model": model,
                    "delta_full": df_, "delta_no_bla": dn, "delta_bla_only": do,
                    "retain_bla_only": retain,
                    "emb_excess_full": exc_f, "emb_excess_no_bla": exc_n, "emb_excess_bla_only": exc_o,
                    "verdict": verdict,
                }
            )
    out_csv = REPO / "results/embed_baseline/family_bla_ablation_matrix.csv"
    pd.DataFrame(rows).to_csv(out_csv, index=False)
    print(f"\nwrote {out_csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
