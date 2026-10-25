#!/usr/bin/env python3
"""Zero-shot full-library TOST on assay-level Δ (rho_600m − rho_esm2).

Per-assay deltas in results/zero_shot_full_pgym/summary_full.csv carry no CI,
so equivalence of the library-level central tendency is tested on the
*assay-level delta distribution*: statistic = median Δ, percentile CI from a
nonparametric assay bootstrap (B=10,000, seed 42), then a two one-sided test
(TOST) equivalence check with margin ±0.01 against the classical TOST rule
"CI entirely inside (−margin, +margin)". Both the classical 90% TOST interval
and the repo-convention 95% interval (AGENTS.md statistics contract; same
conservative choice as scripts/28_g4_tost.py) are reported; the headline
verdict uses the classical 90% interval, with the 95% verdict kept alongside.
Scopes: full library (189 assays) plus the enzyme_microbe / human_viral groups.

Usage (repo root):
    .venv/bin/python scripts/29_zs_library_tost.py
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
IN_CSV = REPO / "results" / "zero_shot_full_pgym" / "summary_full.csv"
OUT_CSV = REPO / "results" / "zero_shot_full_pgym" / "library_tie_tost.csv"
DELTA_MARGIN = 0.01
N_BOOT = 10_000
BOOT_SEED = 42
SCOPES = ("all", "enzyme_microbe", "human_viral")


def bootstrap_median_ci(deltas: np.ndarray, pct: tuple[float, float],
                        n_boot: int = N_BOOT, seed: int = BOOT_SEED) -> tuple[float, float]:
    """Percentile CI of the median under assay resampling."""
    rng = np.random.default_rng(seed)
    medians = np.median(rng.choice(deltas, size=(n_boot, len(deltas)), replace=True), axis=1)
    lo, hi = np.percentile(medians, pct)
    return float(lo), float(hi)


def tost_verdict(ci_lo: float, ci_hi: float, margin: float = DELTA_MARGIN) -> str:
    if ci_lo > -margin and ci_hi < margin:
        return "equivalent_to_zero"
    if ci_hi < -margin:
        return "inferior_to_zero"
    if ci_lo > margin:
        return "superior_to_zero"
    return "uncertain"


def main() -> None:
    with IN_CSV.open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    deltas_all = np.array([float(r["delta"]) for r in rows])
    groups_all = np.array([r["group"] for r in rows])
    if len(rows) != 189:
        raise RuntimeError(f"expected 189 assays, got {len(rows)}")

    out_rows = []
    for scope in SCOPES:
        d = deltas_all if scope == "all" else deltas_all[groups_all == scope]
        n = len(d)
        if n == 0:
            raise RuntimeError(f"scope {scope}: no assays")
        if not np.isfinite(d).all():
            raise RuntimeError(f"scope {scope}: non-finite delta values")
        med = float(np.median(d))
        lo90, hi90 = bootstrap_median_ci(d, (5.0, 95.0))
        lo95, hi95 = bootstrap_median_ci(d, (2.5, 97.5))
        verdict90 = tost_verdict(lo90, hi90)
        verdict95 = tost_verdict(lo95, hi95)
        out_rows.append({
            "scope": scope,
            "n_assays": n,
            "median_delta": f"{med:.6f}",
            "mean_delta": f"{float(np.mean(d)):.6f}",
            "ci90_lo": f"{lo90:.6f}",
            "ci90_hi": f"{hi90:.6f}",
            "tost_verdict_90": verdict90,
            "ci95_lo": f"{lo95:.6f}",
            "ci95_hi": f"{hi95:.6f}",
            "tost_verdict_95": verdict95,
            "n_boot": N_BOOT,
            "boot_seed": BOOT_SEED,
            "margin": DELTA_MARGIN,
        })
        sign = "+" if med >= 0 else ""
        print(f"[{scope}] n={n} median Δ={sign}{med:.3f} "
              f"90% CI [{lo90:.4f}, {hi90:.4f}] → {verdict90}; "
              f"95% CI [{lo95:.4f}, {hi95:.4f}] → {verdict95}")

    with OUT_CSV.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out_rows[0]))
        writer.writeheader()
        writer.writerows(out_rows)
    print(f"wrote {OUT_CSV} ({len(out_rows)} scopes)")

    for r in out_rows:
        med = float(r["median_delta"])
        sign = "+" if med >= 0 else ""
        v90, v95 = r["tost_verdict_90"], r["tost_verdict_95"]
        if v90 == "equivalent_to_zero" and v95 == "equivalent_to_zero":
            tag = "与零差异等价"
            detail = (f"90% CI [{float(r['ci90_lo']):.3f}, {float(r['ci90_hi']):.3f}] 与 "
                      f"95% CI [{float(r['ci95_lo']):.3f}, {float(r['ci95_hi']):.3f}] "
                      f"均全含于 ±0.01")
        elif v90 == "equivalent_to_zero":
            tag = "与零差异等价（仅经典 90% TOST 区间口径；95% 仓库口径不判等价）"
            detail = (f"90% CI [{float(r['ci90_lo']):.3f}, {float(r['ci90_hi']):.3f}] "
                      f"含于 ±0.01，95% CI "
                      f"[{float(r['ci95_lo']):.3f}, {float(r['ci95_hi']):.3f}] 触边")
        else:
            tag = "与零差异不等价（未建立等价）"
            detail = (f"90% CI [{float(r['ci90_lo']):.3f}, {float(r['ci90_hi']):.3f}]、"
                      f"95% CI [{float(r['ci95_lo']):.3f}, {float(r['ci95_hi']):.3f}] "
                      f"均越过 ±0.01 等价界（{v90}/{v95}）")
        print(f"结论[{r['scope']}]：{r['n_assays']} assay 中位 Δ={sign}{med:.3f}，TOST 判定{tag}——{detail}")


if __name__ == "__main__":
    main()
