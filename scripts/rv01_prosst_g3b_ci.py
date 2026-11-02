#!/usr/bin/env python
"""Review-hardening P2: ProSST G3b AUROC + bootstrap CI (B=10000, unified口径).

Joins prosst-2048 full-scan dllr with the esmc-6b eval-detail labels by mutant
(label column is the shared beneficial-vs-rest gold from zs_02_g3_stats), then
recomputes AUROC with the exact zs_02_g3_stats.g3b_auroc bootstrap口径:
full-index resampling (rng.integers(0, n, n)), single-class resamples skipped as
NaN, 95% CI = nanpercentile(boots, [2.5, 97.5]), seed=20261015.
"""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

REPO = Path(__file__).resolve().parents[1]
G3B_DIR = REPO / "results" / "g3b_kpc2"
PROSST_SCAN = G3B_DIR / "prosst-2048__kpc2_full_scan.csv"
ESMC6B_DETAIL = G3B_DIR / "esmc-6b__kpc2_eval_detail.csv"
OUT_CSV = G3B_DIR / "prosst_g3b_ci_B10000.csv"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def bootstrap_auroc(y: np.ndarray, s: np.ndarray, n_boot: int, seed: int) -> tuple[float, float, float]:
    rng = np.random.default_rng(seed)
    n = len(y)
    boots = np.empty(n_boot)
    for i in range(n_boot):
        idx = rng.integers(0, n, n)
        if y[idx].sum() == 0 or y[idx].sum() == len(idx):
            boots[i] = np.nan
            continue
        boots[i] = roc_auc_score(y[idx], s[idx])
    lo, hi = np.nanpercentile(boots, [2.5, 97.5])
    return float(roc_auc_score(y, s)), float(lo), float(hi)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--n-boot", type=int, default=10_000)
    p.add_argument("--seed", type=int, default=20_261_015)
    # Erratum 2026-11-02: the same口径 must be reusable on a recomputed scan
    # (tied LM head) without touching the pre-fix artifacts, so the three paths
    # that used to be constants are now optional arguments with the old defaults.
    p.add_argument("--scan", type=Path, default=PROSST_SCAN,
                   help="prosst-2048 KPC-2 full-scan csv (mutant,dllr,...)")
    p.add_argument("--detail", type=Path, default=ESMC6B_DETAIL,
                   help="eval-detail csv carrying the shared gold label column")
    p.add_argument("--out", type=Path, default=OUT_CSV,
                   help="output csv (a .sha256 sidecar is written next to it)")
    p.add_argument("--allow-overwrite", action="store_true",
                   help="replace an existing --out (prefer a new file name)")
    args = p.parse_args()

    out_path = Path(args.out)
    if out_path.exists() and not args.allow_overwrite:
        raise SystemExit(
            f"refusing to overwrite existing {out_path} — choose a new --out name "
            "or pass --allow-overwrite"
        )

    scan = pd.read_csv(args.scan)
    detail = pd.read_csv(args.detail)
    if scan["mutant"].duplicated().any() or detail["mutant"].duplicated().any():
        raise SystemExit("duplicate mutants in scan/detail; join would not be 1:1")
    merged = scan[["mutant", "dllr"]].merge(
        detail[["mutant", "label"]], on="mutant", how="inner", validate="one_to_one"
    )
    n_union = len(set(scan["mutant"]) | set(detail["mutant"]))
    if len(merged) != len(scan) or len(merged) != len(detail) or len(merged) != n_union:
        raise SystemExit(
            f"join incomplete: scan={len(scan)} detail={len(detail)} joined={len(merged)}"
        )

    y = merged["label"].to_numpy(dtype=int)
    s = merged["dllr"].to_numpy(dtype=float)
    auc, lo, hi = bootstrap_auroc(y, s, args.n_boot, args.seed)

    out = pd.DataFrame([{"auroc": auc, "ci_lo": lo, "ci_hi": hi}])
    out.to_csv(out_path, index=False)
    digest = sha256_file(out_path)
    (out_path.parent / f"{out_path.stem}.sha256").write_text(
        f"{digest}  {out_path.name}\n")
    print(f"n_joined={len(merged)} n_beneficial={int(y.sum())}")
    print(f"auroc={auc:.6f} ci_lo={lo:.6f} ci_hi={hi:.6f}")
    print(f"wrote {out_path} (+ .sha256)")


if __name__ == "__main__":
    main()
