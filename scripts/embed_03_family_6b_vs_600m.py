#!/usr/bin/env python3
"""Family-fold comparison: ESMC-6B vs ESMC-600M embedding-vs-presence deltas.

Joins results/embed_baseline/paired_delta_vs_presence_family.csv (600M) with
paired_delta_vs_presence_family_6b.csv on (species, drug, model) and reports:
  - per-cell presence AUROC re-run consistency (6B run must match 600M run
    within PRESENCE_TOL; presence is refit in-run by 21_g2_paired_delta),
  - per-cell delta_600m vs delta_6b side by side with sign-flip flags,
  - flip counts and median delta per model over both-OK cells,
  - the Escherichia coli evaluable subset (8 cells x 3 models).

Pure pandas; no torch. Output: paired_delta_vs_presence_family_6b_vs_600m.csv
(+ .json summary with the flip/median headline numbers).

Usage (repo root): .venv/bin/python scripts/embed_03_family_6b_vs_600m.py
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
DEFAULT_600M = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
DEFAULT_6B = REPO / "results/embed_baseline/paired_delta_vs_presence_family_6b.csv"
DEFAULT_OUT = REPO / "results/embed_baseline/paired_delta_vs_presence_family_6b_vs_600m.csv"
KEYS = ["split", "species", "drug", "model"]
PRESENCE_TOL = 0.001


def sign_flip(d600: float, d6b: float) -> bool:
    return bool(d600 * d6b < 0.0)


def compare(f600: pd.DataFrame, f6b: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    left = f600.copy()
    right = f6b.copy()
    # presence values must be blank-safe for non-OK rows
    left["presence"] = pd.to_numeric(left["auroc_presence"], errors="coerce")
    right["presence"] = pd.to_numeric(right["auroc_presence"], errors="coerce")
    left["delta"] = pd.to_numeric(left["delta_auroc"], errors="coerce")
    right["delta"] = pd.to_numeric(right["delta_auroc"], errors="coerce")

    merged = left[KEYS + ["n_train", "n_test", "n_test_R", "n_test_S",
                          "status", "presence", "delta",
                          "delta_ci_lo", "delta_ci_hi"]].merge(
        right[KEYS + ["status", "presence", "delta", "delta_ci_lo", "delta_ci_hi",
                      "n_missing_embedding"]],
        on=KEYS, suffixes=("_600m", "_6b"), validate="one_to_one",
    )
    merged["presence_diff"] = merged["presence_6b"] - merged["presence_600m"]
    merged["delta_diff"] = merged["delta_6b"] - merged["delta_600m"]
    ok = merged["status_600m"].eq("OK") & merged["status_6b"].eq("OK")
    merged["both_ok"] = ok
    merged["sign_flip"] = [
        sign_flip(a, b) if flag else False
        for a, b, flag in zip(merged["delta_600m"], merged["delta_6b"], ok, strict=True)
    ]

    diff = merged.loc[merged["both_ok"], "presence_diff"].abs()
    max_presence_diff = float(diff.max()) if len(diff) else float("nan")
    summary = {
        "n_cells_total": int(len(merged)),
        "n_cells_both_ok": int(ok.sum()),
        "presence_max_abs_diff": max_presence_diff,
        "presence_consistent": bool(max_presence_diff <= PRESENCE_TOL),
        "n_sign_flips": int(merged["sign_flip"].sum()),
        "n_flips_600m_pos_6b_nonpos": int((
            ok & (merged["delta_600m"] > 0) & (merged["delta_6b"] <= 0)).sum()),
        "n_flips_600m_nonpos_6b_pos": int((
            ok & (merged["delta_600m"] <= 0) & (merged["delta_6b"] > 0)).sum()),
        "by_model": {},
    }
    for model in sorted(merged["model"].unique()):
        sub = merged[ok & merged["model"].eq(model)]
        summary["by_model"][model] = {
            "n_both_ok": int(len(sub)),
            "n_sign_flips": int(sub["sign_flip"].sum()),
            "median_delta_600m": float(sub["delta_600m"].median()) if len(sub) else None,
            "median_delta_6b": float(sub["delta_6b"].median()) if len(sub) else None,
            "mean_delta_600m": float(sub["delta_600m"].mean()) if len(sub) else None,
            "mean_delta_6b": float(sub["delta_6b"].mean()) if len(sub) else None,
        }
    all_ok = merged[ok]
    summary["median_delta_600m_all_models"] = (
        float(all_ok["delta_600m"].median()) if len(all_ok) else None)
    summary["median_delta_6b_all_models"] = (
        float(all_ok["delta_6b"].median()) if len(all_ok) else None)
    ec = all_ok[all_ok["species"].eq("Escherichia coli")]
    summary["ec"] = {
        "n_both_ok_cells_all_models": int(len(ec)),
        "n_sign_flips": int(ec["sign_flip"].sum()),
        "median_delta_600m": float(ec["delta_600m"].median()) if len(ec) else None,
        "median_delta_6b": float(ec["delta_6b"].median()) if len(ec) else None,
        "cells": sorted(ec["drug"].unique().tolist()),
    }
    return merged, summary


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--family-600m", type=Path, default=DEFAULT_600M)
    ap.add_argument("--family-6b", type=Path, default=DEFAULT_6B)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args(argv)
    for path in (args.family_600m, args.family_6b):
        if not path.is_file():
            raise SystemExit(f"input not found: {path}")

    f600 = pd.read_csv(args.family_600m, dtype={"species": str, "drug": str, "model": str})
    f6b = pd.read_csv(args.family_6b, dtype={"species": str, "drug": str, "model": str})
    merged, summary = compare(f600, f6b)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    merged.to_csv(args.out, index=False)
    args.out.with_suffix(".json").write_text(json.dumps(summary, indent=2) + "\n")

    print(f"[compare_6b] both-ok cells: {summary['n_cells_both_ok']}/{summary['n_cells_total']}")
    print(f"[compare_6b] presence max |diff| = {summary['presence_max_abs_diff']:.6f} "
          f"(tol {PRESENCE_TOL}) -> {'PASS' if summary['presence_consistent'] else 'FAIL'}")
    print(f"[compare_6b] sign flips: {summary['n_sign_flips']} "
          f"(600M+ -> 6B<=0: {summary['n_flips_600m_pos_6b_nonpos']}, "
          f"600M<=0 -> 6B+: {summary['n_flips_600m_nonpos_6b_pos']})")
    for model, row in summary["by_model"].items():
        print(f"[compare_6b] {model}: n={row['n_both_ok']} flips={row['n_sign_flips']} "
              f"median d600M={row['median_delta_600m']:.4f} median d6B={row['median_delta_6b']:.4f}")
    ec = summary["ec"]
    print(f"[compare_6b] Ec: cells(all-model)={ec['n_both_ok_cells_all_models']} "
          f"flips={ec['n_sign_flips']} median d600M={ec['median_delta_600m']:.4f} "
          f"median d6B={ec['median_delta_6b']:.4f} drugs={ec['cells']}")
    print(f"[compare_6b] wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
