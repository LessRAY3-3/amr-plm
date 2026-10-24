#!/usr/bin/env python3
"""LOFO family attribution matrix for family-split win cells.

Merges the canonical full-embedding family paired-delta with the LOFO eval
(embed_02_family_lofo_eval) and computes:

  carried(f) = Δ_full − Δ_LOFO(f)     # increment borne by family f
  share(f)   = carried(f) / Δ_full    # fraction of the full increment

QC gates (all must PASS before the md is trusted):
  1. genome count / has_bla identical across full and every LOFO npz
  2. presence side: max|Δauroc_presence| vs canonical family CSV ≤ 1e-3
  3. Δ_full from this driver vs canonical family CSV ≤ 1e-3

Outputs:
  results/embed_baseline/family_lofo_attribution_matrix.csv
  prints Top-2 families per win cell + share table

Usage (repo root): ~/miniforge3/envs/amr/bin/python scripts/embed_02_family_lofo_matrix.py
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
CANONICAL = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
EVAL = REPO / "results/embed_baseline/family_lofo_eval.csv"
FULL_NPZ = REPO / "results/embeddings/genome_features_esmc600m.npz"
EMB_DIR = REPO / "results/embeddings"
OUT_CSV = REPO / "results/embed_baseline/family_lofo_attribution_matrix.csv"

WIN_KEYS = [
    ("piperacillin/tazobactam", "logreg"),
    ("ertapenem", "logreg"),
    ("ceftazidime", "xgb"),
]
GATE_PRESENCE = 1e-3
GATE_DELTA = 1e-3


def _load_npz_qc(path: Path) -> dict:
    with np.load(path, allow_pickle=False) as data:
        return {
            "n_genomes": int(len(data["genome_ids"])),
            "has_bla_sum": int(data["has_bla"].sum()),
            "n_alleles_used_sum": int(data["n_alleles_used"].sum()),
        }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--eval", type=Path, default=EVAL)
    ap.add_argument("--canonical", type=Path, default=CANONICAL)
    ap.add_argument("--out", type=Path, default=OUT_CSV)
    ap.add_argument("--families", default="TEM,SHV,CTX")
    args = ap.parse_args(argv)

    families = [f.strip().upper() for f in args.families.split(",") if f.strip()]
    eval_df = pd.read_csv(args.eval)
    canon = pd.read_csv(args.canonical)

    # ---- QC 1: genome universe + has_bla identical across pools ----
    print("== QC1: pool universe / has_bla (gate: identical) ==")
    base = _load_npz_qc(FULL_NPZ)
    print(f"  full: {base}")
    qc1_ok = True
    for fam in families:
        path = EMB_DIR / f"genome_features_esmc600m_lofo_{fam}.npz"
        qc = _load_npz_qc(path)
        same = qc["n_genomes"] == base["n_genomes"] and qc["has_bla_sum"] == base["has_bla_sum"]
        qc1_ok &= same
        print(f"  lofo_{fam}: {qc}  {'PASS' if same else 'FAIL'}")
    print(f"  QC1 {'PASS' if qc1_ok else 'FAIL'}")

    # ---- long → wide: one row per win cell, columns per variant ----
    full_rows = eval_df[eval_df.variant.eq("full")].copy()

    # QC 2: presence drift vs canonical (same cells)
    print("\n== QC2: presence re-use vs canonical family CSV (gate: ≤1e-3) ==")
    qc2_ok = True
    for drug, model in WIN_KEYS:
        e = full_rows[(full_rows.drug == drug) & (full_rows.model == model)]
        c = canon[(canon.drug == drug) & (canon.model == model) & (canon.species == "Escherichia coli")]
        if e.empty or c.empty:
            print(f"  {drug}×{model}: MISSING row  FAIL")
            qc2_ok = False
            continue
        drift = abs(float(e.iloc[0].auroc_presence) - float(c.iloc[0].auroc_presence))
        ok = drift <= GATE_PRESENCE
        qc2_ok &= ok
        print(f"  {drug}×{model}: |Δpresence|={drift:.3e}  {'PASS' if ok else 'FAIL'}")

    # QC 3: Δ_full from LOFO driver vs canonical
    print("\n== QC3: Δ_full vs canonical family CSV (gate: ≤1e-3) ==")
    qc3_ok = True
    for drug, model in WIN_KEYS:
        e = full_rows[(full_rows.drug == drug) & (full_rows.model == model)]
        c = canon[(canon.drug == drug) & (canon.model == model) & (canon.species == "Escherichia coli")]
        if e.empty or c.empty:
            print(f"  {drug}×{model}: MISSING row  FAIL")
            qc3_ok = False
            continue
        drift = abs(float(e.iloc[0].delta_auroc) - float(c.iloc[0].delta_auroc))
        ok = drift <= GATE_DELTA
        qc3_ok &= ok
        print(f"  {drug}×{model}: Δ_full={float(e.iloc[0].delta_auroc):+.6f} "
              f"canon={float(c.iloc[0].delta_auroc):+.6f} |Δ|={drift:.3e}  "
              f"{'PASS' if ok else 'FAIL'}")

    # ---- attribution ----
    records = []
    for drug, model in WIN_KEYS:
        sub = eval_df[(eval_df.drug == drug) & (eval_df.model == model)]
        full_r = sub[sub.variant.eq("full")]
        if full_r.empty:
            continue
        full_r = full_r.iloc[0]
        d_full = float(full_r.delta_auroc)
        row = {
            "species": full_r.species,
            "drug": drug,
            "model": model,
            "n_test": int(full_r.n_test),
            "delta_full": d_full,
            "auroc_presence": float(full_r.auroc_presence),
            "auroc_embedding_full": float(full_r.auroc_embedding),
        }
        for fam in families:
            lo = sub[sub.variant.eq(f"lofo_{fam}")]
            if lo.empty:
                row[f"delta_lofo_{fam}"] = np.nan
                row[f"carried_{fam}"] = np.nan
                row[f"share_{fam}"] = np.nan
                continue
            d_lo = float(lo.iloc[0].delta_auroc)
            carried = d_full - d_lo
            share = carried / d_full if d_full else np.nan
            row[f"delta_lofo_{fam}"] = d_lo
            row[f"carried_{fam}"] = carried
            row[f"share_{fam}"] = share
            row[f"auroc_embedding_lofo_{fam}"] = float(lo.iloc[0].auroc_embedding)
        records.append(row)

    matrix = pd.DataFrame(records)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    matrix.to_csv(args.out, index=False)

    # ---- print matrix + top-2 ----
    print("\n== attribution matrix (carried = Δ_full − Δ_LOFO; share = carried/Δ_full) ==")
    for _, r in matrix.iterrows():
        print(f"\n{r.drug} × {r.model}  (Δ_full={r.delta_full:+.4f}, n_test={r.n_test})")
        shares = []
        for fam in families:
            c, s = r[f"carried_{fam}"], r[f"share_{fam}"]
            d_lo = r[f"delta_lofo_{fam}"]
            print(f"  {fam:5s}  Δ_LOFO={d_lo:+.4f}  carried={c:+.4f}  share={100*s:+.1f}%")
            shares.append((fam, float(c), float(s) if pd.notna(s) else float("nan")))
        shares.sort(key=lambda t: abs(t[1]), reverse=True)
        top2 = shares[:2]
        print("  Top-2: " + ", ".join(
            f"{f} (carry {c:+.4f}, {100*s:.1f}%)" for f, c, s in top2))

    print(f"\nwrote {args.out}")
    all_pass = qc1_ok and qc2_ok and qc3_ok
    print(f"QC overall: {'PASS' if all_pass else 'FAIL'}")
    return 0 if all_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
