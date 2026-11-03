#!/usr/bin/env python
"""G3b follow-up: validate the tied-scorer fusion with site-grouped OOF + CI.

The erratum rerun (``results/g3b_kpc2/scorer_fusion_tied.csv``) reports
z-mean 0.7458 / rank-mean 0.7461 / logreg-LOO 0.7575 / greedy(6B+ProSST)
0.7628 against the esmc-6b single 0.7578 — but every normalization, weight
and greedy selection there saw ALL 5567 mutants, so the fusion numbers are
in-sample. This script re-runs the same fusion family honestly:

  * outer split = ``sklearn.model_selection.GroupKFold(k=10)`` over
    ``sequential_pos`` (293 site groups, deterministic, no shuffle);
  * every trainable ingredient — z-score params, rank ECDFs, logistic
    stacking coefficients, greedy forward-selection (inner GroupKFold on
    train sites only) — is fit on the train sites of each outer fold and
    applied only to held-out sites;
  * pooled OOF predictions give one AUROC per method on the full
    5567-mutant / 37-beneficial set;
  * uncertainty = paired site-grouped bootstrap (draw whole sites,
    B=10,000, seed 20261015 — same convention as zs_02/zs_02b/rv01),
    Δ = AUROC(method) − AUROC(esmc-6b single) per draw.

The esmc-6b single needs no training, so its full-data score IS its OOF
score; it is the comparison anchor. WT-LR (wt_lr_family_homology,
as-executed unconfirmed definition) enters as the published point estimate
from ``g3b_wtlr_delta_ci_B10000_tied.csv``; per-mutant WT-LR scores are not
re-derived here, so fusion-vs-WT-LR gets a point Δ only (the existing 6B
vs WT-LR paired ΔCI stays the citable inferential statement).

Outputs (refuses to overwrite; results/scorer_fusion_validated/):
  fusion_validated_oof.csv      headline table (OOF AUROC + Δ + site CI)
  oof_predictions.csv           per-mutant pooled OOF scores + fold map
  greedy_selections.csv         per-fold selected scorer sets (procedure)
  fusion_validated_provenance.json (+ .sha256 sidecars for all of the above)
  scorer_fusion_validated.md    report

Usage (m4 repo root, either venv layer is enough — numpy/pandas/scipy/sklearn):
  .venv-ci/bin/python scripts/rv12_scorer_fusion_validated.py
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold

REPO = Path(__file__).resolve().parents[1]
G3 = REPO / "results" / "g3b_kpc2"
SCANNERS = ["esmc-6b", "esmc-600m", "esm2-650m", "prosst-2048"]
SCAN_FILES = {
    "esmc-6b": G3 / "esmc-6b__kpc2_full_scan.csv",
    "esmc-600m": G3 / "esmc-600m__kpc2_full_scan.csv",
    "esm2-650m": G3 / "esm2-650m__kpc2_full_scan.csv",
    "prosst-2048": G3 / "prosst-2048__kpc2_full_scan_tied.csv",
}
LABEL_FILE = G3 / "esmc-6b__kpc2_eval_detail.csv"
WTLR_FILE = G3 / "g3b_wtlr_delta_ci_B10000_tied.csv"
FUSION_INSAMPLE_FILE = G3 / "scorer_fusion_tied.csv"
BASELINE_6B = 0.7577611064952837  # g3b_auroc_summary_v2, esmc-6b masked_marginal_dllr
PROSST_TIED = 0.7094032549728753  # prosst_g3b_ci_B10000_tied
SEED = 20261015
N_BOOT = 10_000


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


def check_sidecar(path: Path) -> None:
    # accept both repo conventions: "name.csv.sha256" and "name.sha256"
    # (same rule as zs_12.check_sidecar); the hash always gates
    candidates = [
        path.with_suffix(path.suffix + ".sha256"),
        path.with_suffix(".sha256"),
    ]
    side = next((c for c in candidates if c.is_file()), None)
    if side is None:
        raise SystemExit(f"missing sha256 sidecar for {path}")
    want = side.read_text().split()[0]
    got = sha256_file(path)
    if want != got:
        raise SystemExit(f"{path}: sha256 sidecar mismatch ({got[:12]} != {want[:12]})")


# ---------------------------------------------------------------------------
# fusion primitives — every one fit on train rows only
# ---------------------------------------------------------------------------


def fit_z(Xtr: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    mu = Xtr.mean(axis=0)
    sd = Xtr.std(axis=0)
    sd = np.where(sd <= 0, 1.0, sd)
    return mu, sd


def apply_z(X: np.ndarray, mu: np.ndarray, sd: np.ndarray) -> np.ndarray:
    return (X - mu) / sd


def fit_ecdf(Xtr: np.ndarray) -> list[np.ndarray]:
    return [np.sort(Xtr[:, j]) for j in range(Xtr.shape[1])]


def apply_ecdf(X: np.ndarray, sorted_tr: list[np.ndarray]) -> np.ndarray:
    """Percentile rank of each value inside the TRAIN ECDF (0.5 at ties)."""
    out = np.empty_like(X, dtype=np.float64)
    for j, arr in enumerate(sorted_tr):
        n = len(arr)
        lo = np.searchsorted(arr, X[:, j], side="left")
        hi = np.searchsorted(arr, X[:, j], side="right")
        out[:, j] = ((lo + hi) / 2.0) / n
    return out


def greedy_forward(
    Xtr: np.ndarray, ytr: np.ndarray, sites_tr: np.ndarray, candidates: list[int],
    inner_folds: int,
) -> tuple[list[int], float]:
    """Forward selection scored by INNER site-grouped OOF AUROC of the z-mean.

    Returns (selected column indices, inner OOF criterion of the final set).
    """
    inner_splits = min(inner_folds, len(np.unique(sites_tr)))
    if inner_splits < 2:
        raise SystemExit("greedy needs >=2 distinct train sites")
    selected: list[int] = []
    best_crit = -np.inf
    pool = list(candidates)
    gkf = GroupKFold(n_splits=inner_splits)
    while pool:
        scores = []
        for cand in pool:
            cols = selected + [cand]
            oof = np.full(len(ytr), np.nan)
            ok = True
            for itr, iva in gkf.split(Xtr[:, cols], ytr, groups=sites_tr):
                mu, sd = fit_z(Xtr[np.ix_(itr, cols)])
                z = apply_z(Xtr[np.ix_(iva, cols)], mu, sd)
                oof[iva] = z.mean(axis=1)
            if not (np.isfinite(oof).all() and 0 < ytr.sum() < len(ytr)):
                ok = False
            crit = roc_auc_score(ytr, oof) if ok else -np.inf
            scores.append((crit, cand))
        scores.sort(reverse=True)
        crit, pick = scores[0]
        if crit <= best_crit:
            break
        best_crit = crit
        selected.append(pick)
        pool.remove(pick)
    return selected, float(best_crit)


# ---------------------------------------------------------------------------
# data
# ---------------------------------------------------------------------------


def load_matrix() -> tuple[pd.DataFrame, np.ndarray, np.ndarray, np.ndarray]:
    frames = []
    for m in SCANNERS:
        path = SCAN_FILES[m]
        if not path.is_file():
            raise SystemExit(f"input missing: {path}")
        check_sidecar(path)
        df = pd.read_csv(path)[["mutant", "dllr"]].rename(columns={"dllr": m})
        if df["mutant"].duplicated().any() or df[m].isna().any():
            raise SystemExit(f"{path}: duplicate mutants or NaN dllr")
        frames.append(df)
    merged = frames[0]
    for df in frames[1:]:
        merged = merged.merge(df, on="mutant", how="inner", validate="one_to_one")
    if len(merged) != 5567:
        raise SystemExit(f"expected 5567 joined mutants, got {len(merged)}")
    pos = pd.read_csv(LABEL_FILE)[["mutant", "sequential_pos", "label"]]
    merged = merged.merge(pos, on="mutant", how="inner", validate="one_to_one")
    if len(merged) != 5567 or int(merged["label"].sum()) != 37:
        raise SystemExit("label join broke: 5567/37 invariant failed")
    # deterministic audit order: site then mutant (GroupKFold order-sensitive)
    merged = merged.sort_values(["sequential_pos", "mutant"], kind="mergesort").reset_index(
        drop=True
    )
    X = merged[SCANNERS].to_numpy(dtype=np.float64)
    y = merged["label"].to_numpy(dtype=int)
    sites = merged["sequential_pos"].to_numpy(dtype=int)
    # aperture self-check: recomputed singles must match the pinned G3b numbers
    a6 = roc_auc_score(y, X[:, SCANNERS.index("esmc-6b")])
    ap = roc_auc_score(y, X[:, SCANNERS.index("prosst-2048")])
    if abs(a6 - BASELINE_6B) > 1e-12 or abs(ap - PROSST_TIED) > 1e-9:
        raise SystemExit(
            f"single-scorer self-check failed: 6B {a6!r} vs {BASELINE_6B!r}, "
            f"prosst {ap!r} vs {PROSST_TIED!r} — inputs or join drifted")
    return merged, X, y, sites


# ---------------------------------------------------------------------------
# bootstrap
# ---------------------------------------------------------------------------


def site_grouped_paired_bootstrap(
    y: np.ndarray, s_base: np.ndarray, scores: dict[str, np.ndarray],
    sites: np.ndarray, n_boot: int, seed: int,
) -> dict[str, dict]:
    """One shared resample stream; per-method paired Δ + own CIs.

    Draws resample whole ``sequential_pos`` groups (293 draws from 293 with
    replacement); every method's Δ is paired against the same draw, and the
    base (esmc-6b single) AUROC is computed once per draw. Single-class
    draws are skipped (degenerate), mirroring zs_02/rv01.
    """
    rng = np.random.default_rng(seed)
    uniq = np.unique(sites)
    rows_by_site = {int(p): np.where(sites == p)[0] for p in uniq}
    n_u = len(uniq)
    names = list(scores)
    deltas = {m: np.full(n_boot, np.nan) for m in names}
    alt_bs = {m: np.full(n_boot, np.nan) for m in names}
    base_bs = np.full(n_boot, np.nan)
    n_degen = 0
    for b in range(n_boot):
        draw = rng.integers(0, n_u, n_u)
        idx = np.concatenate([rows_by_site[int(uniq[k])] for k in draw])
        yb = y[idx]
        npos = yb.sum()
        if npos == 0 or npos == len(yb):
            n_degen += 1
            continue
        ab = roc_auc_score(yb, s_base[idx])
        base_bs[b] = ab
        for m in names:
            aa = roc_auc_score(yb, scores[m][idx])
            alt_bs[m][b] = aa
            deltas[m][b] = aa - ab
    out: dict[str, dict] = {}
    for m in names:
        lo, hi = np.nanpercentile(deltas[m], [2.5, 97.5])
        alo, ahi = np.nanpercentile(alt_bs[m], [2.5, 97.5])
        out[m] = {
            "delta_ci_lo": float(lo), "delta_ci_hi": float(hi),
            "alt_ci_lo": float(alo), "alt_ci_hi": float(ahi),
            "n_boot_valid": int(np.isfinite(deltas[m]).sum()),
            "n_boot_degenerate": int(np.isnan(deltas[m]).sum()),
        }
    blo, bhi = np.nanpercentile(base_bs, [2.5, 97.5])
    out["__base__"] = {"base_ci_lo": float(blo), "base_ci_hi": float(bhi),
                       "n_sites": int(n_u), "n_degenerate": int(n_degen)}
    return out


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    ap.add_argument("--out-dir", type=Path, default=REPO / "results" / "scorer_fusion_validated")
    ap.add_argument("--folds", type=int, default=10)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--allow-overwrite", action="store_true")
    args = ap.parse_args(argv)

    out = args.out_dir
    headline = out / "fusion_validated_oof.csv"
    if headline.exists() and not args.allow_overwrite:
        raise SystemExit(f"{headline} exists — refusing to overwrite (use --allow-overwrite)")
    out.mkdir(parents=True, exist_ok=True)

    merged, X, y, sites = load_matrix()
    n = len(merged)
    idx6 = SCANNERS.index("esmc-6b")
    pro = SCANNERS.index("prosst-2048")

    gkf = GroupKFold(n_splits=args.folds)
    folds = list(gkf.split(X, y, groups=sites))
    fold_of = np.full(n, -1, dtype=int)
    for k, (_, va) in enumerate(folds):
        fold_of[va] = k
    if (fold_of < 0).any():
        raise SystemExit("outer split left rows unassigned")

    pred = {c: np.full(n, np.nan) for c in [
        "zmean4", "rankmean4", "lrstack4", "greedy_oof", "fixed_6b_prosst_zmean"]}
    greedy_log = []
    for k, (tr, va) in enumerate(folds):
        mu, sd = fit_z(X[tr])
        ztr, zva = apply_z(X[tr], mu, sd), apply_z(X[va], mu, sd)
        pred["zmean4"][va] = zva.mean(axis=1)
        ecdf = fit_ecdf(X[tr])
        pred["rankmean4"][va] = apply_ecdf(X[va], ecdf).mean(axis=1)
        clf = LogisticRegression(C=1.0, max_iter=2000, class_weight="balanced")
        clf.fit(ztr, y[tr])
        pred["lrstack4"][va] = clf.predict_proba(zva)[:, 1]
        sel, crit = greedy_forward(X[tr], y[tr], sites[tr], list(range(len(SCANNERS))),
                                   inner_folds=5)
        pred["greedy_oof"][va] = zva[:, sel].mean(axis=1)
        greedy_log.append({
            "outer_fold": k, "n_train_sites": int(len(np.unique(sites[tr]))),
            "selected": "+".join(SCANNERS[c] for c in sel),
            "selected_cols": json.dumps([SCANNERS[c] for c in sel]),
            "inner_oof_criterion": round(crit, 6),
        })
        pred["fixed_6b_prosst_zmean"][va] = zva[:, [idx6, pro]].mean(axis=1)

    for c, v in pred.items():
        if not np.isfinite(v).all():
            raise SystemExit(f"{c}: NaN in pooled OOF predictions")

    s6 = X[:, idx6]  # single needs no training -> full-data score is OOF score
    a6 = roc_auc_score(y, s6)
    methods = [
        ("single__esmc-6b", s6, "anchor (no training)"),
        ("single__esmc-600m", X[:, SCANNERS.index("esmc-600m")], "single (no training)"),
        ("single__esm2-650m", X[:, SCANNERS.index("esm2-650m")], "single (no training)"),
        ("single__prosst-2048_tied", X[:, pro], "single (no training, tied scan)"),
        ("fusion__zscore_mean_4_oof", pred["zmean4"], "z params fit per outer fold on train sites"),
        ("fusion__rank_mean_4_oof", pred["rankmean4"], "train ECDFs per outer fold"),
        ("fusion__logreg_stack4_oof", pred["lrstack4"], "L2 logit(C=1,balanced) on z feats per fold"),
        ("fusion__greedy_fwd_oof", pred["greedy_oof"], "greedy fit per fold, inner site-grouped CV"),
        ("fusion__fixed_6b+prosst_zmean_oof", pred["fixed_6b_prosst_zmean"],
         "z params OOF but SET chosen in-sample (reference row)"),
    ]
    boots = site_grouped_paired_bootstrap(
        y, s6, {name: score for name, score, _ in methods}, sites, args.n_boot, args.seed)
    n_sites_used = boots["__base__"]["n_sites"]
    rows = []
    for name, score, note in methods:
        a = roc_auc_score(y, score)
        boot = boots[name]
        delta = a - a6
        rows.append({
            "method": name, "oof_auroc": round(a, 6),
            "auroc_ci_lo": round(boot["alt_ci_lo"], 6),
            "auroc_ci_hi": round(boot["alt_ci_hi"], 6),
            "delta_vs_6b": round(delta, 6),
            "delta_ci_lo": round(boot["delta_ci_lo"], 6),
            "delta_ci_hi": round(boot["delta_ci_hi"], 6),
            "delta_ci_lo_gt_0": bool(boot["delta_ci_lo"] > 0),
            "n": n, "n_beneficial": int(y.sum()), "n_sites": n_sites_used,
            "n_boot": args.n_boot, "n_boot_valid": boot["n_boot_valid"],
            "n_boot_degenerate": boot["n_boot_degenerate"],
            "bootstrap_unit": "sequential_pos_grouped", "bootstrap_seed": args.seed,
            "training_note": note,
        })
    table = pd.DataFrame(rows)

    wt_df = pd.read_csv(WTLR_FILE)
    wt_row = wt_df[wt_df.model == "esmc-6b"]
    wt6 = wt_row[wt_row.baseline == "wt_lr_family_homology"]
    if len(wt6) != 1:
        raise SystemExit("expected exactly one esmc-6b vs wt_lr row in the tied CI table")
    wt_auroc = float(wt6.iloc[0]["auroc_baseline"])
    d_fusion_wt = float(table.loc[table.method == "fusion__greedy_fwd_oof", "oof_auroc"].iloc[0]) - wt_auroc
    d_6b_wt = a6 - wt_auroc

    ins = pd.read_csv(FUSION_INSAMPLE_FILE)
    ins_map = dict(zip(ins.method, ins.auroc))

    # outputs
    table_path = out / "fusion_validated_oof.csv"
    table.to_csv(table_path, index=False)
    preds = merged[["mutant", "sequential_pos", "label"]].copy()
    preds["outer_fold"] = fold_of
    preds["esmc-6b_single"] = s6
    for c in pred:
        preds[f"oof__{c}"] = np.round(pred[c], 6)
    preds_path = out / "oof_predictions.csv"
    preds.to_csv(preds_path, index=False)
    gsel_path = out / "greedy_selections.csv"
    pd.DataFrame(greedy_log).to_csv(gsel_path, index=False)

    prov = {
        "task": "G3b multi-scorer fusion, site-grouped OOF validation",
        "produced_utc": datetime.now(timezone.utc).isoformat(),
        "machine": {"host": platform.node(), "machine": platform.machine(),
                    "python": platform.python_version(),
                    "numpy": np.__version__, "pandas": pd.__version__,
                    "sklearn": sys.modules["sklearn"].__version__},
        "script": {"path": str(Path(__file__).resolve()),
                   "sha256": sha256_file(Path(__file__).resolve())},
        "inputs": {m: {"path": str(p), "sha256": sha256_file(p)}
                   for m, p in SCAN_FILES.items()},
        "label_file": {"path": str(LABEL_FILE), "sha256": sha256_file(LABEL_FILE)},
        "reference_files": {
            "wtlr_tied": {"path": str(WTLR_FILE), "sha256": sha256_file(WTLR_FILE)},
            "fusion_insample_tied": {"path": str(FUSION_INSAMPLE_FILE),
                                     "sha256": sha256_file(FUSION_INSAMPLE_FILE)},
        },
        "protocol": {
            "n": int(n), "n_beneficial": int(y.sum()), "n_sites": int(len(np.unique(sites))),
            "outer_split": f"GroupKFold(n_splits={args.folds}) on sequential_pos, "
                           "rows sorted by (sequential_pos, mutant), no shuffle",
            "trainable_ingredients": ["z params", "rank ECDF", "logit stack",
                                      "greedy forward selection (inner GroupKFold(5) on train sites)"],
            "bootstrap": f"paired site-grouped resample, B={args.n_boot}, seed={args.seed}, "
                         "degenerate (single-class) draws skipped",
            "aperture_self_check": {"recomputed_esmc6b": a6, "pinned_esmc6b": BASELINE_6B,
                                    "recomputed_prosst_tied": float(
                                        roc_auc_score(y, X[:, pro])),
                                    "pinned_prosst_tied": PROSST_TIED},
            "in_sample_reference_aurocs": {k: float(v) for k, v in ins_map.items()},
            "wt_lr": {"auroc": wt_auroc,
                      "delta_6b_minus_wtlr": d_6b_wt,
                      "delta_greedyOOF_minus_wtlr": d_fusion_wt,
                      "note": "WT-LR enters as published point estimate "
                              "(wt_lr_family_homology@rerun_plan_2026-10-26.md#4, "
                              "as-executed, unconfirmed); per-mutant WT-LR scores are "
                              "not re-derived, so fusion-vs-WT-LR Δ carries no CI here. "
                              "The citable paired CI comparison against WT-LR remains "
                              "6B vs WT-LR in g3b_wtlr_delta_ci_B10000_tied.csv."},
        },
        "hashes": {},
    }
    for p in (table_path, preds_path, gsel_path):
        prov["hashes"][p.name] = write_sidecar(p)

    prov_path = out / "fusion_validated_provenance.json"
    tmp = prov_path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(prov, indent=2, default=str) + "\n")
    os.replace(tmp, prov_path)
    prov["hashes"][prov_path.name] = write_sidecar(prov_path)

    print(f"[rv12] wrote {table_path} ({len(table)} rows)", flush=True)
    print(table[["method", "oof_auroc", "delta_vs_6b", "delta_ci_lo", "delta_ci_hi",
                 "delta_ci_lo_gt_0"]].to_string(index=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
