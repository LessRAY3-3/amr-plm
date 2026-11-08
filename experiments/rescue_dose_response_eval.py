#!/usr/bin/env python3
"""B4b: per-genome dose-response of rescue vs novelty + blind prereg confirmation.

Two parts, one script (fail-closed throughout):

A. B4-1 dose-response (exploratory): on the CTX-M/SHV/TEM era-matched holdout
   arms plus the era-unmatched family fold, compute per-genome novelty axes
   (mean_n_mut / mean_seqdist vs family WT; mean_oov_frac vs cell train vocab)
   and per-genome rescue contribution (pairwise AUROC flip score whose mean
   equals the cell delta_auroc). Regress / stratify rescue on novelty; report
   binned dose-response tables with bootstrap CI and linear fit summaries.

B. B4-2 blind prereg confirmation: a frozen plan
   (results/prereg_confirm/prereg_rescue_confirm.md) must exist and embed this
   script's sha256 before --mode confirm runs. The confirmation surface is the
   genome-level half-split (sha256(genome_id) % 2 == 1) of the same cells --
   a resample confirmation set never analyzed at genome level in B/B2/B3.
   Cell-level non-independence with those experiments is labeled honestly.

Protocol mirrors 21_g2_paired_delta cell_rows (seeds 42/43/44, per-cell
presence DictVectorizer, frozen ESMC-600M genome embeddings, logreg primary).
rf/xgb are computed locally but stamped canonical_status=pending_canonical_
win4070 (win4070 unreachable at run time). Existing numbers are never
overwritten: all outputs land in results/rescue_dose_response/ and
results/prereg_confirm/ as new files with sha256 sidecars.

Pure-logic helpers are exercised by tests/test_rescue_dose_response.py via
``--self-check`` (subprocess; test_ci_hygiene whitelist untouched).

Usage (repo root):
  .venv/bin/python experiments/rescue_dose_response_eval.py --mode dose
  .venv/bin/python experiments/rescue_dose_response_eval.py --mode confirm
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import sha256_file  # noqa: E402

DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_ALLELE_LABELS = REPO / "data/processed/bla_variant_labels.csv"
DEFAULT_FASTA = REPO / "data/processed/allele_seqs.fa"
OUT_DOSE_DIR = REPO / "results/rescue_dose_response"
OUT_CONFIRM_DIR = REPO / "results/prereg_confirm"
PREREG_PLAN = OUT_CONFIRM_DIR / "prereg_rescue_confirm.md"

SEEDS = (42, 43, 44)
N_BOOT = 10_000
SLOPE_BOOT = 10_000
PRIMARY_MODEL = "logreg"
MODELS = ("logreg", "rf", "xgb")
REPRO_TOL = 1e-6
AUROC_TOL = 1e-9

# arm -> (split npz, stored delta csv, arm label)
ARMS: dict[str, tuple[Path, Path, str]] = {
    "family": (
        REPO / "data/processed/splits/family.npz",
        REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv",
        "family (era-unmatched)",
    ),
    "family_era_matched": (
        REPO / "data/processed/splits_era_matched/family_era_matched.npz",
        REPO / "results/era_matched/paired_delta_era_matched.csv",
        "CTX-M (era-matched)",
    ),
    "family_era_matched_shv": (
        REPO / "results/multi_family_holdout/splits/family_era_matched_shv.npz",
        REPO / "results/multi_family_holdout/paired_delta_multi_family.csv",
        "SHV (era-matched)",
    ),
    "family_era_matched_tem": (
        REPO / "results/multi_family_holdout/splits/family_era_matched_tem.npz",
        REPO / "results/multi_family_holdout/paired_delta_multi_family.csv",
        "TEM (era-matched)",
    ),
}

# Fail-closed headline anchors (existing numbers; never recomputed, only checked).
# family_ok_rows/flips count ALL models (8 cells x 3 = 24; flips 3+4+3=10) per
# rescue_decomposition / era_matched; era/shv/tem OK rows are logreg-only cells.
HEADLINES_ALL_MODELS = [
    ("family_ok_rows", 24, "family"),
    ("family_flips", 10, "family"),
]
HEADLINES_LOGREG = [
    ("era_ok_rows", 7, "family_era_matched"),
    ("era_flips", 2, "family_era_matched", "flips"),
    ("shv_ok_rows", 9, "family_era_matched_shv"),
    ("tem_ok_rows", 9, "family_era_matched_tem"),
]

FAMILY_WT = {"CTX-M": "CTX-M-9", "SHV": "SHV-1", "TEM": "TEM-1"}


# ---------------------------------------------------------------------------
# pure-logic helpers (self-check only; no artifact reads)
# ---------------------------------------------------------------------------


def genome_half(genome_id: str) -> int:
    """Deterministic 50/50 split: sha256(genome_id) hex digest, last byte % 2."""
    h = hashlib.sha256(str(genome_id).encode("utf-8")).hexdigest()
    return int(h[-2:], 16) % 2


def pairwise_delta_contributions(
    y: np.ndarray, score_e: np.ndarray, score_p: np.ndarray
) -> np.ndarray:
    """Per-genome contribution to AUROC(score_e) - AUROC(score_p).

    For positive genome i: mean over negatives of [I(e_i>e_j) - I(p_i>p_j)].
    For negative genome j: mean over positives of the same contrast.
    The mean over all genomes equals the cell delta_auroc (both class-weighted
    means coincide with the pairwise U-statistic).
    """
    y = np.asarray(y, dtype=int)
    score_e = np.asarray(score_e, dtype=float)
    score_p = np.asarray(score_p, dtype=float)
    n = len(y)
    if n == 0:
        return np.zeros(0, dtype=float)
    pos = np.flatnonzero(y == 1)
    neg = np.flatnonzero(y == 0)
    if len(pos) == 0 or len(neg) == 0:
        return np.full(n, np.nan, dtype=float)
    # pairwise indicators (n_pos x n_neg)
    ge = (score_e[pos][:, None] > score_e[neg][None, :]).astype(float)
    gp = (score_p[pos][:, None] > score_p[neg][None, :]).astype(float)
    # ties contribute 0.5 in AUROC; match sklearn roc_auc_score convention
    ge_t = (score_e[pos][:, None] == score_e[neg][None, :]).astype(float) * 0.5
    gp_t = (score_p[pos][:, None] == score_p[neg][None, :]).astype(float) * 0.5
    diff = (ge + ge_t) - (gp + gp_t)
    contrib = np.full(n, np.nan, dtype=float)
    contrib[pos] = diff.mean(axis=1)
    contrib[neg] = diff.mean(axis=0)
    return contrib


def cell_demean(values: np.ndarray, cell_ids: np.ndarray) -> np.ndarray:
    """Subtract the per-cell mean (cells with all-NaN stay NaN)."""
    values = np.asarray(values, dtype=float)
    cell_ids = np.asarray(cell_ids)
    out = np.full_like(values, np.nan)
    for c in pd.unique(cell_ids):
        mask = cell_ids == c
        v = values[mask]
        if np.isfinite(v).any():
            out[mask] = v - np.nanmean(v)
    return out


def stratified_indices(cell_ids: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Resample genome indices within each cell (stratified bootstrap)."""
    cell_ids = np.asarray(cell_ids)
    parts = []
    for c in pd.unique(cell_ids):
        idx = np.flatnonzero(cell_ids == c)
        parts.append(rng.choice(idx, size=len(idx), replace=True))
    return np.concatenate(parts) if parts else np.zeros(0, dtype=int)


def linear_slope(x: np.ndarray, y: np.ndarray) -> float:
    """OLS slope of y on x; NaN when degenerate."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    if mask.sum() < 3:
        return float("nan")
    xv, yv = x[mask], y[mask]
    if np.ptp(xv) == 0:
        return float("nan")
    return float(np.polyfit(xv, yv, 1)[0])


# A stratified draw is a pure function of (cell layout, seed): the same cells
# are re-bootstrapped for every arm / model / axis, and paired-bootstrap
# semantics need one shared set of indices. Cache the draw matrix (bounded).
_STRAT_CACHE: dict[tuple, np.ndarray] = {}
_STRAT_CACHE_MAX = 4
_STRAT_CACHE_MAX_ELEMS = 8_000_000  # 4 bytes/elem -> 32 MB per cached matrix
_SLOPE_CHUNK = 1024
_SLOPE_CHUNK_ELEMS = 8_000_000  # per-chunk (rows x n) cap -> 64 MB per matrix
_BIN_BOOT = N_BOOT // 5  # 2000 reps for bin CIs


def _stratified_draws(
    cell_ids: np.ndarray, rng: np.random.Generator, n_rep: int
) -> np.ndarray:
    """``n_rep`` stratified draws as one (n_rep, n) index matrix.

    ``stratified_indices`` draws, replicate by replicate, ``len(members[c])``
    bounded integers per cell; one ``integers`` call with a per-column bound
    consumes the generator in that same order, so the indices are the same
    draws (the paired bootstrap keeps its resampling indices).
    """
    cell_ids = np.asarray(cell_ids)
    members = [np.flatnonzero(cell_ids == c) for c in pd.unique(cell_ids)]
    sizes = np.array([len(m) for m in members], dtype=np.int64)
    flat = np.concatenate(members)
    base = np.repeat(np.concatenate(([0], np.cumsum(sizes)[:-1])), sizes)
    high = np.repeat(sizes, sizes)
    offs = rng.integers(0, high, size=(n_rep, len(high)), dtype=np.int64)
    return flat[base[None, :] + offs]


def stratified_index_matrix(
    cell_ids: np.ndarray, n_boot: int = SLOPE_BOOT, seed: int = 42
) -> np.ndarray:
    """Cached (n_boot, n) stratified draws for one cell layout."""
    cell_ids = np.asarray(cell_ids)
    key = (tuple(cell_ids.tolist()), int(n_boot), int(seed))
    idx = _STRAT_CACHE.get(key)
    if idx is not None:
        return idx
    idx = _stratified_draws(
        cell_ids, np.random.default_rng(seed), n_boot
    ).astype(np.int32)
    if idx.size <= _STRAT_CACHE_MAX_ELEMS:
        if len(_STRAT_CACHE) >= _STRAT_CACHE_MAX:
            _STRAT_CACHE.pop(next(iter(_STRAT_CACHE)))
        _STRAT_CACHE[key] = idx
    return idx


def _slope_replicates(xd: np.ndarray, yd: np.ndarray, idx: np.ndarray) -> np.ndarray:
    """Per-replicate OLS slope from cov/var sums (same vertex as polyfit)."""
    n = len(xd)
    step = max(1, min(_SLOPE_CHUNK, _SLOPE_CHUNK_ELEMS // max(n, 1)))
    out = []
    for start in range(0, len(idx), step):
        sub = idx[start:start + step]
        xm, ym = xd[sub], yd[sub]
        sx, sy = xm.sum(axis=1), ym.sum(axis=1)
        sxx = np.einsum("ij,ij->i", xm, xm)
        sxy = np.einsum("ij,ij->i", xm, ym)
        sxx_c = sxx - sx * sx / n
        sxy_c = sxy - sx * sy / n
        vals = np.full(len(sub), np.nan)
        ok = (sxx_c != 0) & (np.ptp(xm, axis=1) != 0)
        np.divide(sxy_c, sxx_c, out=vals, where=ok)
        out.append(vals)
    return np.concatenate(out) if out else np.zeros(0, dtype=float)


def slope_bootstrap(
    x: np.ndarray, y: np.ndarray, cell_ids: np.ndarray,
    n_boot: int = SLOPE_BOOT, seed: int = 42,
) -> dict:
    """Stratified-bootstrap CI for the cell-demeaned OLS slope."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    cell_ids = np.asarray(cell_ids)
    mask = np.isfinite(x) & np.isfinite(y)
    x, y, cell_ids = x[mask], y[mask], cell_ids[mask]
    if len(x) < 5:
        return {"slope": float("nan"), "ci_lo": float("nan"),
                "ci_hi": float("nan"), "n": int(len(x)), "n_boot_valid": 0}
    xd = cell_demean(x, cell_ids)
    yd = cell_demean(y, cell_ids)
    point = linear_slope(xd, yd)
    # every resample draws its values from xd, so a flat xd is flat in every
    # replicate: the per-replicate degeneracy check collapses to one global one
    if n_boot <= 0 or np.ptp(xd) == 0:
        return {"slope": point, "ci_lo": float("nan"), "ci_hi": float("nan"),
                "n": int(len(x)), "n_boot_valid": 0}
    arr = _slope_replicates(xd, yd, stratified_index_matrix(cell_ids, n_boot, seed))
    arr = arr[np.isfinite(arr)]
    if len(arr) == 0:
        return {"slope": point, "ci_lo": float("nan"), "ci_hi": float("nan"),
                "n": int(len(x)), "n_boot_valid": 0}
    return {
        "slope": float(point),
        "ci_lo": float(np.percentile(arr, 2.5)),
        "ci_hi": float(np.percentile(arr, 97.5)),
        "n": int(len(x)),
        "n_boot_valid": int(len(arr)),
    }


def spearman_safe(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """Spearman rho / p; (nan, nan) when degenerate."""
    from scipy.stats import spearmanr
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    if mask.sum() < 3 or np.unique(x[mask]).size < 2 or np.unique(y[mask]).size < 2:
        return float("nan"), float("nan")
    rho, p = spearmanr(x[mask], y[mask])
    return float(rho), float(p)


def novelty_bins(
    x: np.ndarray, y: np.ndarray, cell_ids: np.ndarray, n_bins: int = 5
) -> pd.DataFrame:
    """Quintile bins of novelty x vs rescue y (pooled, cell-demeaned y)."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    cell_ids = np.asarray(cell_ids)
    mask = np.isfinite(x) & np.isfinite(y)
    x, y, cell_ids = x[mask], y[mask], cell_ids[mask]
    y_dm = cell_demean(y, cell_ids)
    if len(x) < n_bins:
        return pd.DataFrame(columns=["bin", "x_lo", "x_hi", "n",
                                     "y_mean", "y_ci_lo", "y_ci_hi"])
    # rank-based bins (robust to skew)
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(len(x), dtype=float)
    ranks[order] = np.arange(len(x))
    bin_id = np.minimum((ranks * n_bins / len(x)).astype(int), n_bins - 1)
    rows = []
    rng = np.random.default_rng(42)
    for b in range(n_bins):
        sel = bin_id == b
        if not sel.any():
            continue
        xb, yb, cb = x[sel], y_dm[sel], cell_ids[sel]
        # chunked draws keep the generator stream (same draws, bounded memory)
        step = max(1, min(_BIN_BOOT, _SLOPE_CHUNK_ELEMS // max(len(cb), 1)))
        means = []
        for st in range(0, _BIN_BOOT, step):
            idx = _stratified_draws(cb, rng, min(step, _BIN_BOOT - st))
            means.append(yb[idx].mean(axis=1))
        arr = np.concatenate(means)
        rows.append({
            "bin": b,
            "x_lo": float(xb.min()),
            "x_hi": float(xb.max()),
            "n": int(sel.sum()),
            "y_mean": float(np.mean(yb)),
            "y_ci_lo": float(np.percentile(arr, 2.5)),
            "y_ci_hi": float(np.percentile(arr, 97.5)),
        })
    return pd.DataFrame(rows)


def shape_verdict(bins: pd.DataFrame, rho: float, p_rho: float) -> str:
    """Classify dose-response shape from binned means + Spearman."""
    if bins.empty or len(bins) < 3:
        return "inconclusive"
    means = bins["y_mean"].to_numpy(dtype=float)
    diffs = np.diff(means)
    monotone_up = np.all(diffs >= -1e-12)
    monotone_down = np.all(diffs <= 1e-12)
    # saturation: rises then plateaus (last half-range change small)
    span = np.nanmax(means) - np.nanmin(means)
    if span > 0:
        tail_change = abs(means[-1] - means[len(means) // 2]) / span
    else:
        tail_change = np.inf
    # threshold: early bins flat (range < 20% of span), late jump
    head = means[: max(2, len(means) // 2)]
    head_range = float(np.ptp(head)) if len(head) > 1 else np.inf
    head_flat = span > 0 and head_range < 0.2 * span
    if np.isfinite(p_rho) and p_rho < 0.05 and rho > 0 and monotone_up:
        if tail_change < 0.25 and not head_flat:
            return "linear_or_saturating"
        if head_flat:
            return "threshold"
        return "monotone_increasing"
    if np.isfinite(p_rho) and p_rho < 0.05 and rho < 0 and monotone_down:
        return "monotone_decreasing"
    if np.isfinite(rho) and p_rho >= 0.05:
        return "no_clear_dose_response"
    return "inconclusive"


def fit_line_row(
    arm: str, model: str, axis: str, half: str, x: np.ndarray,
    y: np.ndarray, cell_ids: np.ndarray,
) -> dict:
    """One fit-summary row: slope + bootstrap CI + Spearman + shape."""
    mask = np.isfinite(np.asarray(x, float)) & np.isfinite(np.asarray(y, float))
    x, y, cell_ids = np.asarray(x, float)[mask], np.asarray(y, float)[mask], \
        np.asarray(cell_ids)[mask]
    fit = slope_bootstrap(x, y, cell_ids, n_boot=SLOPE_BOOT, seed=42)
    rho, p_rho = spearman_safe(cell_demean(x, cell_ids), cell_demean(y, cell_ids))
    bins = novelty_bins(x, y, cell_ids, n_bins=5)
    shape = shape_verdict(bins, rho, p_rho)
    return {
        "arm": arm, "model": model, "axis": axis, "half": half,
        "n_genomes": fit["n"], "n_cells": int(len(pd.unique(cell_ids))),
        "slope": fit["slope"], "slope_ci_lo": fit["ci_lo"],
        "slope_ci_hi": fit["ci_hi"], "n_boot_valid": fit["n_boot_valid"],
        "spearman_rho": rho, "spearman_p": p_rho, "shape": shape,
    }


# ---------------------------------------------------------------------------
# artifact-side helpers
# ---------------------------------------------------------------------------


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name is not None:
            seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def allele_novelty_tables(
    allele_labels: pd.DataFrame, seqs: dict[str, str]
) -> tuple[dict[str, int], dict[str, float]]:
    """allele -> (n_variants vs family WT, hamming/len to family WT)."""
    n_mut: dict[str, int] = {}
    seqdist: dict[str, float] = {}
    for r in allele_labels.itertuples():
        fam = str(r.gene_family)
        if fam not in FAMILY_WT:
            continue
        n_mut[str(r.allele)] = int(r.n_variants)
        wt_name = FAMILY_WT[fam]
        s, wt = seqs.get(str(r.allele)), seqs.get(wt_name)
        if s and wt and len(s) == len(wt) and len(s) > 0:
            d = sum(a != b for a, b in zip(s, wt))
            seqdist[str(r.allele)] = d / len(wt)
        else:
            seqdist[str(r.allele)] = float("nan")
    return n_mut, seqdist


def genome_novelty(
    genome_id: str,
    carried_alleles: set[str],
    n_mut_tab: dict[str, int],
    seqdist_tab: dict[str, float],
) -> tuple[float, float]:
    """mean_n_mut and mean_seqdist over carried labeled alleles (NaN if none)."""
    muts, dists = [], []
    for a in sorted(carried_alleles):
        if a in n_mut_tab:
            muts.append(float(n_mut_tab[a]))
        if a in seqdist_tab and np.isfinite(seqdist_tab[a]):
            dists.append(float(seqdist_tab[a]))
    m = float(np.mean(muts)) if muts else float("nan")
    d = float(np.mean(dists)) if dists else float("nan")
    return m, d


def cell_oov_frac(
    test_genomes: list[str], records: dict[str, set[str]], vocab: set[str]
) -> dict[str, float]:
    """Per-genome OOV fraction vs cell train vocab; returns genome->frac."""
    out: dict[str, float] = {}
    for g in test_genomes:
        keys = records.get(g, set())
        if not keys:
            out[g] = float("nan")
            continue
        n_oov = sum(1 for k in keys if k not in vocab)
        out[g] = n_oov / len(keys)
    return out


def check_headlines(stored_by_arm: dict[str, pd.DataFrame]) -> list[dict]:
    """Fail-closed anchor checks against existing stored CSVs."""
    results = []

    def record(name, expected, actual, ok):
        results.append({"check": name, "expected": expected,
                        "actual": actual, "pass": bool(ok)})

    for name, expected, arm in HEADLINES_ALL_MODELS:
        df = stored_by_arm.get(arm)
        if df is None:
            record(name, expected, None, False)
            continue
        sub = df[df.status == "OK"]
        if name.endswith("_flips"):
            actual = int((sub.delta_ci_lo > 0).sum())
        else:
            actual = int(len(sub))
        record(name, expected, actual, actual == expected)

    for entry in HEADLINES_LOGREG:
        name, expected, arm = entry[0], entry[1], entry[2]
        kind = entry[3] if len(entry) > 3 else None
        df = stored_by_arm.get(arm)
        if df is None:
            record(name, expected, None, False)
            continue
        sub = df[(df.model == "logreg") & (df.status == "OK")]
        if kind == "flips":
            actual = int((sub.delta_ci_lo > 0).sum())
        else:
            actual = int(len(sub))
        record(name, expected, actual, actual == expected)

    # pip-tazo anchor on family fold
    fam = stored_by_arm.get("family")
    if fam is not None:
        row = fam[(fam.drug == "piperacillin/tazobactam")
                  & (fam.model == "logreg") & (fam.status == "OK")]
        if len(row) == 1:
            p = float(row.iloc[0].auroc_presence)
            e = float(row.iloc[0].auroc_embedding)
            record("pip_tazo_presence", 0.145, round(p, 3),
                   abs(round(p, 3) - 0.145) < 5e-4)
            record("pip_tazo_embedding", 0.959, round(e, 3),
                   abs(round(e, 3) - 0.959) < 5e-4)
        else:
            record("pip_tazo_rows", 1, len(row), False)
    return results


def self_check() -> int:
    """Pure-logic tests on synthetic inputs; no artifact reads."""
    # half split deterministic + balanced-ish
    halves = [genome_half(f"g{i}") for i in range(2000)]
    assert set(halves) == {0, 1}
    assert abs(np.mean(halves) - 0.5) < 0.05
    assert genome_half("1045010.61") == genome_half("1045010.61")

    # pairwise contributions aggregate to delta_auroc
    rng = np.random.default_rng(0)
    y = np.array([1, 1, 0, 0, 0, 1, 0, 1])
    s_p = rng.uniform(size=8)
    s_e = rng.uniform(size=8)
    c = pairwise_delta_contributions(y, s_e, s_p)
    assert c.shape == (8,)
    # AUROC via rank comparison
    from sklearn.metrics import roc_auc_score
    delta = roc_auc_score(y, s_e) - roc_auc_score(y, s_p)
    assert abs(c.mean() - delta) < 1e-12, (c.mean(), delta)

    # ties: equal scores contribute 0.5
    s_e2 = np.array([0.9, 0.9, 0.1, 0.1])
    s_p2 = np.array([0.5, 0.5, 0.5, 0.5])
    y2 = np.array([1, 1, 0, 0])
    c2 = pairwise_delta_contributions(y2, s_e2, s_p2)
    d2 = roc_auc_score(y2, s_e2) - roc_auc_score(y2, s_p2)
    assert abs(c2.mean() - d2) < 1e-12

    # cell demean
    v = np.array([1.0, 3.0, 10.0, 14.0])
    cells = np.array(["a", "a", "b", "b"])
    dm = cell_demean(v, cells)
    assert np.allclose(dm, [-1.0, 1.0, -2.0, 2.0])

    # slope recovers planted signal
    x = rng.uniform(0, 1, 400)
    cells4 = np.array(["c0", "c1", "c2", "c3"])[np.arange(400) % 4]
    y4 = 2.0 * cell_demean(x, cells4) + rng.normal(0, 0.05, 400)
    fit = slope_bootstrap(x, y4, cells4, n_boot=200, seed=1)
    assert fit["slope"] > 1.5, fit
    assert fit["ci_lo"] > 0, fit

    # bins + shape
    bins = novelty_bins(x, y4, cells4, n_bins=5)
    assert len(bins) == 5
    rho, p = spearman_safe(cell_demean(x, cells4), cell_demean(y4, cells4))
    assert rho > 0.8 and p < 0.01
    verdict = shape_verdict(bins, rho, p)
    assert verdict in {"monotone_increasing", "linear_or_saturating"}, verdict

    # monotone decreasing
    y_neg = -2.0 * cell_demean(x, cells4) + rng.normal(0, 0.05, 400)
    bins_n = novelty_bins(x, y_neg, cells4, n_bins=5)
    rho_n, p_n = spearman_safe(cell_demean(x, cells4), cell_demean(y_neg, cells4))
    assert rho_n < -0.8
    assert shape_verdict(bins_n, rho_n, p_n) == "monotone_decreasing"

    # flat -> no_clear_dose_response
    y_flat = rng.normal(0, 1, 400)
    bins_f = novelty_bins(x, y_flat, cells4, n_bins=5)
    rho_f, p_f = spearman_safe(cell_demean(x, cells4), cell_demean(y_flat, cells4))
    assert p_f > 0.05 or abs(rho_f) < 0.3
    assert shape_verdict(bins_f, rho_f, p_f) in {
        "no_clear_dose_response", "inconclusive"}

    # stratified bootstrap keeps cell sizes
    idx = stratified_indices(cells, np.random.default_rng(0))
    assert len(idx) == len(cells)

    # vectorized draws replay the per-replicate loop's exact stream
    rng_a = np.random.default_rng(0)
    legacy = np.concatenate([stratified_indices(cells, rng_a) for _ in range(20)])
    mat = _stratified_draws(cells, np.random.default_rng(0), 20)
    assert np.array_equal(legacy, mat.reshape(-1))

    # vectorized slope CI == the per-replicate polyfit loop (last-bit parity)
    xd, yd = cell_demean(x, cells4), cell_demean(y4, cells4)
    rng_b = np.random.default_rng(1)
    boots = []
    for _ in range(100):
        ii = stratified_indices(cells4, rng_b)
        s = linear_slope(xd[ii], yd[ii])
        if np.isfinite(s):
            boots.append(s)
    ref = np.percentile(boots, (2.5, 97.5))
    fit_v = slope_bootstrap(x, y4, cells4, n_boot=100, seed=1)
    assert fit_v["n_boot_valid"] == len(boots)
    assert abs(fit_v["ci_lo"] - ref[0]) <= 1e-12 * max(1.0, abs(ref[0]))
    assert abs(fit_v["ci_hi"] - ref[1]) <= 1e-12 * max(1.0, abs(ref[1]))

    print("SELF-CHECK OK")
    return 0


# ---------------------------------------------------------------------------
# per-genome score extraction (21 protocol)
# ---------------------------------------------------------------------------


def cell_genome_rows(
    m16, m20, labels, sp, contract, species, drug, records, lookup,
    models, seeds, label_sha,
    n_mut_tab, seqdist_tab, allele_by_genome,
) -> list[dict]:
    """Per-genome novelty + rescue contribution for one cell x model."""
    from sklearn.feature_extraction import DictVectorizer

    cells = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
    tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
    te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
    y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
    y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
    summary = {
        "split": str(contract.get("split", "")),
        "species": species,
        "drug": drug,
        "n_train": int(len(tr)),
        "n_test": int(len(te)),
        "n_train_R": int(y_tr.sum()),
        "n_test_R": int(y_te.sum()),
        "n_test_S": int(len(te) - y_te.sum()),
        "labels_sha256": label_sha,
    }
    if len(tr) == 0 or len(te) == 0 or len(set(y_tr)) < 2 or len(set(y_te)) < 2:
        return [{**summary, "model": m, "status": "SINGLE_CLASS_OR_UNAVAILABLE"}
                for m in models]

    tr_genomes = labels.iloc[tr].genome_id.tolist()
    te_genomes = labels.iloc[te].genome_id.tolist()

    # cell train vocab (presence DictVectorizer keys; records[g] is a dict)
    vocab: set[str] = set()
    for g in tr_genomes:
        vocab |= set(records.get(g, {}))
    oov_frac = cell_oov_frac(te_genomes, records, vocab)

    vectorizer = DictVectorizer(sparse=True)
    x_p_tr = vectorizer.fit_transform([records.get(g, {}) for g in tr_genomes])
    x_p_te = vectorizer.transform([records.get(g, {}) for g in te_genomes])
    if x_p_tr.shape[1] == 0:
        raise ValueError(f"no presence features in {species}/{drug}")
    x_e_tr, _ = m20.feature_matrix(lookup, tr_genomes)
    x_e_te, _ = m20.feature_matrix(lookup, te_genomes)

    rows: list[dict] = []
    for model in models:
        scores_p = m16._seed_scores(model, x_p_tr, y_tr, x_p_te, seeds)
        scores_e = m16._seed_scores(model, x_e_tr, y_tr, x_e_te, seeds)
        mean_p = np.mean(np.stack(scores_p), axis=0)
        mean_e = np.mean(np.stack(scores_e), axis=0)
        contrib = pairwise_delta_contributions(y_te, mean_e, mean_p)
        for i, g in enumerate(te_genomes):
            alleles = allele_by_genome.get(g, set())
            n_mut, seqdist = genome_novelty(g, alleles, n_mut_tab, seqdist_tab)
            rows.append({
                **summary,
                "model": model,
                "genome_id": g,
                "y": int(y_te[i]),
                "score_presence": float(mean_p[i]),
                "score_embedding": float(mean_e[i]),
                "rescue_contrib": float(contrib[i]),
                "half": genome_half(g),
                "mean_n_mut": n_mut,
                "mean_seqdist": seqdist,
                "mean_oov_frac": float(oov_frac.get(g, np.nan)),
                "n_carried_alleles": len(alleles),
                "status": "OK",
                "canonical_status": (
                    "canonical" if model == "logreg"
                    else "pending_canonical_win4070"
                ),
            })
    return rows


def load_allele_by_genome(inventory: pd.DataFrame) -> dict[str, set[str]]:
    """genome_id -> stripped bla allele symbols (feature-eligible bla_protein)."""
    out: dict[str, set[str]] = {}
    inv = inventory[(inventory.call_kind == "bla_protein")
                    & (inventory.feature_eligible.str.lower() == "true")]
    for r in inv.itertuples():
        allele = str(r.gene_symbol)
        if allele.startswith("bla"):
            allele = allele[3:]
        out.setdefault(str(r.genome_id), set()).add(allele)
    return out


def load_stored_deltas() -> dict[str, pd.DataFrame]:
    """Stored cell-level delta CSVs keyed by arm (read-only)."""
    out = {}
    for arm, (_split, csv, _label) in ARMS.items():
        if not csv.is_file():
            raise FileNotFoundError(f"missing stored delta CSV for {arm}: {csv}")
        df = pd.read_csv(csv)
        if arm in ("family_era_matched_shv", "family_era_matched_tem"):
            df = df[df.split == arm].copy()
        elif arm == "family":
            df = df[df.split == "family"].copy()
        else:
            df = df[df.split == arm].copy()
        out[arm] = df
    return out


def run_headline_gate(stored: dict[str, pd.DataFrame]) -> list[dict]:
    checks = check_headlines(stored)
    failed = [c for c in checks if not c["pass"]]
    if failed:
        raise SystemExit(f"headline gate FAILED: {failed}")
    return checks


# ---------------------------------------------------------------------------
# main analysis
# ---------------------------------------------------------------------------


def collect_per_genome(
    m16, m20, labels, inventory, lookup, n_mut_tab, seqdist_tab,
    allele_by_genome, models, seeds, label_sha, stored,
) -> tuple[pd.DataFrame, list[dict]]:
    """Evaluate every OK cell of every arm; return per-genome frame + gates."""
    records = m16.feature_records(inventory)
    all_rows: list[dict] = []
    repro_gates: list[dict] = []
    for arm, (split_path, _csv, arm_label) in ARMS.items():
        if arm not in stored:
            continue
        ok_cells = stored[arm][(stored[arm].status == "OK")
                               & (stored[arm].model == PRIMARY_MODEL)]
        if ok_cells.empty:
            continue
        sp, contract = m16.verified_split(split_path, labels, label_sha)
        for _, cell in ok_cells.iterrows():
            species, drug = str(cell.species), str(cell.drug)
            rows = cell_genome_rows(
                m16, m20, labels, sp, contract, species, drug,
                records, lookup, models, seeds, label_sha,
                n_mut_tab, seqdist_tab, allele_by_genome,
            )
            for row in rows:
                row["arm"] = arm
                row["arm_label"] = arm_label
            all_rows.extend(rows)
            # reproduction gate: mean(contrib) == stored delta (per model)
            for model in models:
                sub = [r for r in rows if r.get("model") == model
                       and r.get("status") == "OK"]
                if not sub:
                    continue
                stored_row = stored[arm][(stored[arm].species == species)
                                         & (stored[arm].drug == drug)
                                         & (stored[arm].model == model)]
                if stored_row.empty or stored_row.iloc[0].status != "OK":
                    continue
                mean_c = float(np.mean([r["rescue_contrib"] for r in sub]))
                stored_delta = float(stored_row.iloc[0].delta_auroc)
                diff = abs(mean_c - stored_delta)
                repro_gates.append({
                    "arm": arm, "species": species, "drug": drug,
                    "model": model, "mean_contrib": mean_c,
                    "stored_delta": stored_delta, "abs_diff": diff,
                    "pass": diff <= REPRO_TOL,
                    "canonical_status": (
                        "canonical" if model == "logreg"
                        else "pending_canonical_win4070"
                    ),
                })
    failed = [g for g in repro_gates
              if not g["pass"] and g["model"] == PRIMARY_MODEL]
    if failed:
        raise SystemExit(
            f"reproduction gate FAILED (logreg): {len(failed)} {failed[:3]}")
    soft = [g for g in repro_gates
            if not g["pass"] and g["model"] != PRIMARY_MODEL]
    if soft:
        print(f"[gate] {len(soft)} non-logreg repro diffs recorded as "
              f"cross-machine drift (pending canonical), not fatal",
              flush=True)
    return pd.DataFrame(all_rows), repro_gates


def dose_tables(
    frame: pd.DataFrame, half: int | None, models: tuple[str, ...]
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Dose-response bins + fit summaries for the requested half (None=all)."""
    if half is not None:
        frame = frame[frame.half == half]
    bin_rows, fit_rows = [], []
    axes = ("mean_n_mut", "mean_seqdist", "mean_oov_frac")
    for arm in sorted(frame.arm.unique()):
        arm_df = frame[frame.arm == arm]
        for model in models:
            m_df = arm_df[arm_df.model == model]
            if m_df.empty:
                continue
            cell_ids = (m_df.species + "|" + m_df.drug).to_numpy()
            y = m_df.rescue_contrib.to_numpy(dtype=float)
            for axis in axes:
                x = m_df[axis].to_numpy(dtype=float)
                fit = fit_line_row(arm, model, axis,
                                   "all" if half is None else f"half{half}",
                                   x, y, cell_ids)
                fit_rows.append(fit)
                bins = novelty_bins(x, y, cell_ids, n_bins=5)
                for _, b in bins.iterrows():
                    bin_rows.append({
                        "arm": arm, "model": model, "axis": axis,
                        "half": "all" if half is None else f"half{half}",
                        **{k: b[k] for k in
                           ("bin", "x_lo", "x_hi", "n",
                            "y_mean", "y_ci_lo", "y_ci_hi")},
                    })
    return pd.DataFrame(bin_rows), pd.DataFrame(fit_rows)


def write_sidecars(paths: list[Path]) -> None:
    for p in paths:
        if p.is_file():
            digest = sha256_file(p)
            p.with_suffix(p.suffix + ".sha256").write_text(
                f"{digest}  {p.name}\n")


def provenance_block(extra: dict) -> dict:
    block = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "script": str(Path(__file__).resolve().relative_to(REPO)),
        "script_sha256": sha256_file(Path(__file__).resolve()),
        "python": sys.version.split()[0],
        "platform": sys.platform,
        "protocol": "21_g2_paired_delta cell_rows (per-genome extension)",
        "seeds": list(SEEDS),
        "primary_model": PRIMARY_MODEL,
        "rf_xgb_canonical_status": "pending_canonical_win4070",
        "delta_definition": (
            "per-genome pairwise AUROC flip contribution; "
            "mean over cell genomes == cell delta_auroc"
        ),
        "novelty_axes": {
            "mean_n_mut": "mean bla n_variants vs family WT "
                          "(CTX-M-9/SHV-1/TEM-1, bla_variant_labels)",
            "mean_seqdist": "mean Hamming/len to family WT (allele_seqs.fa)",
            "mean_oov_frac": "per-genome feature-key OOV fraction vs "
                             "cell train vocab",
        },
        "half_split": "sha256(genome_id) last byte % 2; 0=exploration, "
                      "1=confirmation",
        "inputs": {},
    }
    block.update(extra)
    return block


def collect_inputs_hashed() -> dict:
    paths = {
        "labels": DEFAULT_LABELS,
        "inventory": DEFAULT_INVENTORY,
        "features": DEFAULT_FEATURES,
        "allele_labels": DEFAULT_ALLELE_LABELS,
        "fasta": DEFAULT_FASTA,
    }
    for arm, (split, csv, _l) in ARMS.items():
        paths[f"split_{arm}"] = split
        paths[f"delta_{arm}"] = csv
    return {k: sha256_file(p) if p.is_file() else None
            for k, p in paths.items()}


def run_dose(args) -> int:
    """B4-1: exploratory per-genome dose-response."""
    m16 = load_script("amr_16_kmer", REPO / "scripts" / "16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts" / "20_embed_baseline.py")
    labels, _ = m16.split_module().load_labels(DEFAULT_LABELS)
    label_sha = sha256_file(DEFAULT_LABELS)
    inventory = pd.read_csv(DEFAULT_INVENTORY, dtype=str, keep_default_na=False)
    lookup, _ = m20.load_feature_lookup(DEFAULT_FEATURES)
    allele_labels = pd.read_csv(DEFAULT_ALLELE_LABELS)
    seqs = read_fasta(DEFAULT_FASTA)
    n_mut_tab, seqdist_tab = allele_novelty_tables(allele_labels, seqs)
    allele_by_genome = load_allele_by_genome(inventory)

    stored = load_stored_deltas()
    headline_checks = run_headline_gate(stored)
    print(f"[gate] headlines OK ({len(headline_checks)} checks)", flush=True)

    models = tuple(args.models.split(",")) if args.models else MODELS
    frame, repro_gates = collect_per_genome(
        m16, m20, labels, inventory, lookup, n_mut_tab, seqdist_tab,
        allele_by_genome, models, SEEDS, label_sha, stored,
    )
    print(f"[collect] {len(frame)} per-genome rows, "
          f"{sum(g['pass'] for g in repro_gates)}/{len(repro_gates)} "
          f"repro gates pass", flush=True)

    OUT_DOSE_DIR.mkdir(parents=True, exist_ok=True)

    # exploration half (primary dose-response) + full (sensitivity)
    bins_e, fits_e = dose_tables(frame, half=0, models=models)
    bins_f, fits_f = dose_tables(frame, half=None, models=models)
    # species-stratified (pre-specified secondary slice)
    spec_rows = []
    for arm in sorted(frame.arm.unique()):
        for model in models:
            for sp_name in sorted(frame.species.unique()):
                sub = frame[(frame.arm == arm) & (frame.model == model)
                            & (frame.species == sp_name) & (frame.half == 0)]
                if sub.empty:
                    continue
                cell_ids = (sub.species + "|" + sub.drug).to_numpy()
                y = sub.rescue_contrib.to_numpy(float)
                for axis in ("mean_n_mut", "mean_seqdist", "mean_oov_frac"):
                    x = sub[axis].to_numpy(float)
                    fit = fit_line_row(arm, model, axis, "half0_species",
                                       x, y, cell_ids)
                    fit["species"] = sp_name
                    spec_rows.append(fit)

    out_per = OUT_DOSE_DIR / "per_genome_scores.csv"
    out_bins_e = OUT_DOSE_DIR / "dose_bins_exploration.csv"
    out_fits_e = OUT_DOSE_DIR / "dose_fits_exploration.csv"
    out_bins_f = OUT_DOSE_DIR / "dose_bins_full.csv"
    out_fits_f = OUT_DOSE_DIR / "dose_fits_full.csv"
    out_spec = OUT_DOSE_DIR / "dose_fits_species.csv"
    out_repro = OUT_DOSE_DIR / "reproduction_gates.csv"
    out_prov = OUT_DOSE_DIR / "provenance.json"

    frame.to_csv(out_per, index=False)
    bins_e.to_csv(out_bins_e, index=False)
    fits_e.to_csv(out_fits_e, index=False)
    bins_f.to_csv(out_bins_f, index=False)
    fits_f.to_csv(out_fits_f, index=False)
    pd.DataFrame(spec_rows).to_csv(out_spec, index=False)
    pd.DataFrame(repro_gates).to_csv(out_repro, index=False)

    prov = provenance_block({
        "mode": "dose",
        "headline_checks": headline_checks,
        "repro_gates_pass": sum(g["pass"] for g in repro_gates),
        "repro_gates_total": len(repro_gates),
        "n_per_genome_rows": int(len(frame)),
        "arms": {a: ARMS[a][2] for a in ARMS},
        "inputs_sha256": collect_inputs_hashed(),
    })
    out_prov.write_text(json.dumps(prov, indent=2, ensure_ascii=False) + "\n")

    # markdown report
    md = build_dose_report(frame, fits_e, fits_f, bins_e, headline_checks,
                           repro_gates)
    out_md = OUT_DOSE_DIR / "dose_response_report.md"
    out_md.write_text(md)

    write_sidecars([out_per, out_bins_e, out_fits_e, out_bins_f, out_fits_f,
                    out_spec, out_repro, out_prov, out_md])
    print(f"[dose] wrote {len(list(OUT_DOSE_DIR.glob('*')))} files "
          f"in {OUT_DOSE_DIR}", flush=True)
    return 0


def build_dose_report(
    frame: pd.DataFrame, fits_e: pd.DataFrame, fits_f: pd.DataFrame,
    bins_e: pd.DataFrame, headline_checks: list[dict],
    repro_gates: list[dict],
) -> str:
    lines = [
        "# B4-1 per-genome 剂量-反应（探索性，2026-11-02，m4air 本地）",
        "",
        "> 性质：**探索性描述 + 回归系数照实报**；确认性判定见 "
        "`results/prereg_confirm/`（盲态预注册，计划先行）。"
        "rf/xgb 数字 `canonical_status=pending_canonical_win4070`（SSH 断连，"
        "本地算，不作 canonical）。不改任何既有数字。",
        "",
        "## 0. fail-closed 输入自洽",
        "",
        "| check | expected | actual | pass |",
        "|---|---|---|---|",
    ]
    for c in headline_checks:
        lines.append(f"| {c['check']} | {c['expected']} | {c['actual']} | "
                     f"{'PASS' if c['pass'] else 'FAIL'} |")
    n_repro = sum(g["pass"] for g in repro_gates)
    n_logreg = sum(1 for g in repro_gates
                   if g["model"] == PRIMARY_MODEL and g["pass"])
    n_logreg_tot = sum(1 for g in repro_gates if g["model"] == PRIMARY_MODEL)
    lines += [
        "",
        f"per-genome 复现闸：logreg {n_logreg}/{n_logreg_tot} PASS"
        f"（硬门，tol {REPRO_TOL}）；全部模型 {n_repro}/{len(repro_gates)} "
        f"PASS（rf/xgb 不复现记 cross-machine drift，不致命，"
        f"pending canonical）。",
        "",
        "## 1. 口径",
        "",
        "- **结局**：per-genome pairwise AUROC 贡献 "
        "`rescue_contrib`（嵌入 vs presence 的成对排序翻转，"
        "格内均值 = 该格 ΔAUROC）。",
        "- **新颖度轴**：`mean_n_mut`（携带 bla 等位对家族 WT 的平均"
        "变异数，CTX-M-9/SHV-1/TEM-1）；`mean_seqdist`（对家族 WT 的"
        "平均 Hamming/长度）；`mean_oov_frac`（基因组特征键对格训练"
        "词表的 OOV 比例）。",
        "- **半区分**：`sha256(genome_id)%2`，half0=探索、half1=确认"
        "（确认侧只在 B4-2 盲态跑）。",
        "- **回归**：格内去均值 OLS 斜率 + 分层 bootstrap（格内重抽，"
        f"B={SLOPE_BOOT}）95% CI；Spearman 与五分位分箱为描述性。",
        "- **形态**：`shape_verdict` 由分箱均值单调性 + Spearman 显著性"
        "归类（monotone / threshold / saturating / no_clear）。",
        "",
        "## 2. 探索半（half0）拟合摘要",
        "",
        "| arm | model | axis | n | cells | slope | CI | Spearman ρ | p | shape |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for _, r in fits_e.iterrows():
        lines.append(
            f"| {r.arm} | {r.model} | {r.axis} | {int(r.n_genomes)} | "
            f"{int(r.n_cells)} | {r.slope:+.4f} | "
            f"[{r.slope_ci_lo:+.4f},{r.slope_ci_hi:+.4f}] | "
            f"{r.spearman_rho:+.3f} | {r.spearman_p:.3g} | {r['shape']} |")

    lines += [
        "",
        "## 3. 全量（含确认半，敏感性；确认判定不依赖本表）",
        "",
        "| arm | model | axis | n | slope | CI | Spearman ρ | shape |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for _, r in fits_f.iterrows():
        lines.append(
            f"| {r.arm} | {r.model} | {r.axis} | {int(r.n_genomes)} | "
            f"{r.slope:+.4f} | [{r.slope_ci_lo:+.4f},{r.slope_ci_hi:+.4f}] | "
            f"{r.spearman_rho:+.3f} | {r['shape']} |")

    # headline primary-axis reading
    lines += ["", "## 4. 主读数（logreg × mean_n_mut × half0）", ""]
    prim = fits_e[(fits_e.model == PRIMARY_MODEL)
                  & (fits_e.axis == "mean_n_mut")]
    if prim.empty:
        lines.append("（无主读数行）")
    else:
        for _, r in prim.iterrows():
            verdict = (
                "斜率 CI 全正" if r.slope_ci_lo > 0 else
                "斜率 CI 全负" if r.slope_ci_hi < 0 else
                "CI 跨零（不显著）")
            lines.append(
                f"- **{r.arm}**：β={r.slope:+.4f} "
                f"[{r.slope_ci_lo:+.4f},{r.slope_ci_hi:+.4f}]，"
                f"ρ={r.spearman_rho:+.3f}（p={r.spearman_p:.3g}），"
                f"形态={r['shape']}——{verdict}（n={int(r.n_genomes)}，"
                f"{int(r.n_cells)} 格）")

    lines += [
        "",
        "## 5. 限制",
        "",
        "1. 格内基因组共享 train/test 结构，per-genome 观测非独立——"
        "推断用格内去均值 + 格内分层 bootstrap，不作独立样本 t 检验；",
        "2. `mean_seqdist` 与 `mean_n_mut` 在同一家族内近似共线"
        "（Spearman≈1），两轴同向不构成独立证据；",
        "3. family 折（era-unmatched）与三个 era-matched 臂的 era 结构不同，"
        "跨臂比较只作方向参照；",
        "4. rf/xgb 本地数字 pending canonical，聚合与确认以 logreg 为准；",
        "5. 本表为探索性——确认性判定只认 "
        "`results/prereg_confirm/` 的冻结计划 + 确认半结果。",
        "",
        "产物 sha256 sidecar 与 provenance 见本目录；未做 git commit。",
    ]
    return "\n".join(lines) + "\n"


def run_confirm(args) -> int:
    """B4-2: blind prereg confirmation on the held-out genome half."""
    if not PREREG_PLAN.is_file():
        raise SystemExit(
            f"prereg plan missing: {PREREG_PLAN} — write and freeze it "
            "before --mode confirm")
    plan_text = PREREG_PLAN.read_text()
    script_sha = sha256_file(Path(__file__).resolve())
    if script_sha not in plan_text:
        raise SystemExit(
            "prereg plan does not embed this script's sha256 — plan/code "
            "mismatch; refusing to confirm (fail-closed)")
    print(f"[confirm] plan OK, script sha256={script_sha[:16]}…", flush=True)

    m16 = load_script("amr_16_kmer", REPO / "scripts" / "16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts" / "20_embed_baseline.py")
    labels, _ = m16.split_module().load_labels(DEFAULT_LABELS)
    label_sha = sha256_file(DEFAULT_LABELS)
    inventory = pd.read_csv(DEFAULT_INVENTORY, dtype=str, keep_default_na=False)
    lookup, _ = m20.load_feature_lookup(DEFAULT_FEATURES)
    allele_labels = pd.read_csv(DEFAULT_ALLELE_LABELS)
    seqs = read_fasta(DEFAULT_FASTA)
    n_mut_tab, seqdist_tab = allele_novelty_tables(allele_labels, seqs)
    allele_by_genome = load_allele_by_genome(inventory)

    stored = load_stored_deltas()
    headline_checks = run_headline_gate(stored)
    models = tuple(args.models.split(",")) if args.models else (PRIMARY_MODEL,)
    # confirmation uses primary model only by default (gated criterion)
    frame, repro_gates = collect_per_genome(
        m16, m20, labels, inventory, lookup, n_mut_tab, seqdist_tab,
        allele_by_genome, models, SEEDS, label_sha, stored,
    )
    conf = frame[frame.half == 1].copy()
    print(f"[confirm] {len(conf)} genomes on confirmation half", flush=True)

    # frozen criteria (mirrored in plan; evaluated here)
    # primary axis = mean_n_mut; gated on logreg; CI_lo > 0 => PASS
    results = []
    for arm in sorted(conf.arm.unique()):
        for model in models:
            for axis in ("mean_n_mut", "mean_seqdist", "mean_oov_frac"):
                sub = conf[(conf.arm == arm) & (conf.model == model)]
                if sub.empty:
                    continue
                cell_ids = (sub.species + "|" + sub.drug).to_numpy()
                y = sub.rescue_contrib.to_numpy(float)
                x = sub[axis].to_numpy(float)
                fit = fit_line_row(arm, model, axis, "half1", x, y, cell_ids)
                if axis == "mean_n_mut" and model == PRIMARY_MODEL:
                    if not np.isfinite(fit["slope_ci_lo"]):
                        verdict = "INCONCLUSIVE"
                    elif fit["slope_ci_lo"] > 0:
                        verdict = "PASS"
                    elif fit["slope_ci_hi"] < 0:
                        verdict = "FAIL_OPPOSITE"
                    else:
                        verdict = "FAIL_INCONCLUSIVE"
                else:
                    verdict = "secondary_descriptive"
                fit["verdict"] = verdict
                fit["plan_sha256_embedded"] = True
                results.append(fit)

    res_df = pd.DataFrame(results)
    # arm-level confirm verdict: primary axis logreg
    arm_verdicts = []
    for arm in sorted(conf.arm.unique()):
        sub = res_df[(res_df.arm == arm) & (res_df.model == PRIMARY_MODEL)
                     & (res_df.axis == "mean_n_mut")]
        if sub.empty:
            arm_verdicts.append({"arm": arm, "verdict": "NO_DATA"})
            continue
        arm_verdicts.append({
            "arm": arm,
            "verdict": str(sub.iloc[0]["verdict"]),
            "slope": float(sub.iloc[0]["slope"]),
            "ci_lo": float(sub.iloc[0]["slope_ci_lo"]),
            "ci_hi": float(sub.iloc[0]["slope_ci_hi"]),
            "n_genomes": int(sub.iloc[0]["n_genomes"]),
        })

    # deviation list (even if zero): plan vs execution
    deviations = build_deviations(plan_text, res_df, arm_verdicts, args)

    OUT_CONFIRM_DIR.mkdir(parents=True, exist_ok=True)
    out_res = OUT_CONFIRM_DIR / "confirmation_fits.csv"
    out_arms = OUT_CONFIRM_DIR / "confirmation_arm_verdicts.csv"
    out_dev = OUT_CONFIRM_DIR / "deviations.md"
    out_conf_per = OUT_CONFIRM_DIR / "confirmation_per_genome.csv"
    out_prov = OUT_CONFIRM_DIR / "provenance.json"

    res_df.to_csv(out_res, index=False)
    pd.DataFrame(arm_verdicts).to_csv(out_arms, index=False)
    conf.to_csv(out_conf_per, index=False)
    out_dev.write_text(deviations)

    prov = provenance_block({
        "mode": "confirm",
        "prereg_plan": str(PREREG_PLAN.relative_to(REPO)),
        "prereg_plan_sha256": sha256_file(PREREG_PLAN),
        "script_sha256_at_confirm": script_sha,
        "plan_embeds_script_sha": True,
        "confirmation_half": 1,
        "headline_checks": headline_checks,
        "repro_gates_pass": sum(g["pass"] for g in repro_gates),
        "repro_gates_total": len(repro_gates),
        "n_confirmation_genomes": int(len(conf)),
        "arm_verdicts": arm_verdicts,
        "inputs_sha256": collect_inputs_hashed(),
    })
    out_prov.write_text(json.dumps(prov, indent=2, ensure_ascii=False) + "\n")

    md = build_confirm_report(res_df, arm_verdicts, headline_checks, repro_gates)
    out_md = OUT_CONFIRM_DIR / "confirmation_report.md"
    out_md.write_text(md)

    write_sidecars([out_res, out_arms, out_dev, out_conf_per, out_prov, out_md])
    print(f"[confirm] verdicts: "
          f"{ {v['arm']: v['verdict'] for v in arm_verdicts} }", flush=True)
    return 0


def build_deviations(
    plan_text: str, res_df: pd.DataFrame, arm_verdicts: list[dict],
    args,
) -> str:
    """Deviation list vs frozen plan — zero deviations still listed."""
    lines = [
        "# B4-2 揭盲偏差清单（对照冻结计划）",
        "",
        "计划文件：`results/prereg_confirm/prereg_rescue_confirm.md`"
        "（落盘后未改）。本清单在确认跑完成后生成，逐项对照计划条款；"
        "**哪怕零偏差也列出**。",
        "",
        "| # | 计划条款 | 执行实况 | 偏差 |",
        "|---|---|---|---|",
    ]
    checks = [
        ("分析代码哈希",
         "计划嵌入 script sha256；确认前校验通过",
         "确认前校验通过（plan 含当前 script sha256）",
         "**偏差①（已记录于计划修订1）**：计划初版锚点 "
         "`29b2adc8…33668` 在确认前因 headline 计数簿记 bug "
         "（family_ok_rows 误按 logreg 计 8、应为全模型 24）修订为当前哈希；"
         "只改 check_headlines 计数口径，未动假设/判据/排除/数据面；"
         "修订时确认半未被分析"),
        ("确认数据面",
         "half1 = sha256(genome_id)%2==1，三 era-matched 臂 OK 格",
         "确认半基因组数见 provenance n_confirmation_genomes",
         "无"),
        ("主模型",
         "logreg（canonical）；rf/xgb 标 pending canonical",
         "确认跑默认只跑 logreg（--models 可扩）",
         "无（与计划一致）" if PRIMARY_MODEL in (
             args.models.split(",") if args.models else MODELS)
         else "偏差：确认跑未含 logreg"),
        ("主判据",
         "mean_n_mut × logreg：格内去均值斜率 bootstrap CI_lo>0 → PASS",
         "confirmation_fits.csv verdict 列照此判定",
         "无"),
        ("排除规则",
         "status≠OK 格不入；novelty NaN 基因组按轴剔除；"
         "reportable/train-fragile 只标注不静默丢弃",
         "collect 只评 stored status=OK 格；NaN 轴在 fit 内 mask",
         "无"),
        ("不改既有数字",
         "embed_baseline/era_matched/multi_family_holdout/splits 只读",
         "全部输出落 results/rescue_dose_response/ 与 results/prereg_confirm/",
         "无"),
        ("非独立性标注",
         "确认半与 B/B2/B3 同格（cell-level non-independent），"
         "genome-level 为 resample 确认",
         "报告与 provenance 已标注",
         "无"),
    ]
    for i, (clause, planned, actual, dev) in enumerate(checks, 1):
        lines.append(f"| {i} | {clause}（{planned}） | {actual} | {dev} |")

    # machine-readable: any FAIL verdict is a result, not a deviation
    lines += [
        "",
        "## 判定结果（非偏差，附此备查）",
        "",
    ]
    for v in arm_verdicts:
        lines.append(
            f"- {v['arm']}: **{v['verdict']}** "
            f"(β={v.get('slope', float('nan')):+.4f}, "
            f"CI=[{v.get('ci_lo', float('nan')):+.4f},"
            f"{v.get('ci_hi', float('nan')):+.4f}], "
            f"n={v.get('n_genomes', '?')})")
    lines += [
        "",
        "偏差计数：见上表「偏差」列——"
        + ("**零偏差**" if all(d == "无" or d.startswith("无")
                              for *_, d in checks) else "存在偏差，逐条如实列出"),
        "",
    ]
    return "\n".join(lines) + "\n"


def build_confirm_report(
    res_df: pd.DataFrame, arm_verdicts: list[dict],
    headline_checks: list[dict], repro_gates: list[dict],
) -> str:
    lines = [
        "# B4-2 盲态预注册确认（2026-11-02，m4air 本地）",
        "",
        "> 计划先行、代码哈希冻结后才跑确认；本报告与计划的偏差清单见 "
        "`deviations.md`。确认数据面 = genome half1（resample 确认，"
        "**cell-level 与 B/B2/B3 非独立**，genome-level 未在 B/B2/B3 分析过）。",
        "",
        "## 0. fail-closed 自洽",
        "",
        "| check | expected | actual | pass |",
        "|---|---|---|---|",
    ]
    for c in headline_checks:
        lines.append(f"| {c['check']} | {c['expected']} | {c['actual']} | "
                     f"{'PASS' if c['pass'] else 'FAIL'} |")
    n_repro = sum(g["pass"] for g in repro_gates)
    n_logreg = sum(1 for g in repro_gates
                   if g["model"] == PRIMARY_MODEL and g["pass"])
    n_logreg_tot = sum(1 for g in repro_gates if g["model"] == PRIMARY_MODEL)
    lines += [
        "",
        f"复现闸：logreg {n_logreg}/{n_logreg_tot} PASS（硬门）；"
        f"全部 {n_repro}/{len(repro_gates)} PASS。",
        "",
        "## 1. 确认判据（冻结于计划）",
        "",
        "- 主轴：`mean_n_mut`；主模型：logreg；结局：格内去均值 "
        "`rescue_contrib` OLS 斜率；",
        f"- 推断：格内分层 bootstrap B={SLOPE_BOOT} 95% CI；",
        "- **PASS** = CI_lo > 0（新颖度越高、救援贡献越大）；",
        "- **FAIL_OPPOSITE** = CI_hi < 0；**FAIL_INCONCLUSIVE** = CI 跨零；",
        "- 次轴（mean_seqdist / mean_oov_frac）与 rf/xgb 只作描述，不进门。",
        "",
        "## 2. 臂级确认判定",
        "",
        "| arm | verdict | slope | CI | n |",
        "|---|---|---|---|---|",
    ]
    for v in arm_verdicts:
        lines.append(
            f"| {v['arm']} | **{v['verdict']}** | "
            f"{v.get('slope', float('nan')):+.4f} | "
            f"[{v.get('ci_lo', float('nan')):+.4f},"
            f"{v.get('ci_hi', float('nan')):+.4f}] | "
            f"{v.get('n_genomes', '?')} |")

    lines += [
        "",
        "## 3. 全拟合（含次轴，描述性）",
        "",
        "| arm | model | axis | n | slope | CI | shape | verdict |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for _, r in res_df.iterrows():
        lines.append(
            f"| {r.arm} | {r.model} | {r.axis} | {int(r.n_genomes)} | "
            f"{r.slope:+.4f} | [{r.slope_ci_lo:+.4f},{r.slope_ci_hi:+.4f}] | "
            f"{r['shape']} | {r.get('verdict', '')} |")

    n_pass = sum(1 for v in arm_verdicts if v["verdict"] == "PASS")
    n_arms = len(arm_verdicts)
    lines += [
        "",
        "## 4. 总判定",
        "",
        f"确认半上 {n_pass}/{n_arms} 个臂的主判据 PASS"
        f"（logreg × mean_n_mut × CI_lo>0）。",
        "",
        "解读约束：这是 **resample 确认**（同格、半基因组），"
        "cell-level 非独立于 B/B2/B3；PASS 只支持「新颖度→救援贡献」"
        "在同格内的剂量-反应方向可复现，不外推为跨实验独立复现。",
        "",
        "rf/xgb 本地数字 pending canonical；聚合与判定以 logreg 为准。",
        "",
        "产物 sha256 sidecar 与 provenance 见本目录；未做 git commit。",
    ]
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=("dose", "confirm", "self-check"),
                    default="dose")
    ap.add_argument("--models", default="",
                    help="comma list; default all for dose, logreg for confirm")
    ap.add_argument("--self-check", action="store_true",
                    help="run pure-logic self-check and exit")
    args = ap.parse_args(argv)
    if args.self_check or args.mode == "self-check":
        return self_check()
    if args.mode == "dose":
        return run_dose(args)
    if args.mode == "confirm":
        return run_confirm(args)
    raise SystemExit(f"unknown mode {args.mode}")


if __name__ == "__main__":
    raise SystemExit(main())
