#!/usr/bin/env python3
"""Genome-level baselines on immutable splits (one sample per genome/drug).

Default features are joint AMRFinder gene/point-mutation presence. Optional
pooled_kmer averages eligible bla protein 3-mer vectors within a genome; every
required protein must have a sequence. Neither mode assigns AST to single genes.
Evaluation is separate for each species and drug. Bootstrap units are genomes,
or clone groups when the split supplies them. Threshold 0.5 is diagnostic,
not a clinically validated operating point. Missing dependencies and stale
splits fail closed. Metrics do not certify G2 without clone evaluation.
"""

from __future__ import annotations

import argparse
import math
import json
import importlib.util
import os
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import read_fasta, sha256_file, arrays_sha256

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
EXACT_GROUPS = REPO / "data/processed/exact_sequence_groups_v1.csv"
EXACT_SEQUENCE_RUNTIME_AUDIT = {}
AMBIGUOUS_DATES = REPO / "data/processed/ambiguous_collection_dates_v1.csv"
TEMPORAL_DATE_RUNTIME_AUDIT = {}
DEFAULT_FASTA = REPO / "data" / "processed" / "gene_sequences.fa"
DEFAULT_OUT = REPO / "results" / "kmer_baseline" / "metrics.csv"

ALL_SPLITS = ("random", "genome_clonal", "family", "time")
MODEL_CHOICES = ("logreg", "rf", "xgb")
DEFAULT_SEEDS = (42, 43, 44)
K = 3
THRESHOLD = 0.5
N_BOOT = 10_000
BOOT_SEED = 42
CI_PCT = (2.5, 97.5)
ECE_BINS = 10
AA = "ACDEFGHIKLMNPQRSTVWY"
METRIC_NAMES = ("auroc", "auprc", "mcc", "ece")

# Seed/bootstrap accounting metadata appended after the historical metric
# columns (see COLUMN_ORDER below).
METRIC_META_COLUMNS = (
    "n_seeds", "seed_status",
    "auroc_n_seeds", "auprc_n_seeds", "mcc_n_seeds", "ece_n_seeds",
    "auroc_ci_n_boot_valid", "delta_ci_n_boot_valid",
)

# Canonical metrics.csv column order (this script is the schema owner; 20_embed_
# baseline reindexes to the same tuple so the presence and embedding CSVs
# concatenate column-for-column). Historical columns keep their original order;
# the seed/bootstrap accounting metadata is appended at the end.
COLUMN_ORDER = (
    "model", "n_train", "n_test", "threshold", "seeds", "n_boot",
    "auroc_mean", "auroc_std", "auprc_mean", "auprc_std",
    "mcc_mean", "mcc_std", "ece_mean", "ece_std",
    "auroc_ci_lo", "auroc_ci_hi", "delta_auroc_ref", "delta_ci_lo", "delta_ci_hi",
    "split", "species", "drug", "feature_mode",
    "n_train_R", "n_test_R", "n_test_S", "bootstrap_unit", "n_test_groups",
    "labels_sha256", "status",
) + METRIC_META_COLUMNS

_KMER_CACHE: dict[int, dict[str, int]] = {}


# ---------------------------------------------------------------- features

def kmer_vocab(k: int = K) -> dict[str, int]:
    """Deterministic vocabulary of all k-mers over the 20 standard residues."""
    if k not in _KMER_CACHE:
        vocab: dict[str, int] = {}
        alphabet = AA
        # iterative product keeps this dependency-free
        kmers = [""]
        for _ in range(k):
            kmers = [p + c for p in kmers for c in alphabet]
        for i, mer in enumerate(kmers):
            vocab[mer] = i
        _KMER_CACHE[k] = vocab
    return _KMER_CACHE[k]


def kmer_features(seq: str, k: int = K) -> np.ndarray:
    """Length-normalised k-mer counts (frequency); windows with non-AA skipped."""
    vocab = kmer_vocab(k)
    vec = np.zeros(len(vocab), dtype=np.float64)
    s = seq.upper()
    valid = 0
    for i in range(len(s) - k + 1):
        idx = vocab.get(s[i:i + k])
        if idx is not None:
            vec[idx] += 1.0
            valid += 1
    if valid:
        vec /= valid
    return vec


# ---------------------------------------------------------------- metrics

def _check_binary(y: np.ndarray) -> bool:
    return 0 < int(y.sum()) < len(y)


def auroc(y: np.ndarray, score: np.ndarray) -> float:
    """Mann-Whitney AUROC with average ranks for ties; NaN if single class."""
    y = np.asarray(y, dtype=np.int64)
    score = np.asarray(score, dtype=np.float64)
    n_pos, n_neg = int(y.sum()), int((1 - y).sum())
    if n_pos == 0 or n_neg == 0:
        return math.nan
    order = np.argsort(score, kind="mergesort")
    ranks_sorted = np.empty(len(score), dtype=np.float64)
    ss = score[order]
    i = 0
    while i < len(ss):
        j = i
        while j + 1 < len(ss) and ss[j + 1] == ss[i]:
            j += 1
        ranks_sorted[i:j + 1] = (i + j) / 2.0 + 1.0
        i = j + 1
    ranks = np.empty(len(score), dtype=np.float64)
    ranks[order] = ranks_sorted
    rank_pos = ranks[y == 1].sum()
    return float((rank_pos - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


def auprc(y: np.ndarray, score: np.ndarray) -> float:
    """Average precision (grouped thresholds, sklearn average_precision_score
    convention); NaN if no positives."""
    y = np.asarray(y, dtype=np.float64)
    score = np.asarray(score, dtype=np.float64)
    total_pos = y.sum()
    if total_pos == 0:
        return math.nan
    order = np.argsort(-score, kind="mergesort")
    ys, ss = y[order], score[order]
    ap, tp, prev_recall = 0.0, 0.0, 0.0
    i = 0
    while i < len(ss):
        j = i
        while j + 1 < len(ss) and ss[j + 1] == ss[i]:
            j += 1
        tp += ys[i:j + 1].sum()
        recall = tp / total_pos
        precision = tp / (j + 1)
        ap += (recall - prev_recall) * precision
        prev_recall = recall
        i = j + 1
    return float(ap)


def mcc(y: np.ndarray, score: np.ndarray, threshold: float = THRESHOLD) -> float:
    """Matthews correlation at `threshold` (0 when the denominator vanishes)."""
    y = np.asarray(y, dtype=np.int64)
    pred = (np.asarray(score, dtype=np.float64) >= threshold).astype(np.int64)
    tp = int(((pred == 1) & (y == 1)).sum())
    tn = int(((pred == 0) & (y == 0)).sum())
    fp = int(((pred == 1) & (y == 0)).sum())
    fn = int(((pred == 0) & (y == 1)).sum())
    denom = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    if denom == 0:
        return 0.0
    return float((tp * tn - fp * fn) / denom)


def ece(y: np.ndarray, score: np.ndarray, n_bins: int = ECE_BINS) -> float:
    """Expected calibration error, equal-width bins.

    Scores must be finite probabilities in [0, 1]; anything else (logits,
    clipped-elsewhere outputs, NaN) fails loudly instead of silently
    binning out-of-range mass.
    """
    y = np.asarray(y, dtype=np.float64)
    score = np.asarray(score, dtype=np.float64)
    if len(y) == 0:
        return math.nan
    if len(y) != len(score):
        raise ValueError("ece: y/score length mismatch")
    if np.any(~np.isfinite(score)) or np.any(score < 0.0) or np.any(score > 1.0):
        raise ValueError("ece: scores must be finite probabilities in [0, 1]")
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    total = 0.0
    for b in range(n_bins):
        lo, hi = edges[b], edges[b + 1]
        mask = (score >= lo) & (score < hi) if b < n_bins - 1 else (score >= lo) & (score <= hi)
        if mask.any():
            total += mask.mean() * abs(y[mask].mean() - score[mask].mean())
    return float(total)


def metric_fn(name: str, y, score, threshold: float = THRESHOLD) -> float:
    if name == "auroc":
        return auroc(y, score)
    if name == "auprc":
        return auprc(y, score)
    if name == "mcc":
        return mcc(y, score, threshold)
    if name == "ece":
        return ece(y, score)
    raise ValueError(f"unknown metric '{name}'")


# ---------------------------------------------------------------- bootstrap

# A resampling draw is a pure function of (n, groups, seed, n_boot), so the same
# cell re-bootstrapped for several arms / models / seeds-of-scoring reuses one
# pre-generated draw matrix instead of redrawing. Bounded by entry count *and*
# element count so a sweep over many distinct cells cannot grow memory quietly.
_DRAW_CACHE: dict[tuple, dict] = {}
_DRAW_CACHE_MAX = 4
_DRAW_CACHE_MAX_ELEMS = 8_000_000  # 4 bytes/elem -> 32 MB per cached matrix
_DRAW_CHUNK = 2048  # replicates per vectorized block (bounds the (b, n) set)


def resampler(n, groups=None):
    if groups is not None and len(groups) != n:
        raise ValueError("bootstrap group length mismatch")
    if groups is None or len(set(groups)) == n:
        return lambda rng: rng.integers(0, n, size=n)
    groups = np.asarray(groups)
    if len(groups) != n:
        raise ValueError("bootstrap group length mismatch")
    unique = np.unique(groups)
    members = [np.flatnonzero(groups == g) for g in unique]
    return lambda rng: np.concatenate([members[i] for i in rng.integers(0, len(unique), len(unique))])


def resample_indices(n, rng, groups=None):
    if groups is None:
        return rng.integers(0, n, size=n)
    groups = np.asarray(groups)
    if len(groups) != n:
        raise ValueError("bootstrap group length mismatch")
    unique = np.unique(groups)
    selected = rng.choice(unique, size=len(unique), replace=True)
    members = {g: np.flatnonzero(groups == g) for g in unique}
    return np.concatenate([members[g] for g in selected])


def _draw_plan(n, groups, seed, n_boot):
    """Cached replicate-index plan that replays ``resampler``'s exact stream.

    ungrouped: ``rng.integers(0, n, size=(B, n))`` draws row-major, which is the
    same sequence as B calls of ``size=n``. grouped: the B draws of
    ``rng.integers(0, G, size=G)`` are likewise one ``(B, G)`` block; members
    are expanded per chunk. Neither reorders nor skips a draw, so the paired
    bootstrap keeps its original resampling indices.
    """
    if groups is not None and len(groups) != n:
        raise ValueError("bootstrap group length mismatch")
    key = (n, None if groups is None else tuple(np.asarray(groups).tolist()),
           int(seed), int(n_boot))
    plan = _DRAW_CACHE.get(key)
    if plan is not None:
        return plan
    rng = np.random.default_rng(seed)
    iid = groups is None or len(set(groups)) == n
    if iid:
        idx = rng.integers(0, n, size=(n_boot, n)).astype(np.int32)
        plan = {"kind": "iid", "idx": idx}
        elems = idx.size
    else:
        groups = np.asarray(groups)
        if len(groups) != n:
            raise ValueError("bootstrap group length mismatch")
        unique = np.unique(groups)
        members = [np.flatnonzero(groups == g) for g in unique]
        sizes = np.array([len(m) for m in members], dtype=np.int64)
        sel = rng.integers(0, len(unique), size=(n_boot, len(unique)))
        plan = {"kind": "grouped", "sel": sel.astype(np.int32),
                "flat": np.concatenate(members),
                "offs": np.concatenate(([0], np.cumsum(sizes)[:-1])),
                "sizes": sizes}
        elems = sel.size
    if elems <= _DRAW_CACHE_MAX_ELEMS:
        if len(_DRAW_CACHE) >= _DRAW_CACHE_MAX:
            _DRAW_CACHE.pop(next(iter(_DRAW_CACHE)))
        _DRAW_CACHE[key] = plan
    return plan


def _draw_block(plan, start, stop, n):
    """Padded (b, width) replicate indices plus each row's real length."""
    if plan["kind"] == "iid":
        idx = plan["idx"][start:stop].astype(np.int64)
        return idx, np.full(len(idx), n, dtype=np.int64)
    sel = plan["sel"][start:stop]
    gsz = plan["sizes"][sel].ravel()
    rows = plan["sizes"][sel].sum(axis=1)
    total = int(rows.sum())
    block_start = np.repeat(np.cumsum(gsz) - gsz, gsz)
    base = np.repeat(plan["offs"][sel.ravel()], gsz)
    values = plan["flat"][base + (np.arange(total) - block_start)]
    idx = np.zeros((len(sel), int(rows.max())), dtype=np.int64)
    row_start = np.repeat(np.cumsum(rows) - rows, rows)
    idx[np.repeat(np.arange(len(sel)), rows), np.arange(total) - row_start] = values
    return idx, rows


def _auroc_rows(y_mat, score_mat, n_real):
    """Row-wise AUROC with ``auroc``'s average-rank tie convention.

    Padding rows are filled with score=-inf and y=0: they form one tie block
    ahead of every finite real score, shifting every real rank by the pad
    width, which is removed again before the Mann-Whitney sum.
    """
    b, n = score_mat.shape
    order = np.argsort(score_mat, axis=1, kind="mergesort")
    ss = np.take_along_axis(score_mat, order, axis=1)
    new = np.empty(ss.shape, dtype=bool)
    new[:, 0] = True
    np.not_equal(ss[:, 1:], ss[:, :-1], out=new[:, 1:])
    ar = np.arange(n)
    start = np.maximum.accumulate(np.where(new, ar, 0), axis=1)
    # end of each tie group = (next group start) - 1, i.e. a strict suffix min
    rev = np.where(new[:, ::-1], ar[::-1], n)
    shifted = np.empty_like(rev)
    shifted[:, 0] = n
    shifted[:, 1:] = np.minimum.accumulate(rev[:, :-1], axis=1)
    end = shifted[:, ::-1] - 1
    avg = (start + end) / 2.0 + 1.0
    ranks = np.empty_like(avg)
    np.put_along_axis(ranks, order, avg, axis=1)
    n_pos = y_mat.sum(axis=1)
    n_neg = (1 - y_mat).sum(axis=1) - (n - n_real)  # padding rows count as y=0
    rank_pos = np.where(
        y_mat == 1, ranks - (n - n_real)[:, None], 0.0
    ).sum(axis=1)
    out = np.full(b, np.nan, dtype=np.float64)
    np.divide(rank_pos - n_pos * (n_pos + 1) / 2.0, n_pos * n_neg,
              out=out, where=(n_pos > 0) & (n_neg > 0))
    return out


def _bootstrap_auroc(y, scores, n_boot, seed, groups):
    """Finite AUROC replicates for ``scores`` (one array -> CI, two -> paired).

    Replaces the B-call ``metric_fn`` loop for the one metric that dominates the
    tables' bootstrap cost; other metrics keep the scalar path.
    """
    plan = _draw_plan(len(y), groups, seed, n_boot)
    n = len(y)
    out = []
    for start in range(0, max(int(n_boot), 1), _DRAW_CHUNK):
        stop = min(start + _DRAW_CHUNK, int(n_boot))
        if stop <= start:
            break
        idx, n_real = _draw_block(plan, start, stop, n)
        valid = np.arange(idx.shape[1])[None, :] < n_real[:, None]
        y_mat = y[idx]
        y_mat[~valid] = 0
        cols = []
        for s in scores:
            mat = np.asarray(s, dtype=np.float64)[idx]
            mat[~valid] = -np.inf
            cols.append(_auroc_rows(y_mat, mat, n_real))
        if len(cols) == 1:
            out.append(cols[0])
        else:
            out.append(cols[0] - cols[1])
    if not out:
        return np.empty(0, dtype=np.float64)
    vals = np.concatenate(out)
    return vals[np.isfinite(vals)]


def _auroc_fast_path(metric, y, scores):
    """True when the scalar loop can be replaced without changing a number."""
    if metric != "auroc" or y.ndim != 1:
        return False
    return all(np.isfinite(np.asarray(s)).all() for s in scores)


def _insufficient_resampling_units(n, groups, info):
    if groups is not None and len(groups) != n:
        raise ValueError("bootstrap group length mismatch")
    units = n if groups is None else len(set(groups))
    if units < 2:
        if info is not None:
            info.update(n_boot_valid=0, n_resampling_units=units,
                        bootstrap_status="INSUFFICIENT_RESAMPLING_UNITS")
        return True
    return False


def bootstrap_ci(y, score, metric, n_boot=N_BOOT, seed=BOOT_SEED,
                 threshold=THRESHOLD, groups=None, info: dict | None = None):
    """Percentile CI from ``n_boot`` replicates.

    Non-finite replicates (single-class draws etc.) are dropped; when ``info``
    is a dict it receives ``n_boot_valid`` — the effective replicate count —
    so the CI is never presented as a full-B estimate while it silently rests
    on fewer draws.
    """
    y, score = np.asarray(y), np.asarray(score)
    if _insufficient_resampling_units(len(y), groups, info):
        return math.nan, math.nan
    if len(y) == 0 or not np.isfinite(metric_fn(metric, y, score, threshold)):
        if info is not None:
            info["n_boot_valid"] = 0
        return math.nan, math.nan
    if _auroc_fast_path(metric, y, (score,)):
        vals = _bootstrap_auroc(y, (score,), n_boot, seed, groups)
        if info is not None:
            info["n_boot_valid"] = len(vals)
        if len(vals) == 0:
            return math.nan, math.nan
        return tuple(float(x) for x in np.percentile(vals, CI_PCT))
    rng = np.random.default_rng(seed)
    vals = []
    draw = resampler(len(y), groups)
    for _ in range(n_boot):
        idx = draw(rng)
        val = metric_fn(metric, y[idx], score[idx], threshold)
        if np.isfinite(val):
            vals.append(val)
    if info is not None:
        info["n_boot_valid"] = len(vals)
    if not vals:
        return math.nan, math.nan
    return tuple(float(x) for x in np.percentile(vals, CI_PCT))


def paired_bootstrap_delta(y, score_a, score_b, metric="auroc", n_boot=N_BOOT,
                           seed=BOOT_SEED, threshold=THRESHOLD, groups=None,
                           info: dict | None = None):
    """Paired Δ + percentile CI; ``info['n_boot_valid']`` records effective reps."""
    y, score_a, score_b = map(np.asarray, (y, score_a, score_b))
    point = metric_fn(metric, y, score_a, threshold) - metric_fn(metric, y, score_b, threshold)
    if _insufficient_resampling_units(len(y), groups, info):
        return point, math.nan, math.nan
    if len(y) == 0 or not np.isfinite(point):
        if info is not None:
            info["n_boot_valid"] = 0
        return point, math.nan, math.nan
    if _auroc_fast_path(metric, y, (score_a, score_b)):
        vals = _bootstrap_auroc(y, (score_a, score_b), n_boot, seed, groups)
        if info is not None:
            info["n_boot_valid"] = len(vals)
        if len(vals) == 0:
            return point, math.nan, math.nan
        lo, hi = np.percentile(vals, CI_PCT)
        return float(point), float(lo), float(hi)
    rng = np.random.default_rng(seed)
    vals = []
    draw = resampler(len(y), groups)
    for _ in range(n_boot):
        idx = draw(rng)
        val = metric_fn(metric, y[idx], score_a[idx], threshold) - metric_fn(metric, y[idx], score_b[idx], threshold)
        if np.isfinite(val):
            vals.append(val)
    if info is not None:
        info["n_boot_valid"] = len(vals)
    if not vals:
        return point, math.nan, math.nan
    lo, hi = np.percentile(vals, CI_PCT)
    return float(point), float(lo), float(hi)


# ---------------------------------------------------------------- models

# logreg solver口径. Method of record (every main table) = lbfgs. The H3
# deployment-replay lane pins ``AMR_LOGREG_SOLVER`` to a liblinear variant:
# lbfgs' iterate depends on the BLAS reduction order, so the same data can land
# in a different basin on ARM (Accelerate) vs x86 (OpenBLAS).
#
# ``liblinear`` / ``liblinear_dual`` reproduce bitwise *within* a host (repeat
# runs, and the replay's two fitting paths) but not across hosts: on the real
# H3 cells the fitted coefficients differ by ~1e-15 relative on ARM vs x86 for
# both the primal (TRON) and the dual (coordinate descent) variant, and the
# dense-arm scoring matmul (1152-d ``dgemv``) by itself already moves the
# probabilities by ~1 ULP. Both residuals are ~9 orders below the replay's 1e-6
# arm gate; see logs/h3_liblinear_20261108/tools/solver_probe.py.
#
# ``dual`` is not a synonym for "bitwise": it exists so a lane that needs the
# dual (coordinate-descent) path can pin it explicitly. Solvers are read at fit
# time, so the override only affects the process that opts in.
LOGREG_SOLVER_ENV = "AMR_LOGREG_SOLVER"
LOGREG_MAX_ITER = {"lbfgs": 2000, "liblinear": 5000, "liblinear_dual": 5000}
LIBLINEAR_SOLVERS = ("liblinear", "liblinear_dual")


def logreg_solver() -> str:
    """Effective logreg solver (of-record ``lbfgs`` unless explicitly pinned)."""
    solver = os.environ.get(LOGREG_SOLVER_ENV, "lbfgs").strip().lower() or "lbfgs"
    if solver not in LOGREG_MAX_ITER:
        raise SystemExit(f"unknown {LOGREG_SOLVER_ENV}={solver!r}; "
                         f"expected one of {sorted(LOGREG_MAX_ITER)}")
    return solver


def fit_input(model: str, X):
    """Training matrix as the requested solver accepts it.

    liblinear (both the primal and the dual variant) refuses sparse matrices
    with 64-bit indices, which scipy's hstack/csr construction produces here;
    re-indexing to int32 preserves every value. The of-record lbfgs path and
    the other models keep the untouched matrix.
    """
    if model != "logreg" or logreg_solver() not in LIBLINEAR_SOLVERS:
        return X
    if not (hasattr(X, "indices") and hasattr(X, "indptr")):
        return X
    if X.indices.dtype == np.int32 and X.indptr.dtype == np.int32:
        return X
    out = X.tocsr(copy=True)
    out.indices = out.indices.astype(np.int32)
    out.indptr = out.indptr.astype(np.int32)
    return out


def get_model(name: str, seed: int):
    """Model factory; sklearn/xgboost imported lazily (CI installs neither)."""
    if name == "logreg":
        from sklearn.linear_model import LogisticRegression

        solver = logreg_solver()
        kwargs = {"max_iter": LOGREG_MAX_ITER[solver], "random_state": seed}
        if solver in LIBLINEAR_SOLVERS:
            kwargs["solver"] = "liblinear"
            if solver == "liblinear_dual":
                kwargs["dual"] = True
        return LogisticRegression(**kwargs)
    if name == "rf":
        from sklearn.ensemble import RandomForestClassifier

        return RandomForestClassifier(n_estimators=200, random_state=seed, n_jobs=-1)
    if name == "xgb":
        try:
            from xgboost import XGBClassifier
        except ImportError as exc:  # pragma: no cover - env without xgboost
            raise ImportError(
                "xgboost not installed (pip install xgboost); drop 'xgb' from --models"
            ) from exc
        return XGBClassifier(
            n_estimators=200, random_state=seed, n_jobs=-1,
            objective="binary:logistic", eval_metric="logloss", tree_method="hist",
        )
    raise ValueError(f"unknown model '{name}'")


def _seed_scores(model: str, X_tr, y_tr, X_te, seeds: tuple[int, ...]) -> list[np.ndarray] | None:
    """One predict_proba column per seed; None when the model cannot be fit."""
    scores: list[np.ndarray] = []
    for seed in seeds:
        try:
            clf = get_model(model, seed)
            clf.fit(fit_input(model, X_tr), y_tr)
            scores.append(clf.predict_proba(X_te)[:, 1].astype(np.float64))
        except ImportError:
            raise
        except Exception as exc:
            raise RuntimeError(f"{model} seed={seed} failed") from exc
    return scores


SEED_STATUS_OK = "OK"
SEED_STATUS_PARTIAL = "PARTIAL_FINITE_SEEDS"
SEED_STATUS_NONE = "NO_FINITE_SEEDS"


def seed_metric_stats(values, n_requested: int) -> dict:
    """Mean/std over the finite seed metrics without faking a full-seed result.

    A finite subset never poses as the full seed set: ``seed_status`` says
    whether every requested seed contributed, and ``n_seeds_finite`` is the
    real count behind the mean. With fewer than 2 finite values there is no
    spread to report, so std is NaN (never 0.0 — one seed is not "no variance").
    """
    vals = [float(v) for v in values]
    finite = [v for v in vals if np.isfinite(v)]
    n = len(finite)
    if n == 0:
        return {"mean": math.nan, "std": math.nan,
                "n_seeds_finite": 0, "seed_status": SEED_STATUS_NONE}
    mean = float(np.mean(finite))
    std = float(np.std(finite, ddof=1)) if n >= 2 else math.nan
    status = SEED_STATUS_OK if n == n_requested else SEED_STATUS_PARTIAL
    return {"mean": mean, "std": std, "n_seeds_finite": n, "seed_status": status}


def evaluate_cell(
    X_train: np.ndarray,
    y_train: np.ndarray,
    X_test: np.ndarray,
    y_test: np.ndarray,
    models: tuple[str, ...],
    seeds: tuple[int, ...],
    threshold: float = THRESHOLD,
    n_boot: int = N_BOOT,
    reference: str = "logreg",
    groups=None,
) -> list[dict]:
    """Train every model on the same cell; one metrics row per model.

    CI rows are computed on the per-molecule mean of the seed scores; the
    delta CI compares that mean against the reference model's mean on the
    exact same test rows (paired). Per-metric mean/std only ever summarise
    the finite seed values, and ``seed_status`` / ``<metric>_n_seeds`` make a
    partial finite subset visible instead of letting it pose as the full
    3-seed result; ``*_n_boot_valid`` records the effective bootstrap
    replicates behind each CI.
    """
    scores_by_model: dict[str, list[np.ndarray]] = {}
    for model in models:
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("always")
                scores = _seed_scores(model, X_train, y_train, X_test, seeds)
        except ImportError:
            raise
        if scores is None:
            scores_by_model[model] = []
        else:
            scores_by_model[model] = scores

    ref_mean = None
    if reference in scores_by_model and scores_by_model[reference]:
        ref_mean = np.mean(np.stack(scores_by_model[reference]), axis=0)

    rows = []
    for model in models:
        if model not in scores_by_model:  # dependency missing; warned above
            continue
        per_seed = scores_by_model[model]
        row = {
            "model": model,
            "n_train": int(len(y_train)),
            "n_test": int(len(y_test)),
            "threshold": threshold,
            "seeds": ",".join(str(s) for s in seeds),
            "n_seeds": len(seeds),
            "n_boot": n_boot,
        }
        if not per_seed:
            for m in METRIC_NAMES:
                row[f"{m}_mean"] = math.nan
                row[f"{m}_std"] = math.nan
                row[f"{m}_n_seeds"] = 0
            row["seed_status"] = SEED_STATUS_NONE
            row["auroc_ci_lo"] = row["auroc_ci_hi"] = math.nan
            row["auroc_ci_n_boot_valid"] = 0
            row["delta_auroc_ref"] = row["delta_ci_lo"] = row["delta_ci_hi"] = math.nan
            row["delta_ci_n_boot_valid"] = 0
            rows.append(row)
            continue

        statuses = []
        for m in METRIC_NAMES:
            vals = [metric_fn(m, y_test, s, threshold) for s in per_seed]
            st = seed_metric_stats(vals, len(seeds))
            row[f"{m}_mean"] = st["mean"]
            row[f"{m}_std"] = st["std"]
            row[f"{m}_n_seeds"] = st["n_seeds_finite"]
            statuses.append(st["seed_status"])
        if all(s == SEED_STATUS_OK for s in statuses):
            row["seed_status"] = SEED_STATUS_OK
        elif all(s == SEED_STATUS_NONE for s in statuses):
            row["seed_status"] = SEED_STATUS_NONE
        else:
            row["seed_status"] = SEED_STATUS_PARTIAL

        mean_score = np.mean(np.stack(per_seed), axis=0)
        boot_info: dict = {}
        row["auroc_ci_lo"], row["auroc_ci_hi"] = bootstrap_ci(
            y_test, mean_score, "auroc", n_boot=n_boot, seed=BOOT_SEED,
            threshold=threshold, groups=groups, info=boot_info,
        )
        row["auroc_ci_n_boot_valid"] = boot_info.get("n_boot_valid", 0)
        if model != reference and ref_mean is not None:
            delta_info: dict = {}
            point, lo, hi = paired_bootstrap_delta(
                y_test, mean_score, ref_mean, "auroc", n_boot=n_boot,
                seed=BOOT_SEED, threshold=threshold, groups=groups,
                info=delta_info,
            )
            row["delta_auroc_ref"] = point
            row["delta_ci_lo"], row["delta_ci_hi"] = lo, hi
            row["delta_ci_n_boot_valid"] = delta_info.get("n_boot_valid", 0)
        else:
            row["delta_auroc_ref"] = row["delta_ci_lo"] = row["delta_ci_hi"] = math.nan
            row["delta_ci_n_boot_valid"] = 0
        rows.append(row)
    return rows


# ---------------------------------------------------------------- pipeline


def split_module():
    spec = importlib.util.spec_from_file_location("amr_splits", REPO / "scripts/15_make_splits.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def enforce_exact_sequence_split(data, labels, *, allow_legacy_exact=False):
    """Reject known exact duplicates in active training/evaluation by default.

    Explicit legacy replay is available for matched before/after audits only.
    It does not certify a legacy split as repaired. Synthetic/unrelated datasets
    outside this registry are unaffected; partial coverage of this cohort fails.
    """
    if not EXACT_GROUPS.exists():
        # A checked-in production registry must not silently disappear.
        if set(labels.genome_id) & {"562.20499", "562.42762", "573.15217", "574.26"}:
            raise ValueError("exact sequence registry missing for audited cohort")
        return {"status": "OUTSIDE_REGISTERED_COHORT"}
    meta = json.loads(EXACT_GROUPS.with_suffix(".json").read_text())
    if sha256_file(EXACT_GROUPS) != meta["groups_sha256"]:
        raise ValueError("exact sequence registry SHA mismatch")
    registry = pd.read_csv(EXACT_GROUPS, dtype=str, keep_default_na=False)
    if registry.genome_id.duplicated().any() or registry.canonical_sha256.eq("").any():
        raise ValueError("invalid exact sequence registry")
    lookup = registry.set_index("genome_id").canonical_sha256
    if not set(labels.genome_id) & set(lookup.index):
        return {"status": "OUTSIDE_REGISTERED_COHORT"}
    if set(labels.genome_id) - set(lookup.index):
        raise ValueError("partial exact sequence registry coverage; fingerprint new genomes first")
    exact = labels.genome_id.map(lookup).to_numpy()
    if "exact_group_ids" in data and not np.array_equal(exact, data["exact_group_ids"]):
        raise ValueError("split exact sequence IDs differ from verified registry")
    repeated = []
    for side in ("train_idx", "test_idx"):
        frame = labels.iloc[data[side]].assign(exact=exact[data[side]])
        if frame.groupby("exact").genome_id.nunique().gt(1).any():
            repeated.append(side)
    overlap = set(exact[data["train_idx"]]) & set(exact[data["test_idx"]])
    audit = {"status": "EXACT_SEQUENCE_CLEAN", "registry_sha256": meta["groups_sha256"],
             "n_covered_genomes": int(labels.genome_id.nunique()),
             "n_cross_groups": len(overlap), "repeated_sides": repeated}
    if repeated or overlap:
        detail = f"cross_groups={len(overlap)}, repeated_sides={repeated}"
        if allow_legacy_exact or os.environ.get("AMR_ALLOW_LEGACY_EXACT_SPLITS") == "1":
            warnings.warn("LEGACY_EXACT_REPLAY_ONLY: " + detail, RuntimeWarning, stacklevel=2)
            audit["status"] = "LEGACY_EXACT_REPLAY_ONLY"
        else:
            raise ValueError("known exact sequence duplicates in legacy split (" + detail + "); "
                             "use repaired splits from experiments/exact_sequence_repair.py; "
                             "AMR_ALLOW_LEGACY_EXACT_SPLITS=1 is historical replay only")
    return audit


def enforce_temporal_date_split(path, data, labels, contract, *, allow_legacy_date=False):
    """Known ambiguous collection dates cannot remain active in temporal analyses."""
    scope = str(path) + " " + str(contract.get("split", "")) + " " + str(contract.get("purpose", ""))
    temporal = Path(path).stem == "time" or any(
        marker in scope for marker in ("_time", "early_warning", "era_matched", "era_double"))
    if not temporal:
        return {"status": "NOT_TEMPORAL"}
    if not AMBIGUOUS_DATES.exists():
        if "573.14804" in set(labels.genome_id):
            raise ValueError("ambiguous collection-date registry missing for audited cohort")
        return {"status": "OUTSIDE_REGISTERED_COHORT"}
    meta = json.loads(AMBIGUOUS_DATES.with_suffix(".json").read_text())
    if sha256_file(AMBIGUOUS_DATES) != meta["registry_sha256"]:
        raise ValueError("ambiguous collection-date registry SHA mismatch")
    registry = pd.read_csv(AMBIGUOUS_DATES, dtype=str, keep_default_na=False)
    if registry.genome_id.duplicated().any() or len(registry) != meta["n_genomes"]:
        raise ValueError("invalid ambiguous collection-date registry")
    active = labels.iloc[np.concatenate([data["train_idx"], data["test_idx"]])]
    affected = sorted(set(active.genome_id) & set(registry.genome_id))
    audit = {"status": "KNOWN_AMBIGUOUS_DATES_EXCLUDED", "n_affected_active_genomes": len(affected),
             "registry_sha256": meta["registry_sha256"]}
    if affected:
        if allow_legacy_date or os.environ.get("AMR_ALLOW_LEGACY_DATE_SPLITS") == "1":
            warnings.warn(f"LEGACY_DATE_REPLAY_ONLY: {len(affected)} ambiguous-date genomes active",
                          RuntimeWarning, stacklevel=2)
            audit["status"] = "LEGACY_DATE_REPLAY_ONLY"
        else:
            raise ValueError(f"{len(affected)} known ambiguous collection-date genomes active in "
                             "temporal split; use experiments/date_sequence_repair.py outputs; "
                             "AMR_ALLOW_LEGACY_DATE_SPLITS=1 is historical replay only")
    return audit


def verified_split(path, labels, label_sha, *, allow_legacy_exact=False, allow_legacy_date=False):
    with np.load(path, allow_pickle=False) as saved:
        data = {k: saved[k].copy() for k in saved.files}
    if str(data.get("labels_sha256", "")) != label_sha:
        raise ValueError("labels SHA256 does not match frozen split")
    contract = json.loads(path.with_suffix(".json").read_text())
    if contract.get("schema_version") != 2 or contract.get("labels_sha256") != label_sha:
        raise ValueError("unsupported or stale split contract")
    if contract.get("arrays_sha256") != arrays_sha256(data):
        raise ValueError("frozen split arrays checksum mismatch")
    split_module().validate_arrays(labels, data)
    audit = enforce_exact_sequence_split(data, labels, allow_legacy_exact=allow_legacy_exact)
    EXACT_SEQUENCE_RUNTIME_AUDIT[str(Path(path).resolve())] = audit
    TEMPORAL_DATE_RUNTIME_AUDIT[str(Path(path).resolve())] = enforce_temporal_date_split(
        path, data, labels, contract, allow_legacy_date=allow_legacy_date)
    return data, contract


def feature_records(inventory):
    records = {}
    for r in inventory.to_dict("records"):
        if str(r["feature_eligible"]).lower() != "true":
            continue
        records.setdefault(r["genome_id"], {})[r["call_kind"] + ":" + r["gene_symbol"]] = 1.0
    return records


def pooled_features(genome_ids, inventory, fasta, k=K):
    sequences = read_fasta(fasta)
    inv = inventory[inventory.call_kind.eq("bla_protein") &
                    inventory.feature_eligible.astype(str).str.lower().eq("true")]
    by_genome = inv.groupby("genome_id").sequence_id.agg(list).to_dict()
    matrix = np.zeros((len(genome_ids), len(kmer_vocab(k)) + 1))
    cache = {}
    for i, genome in enumerate(genome_ids):
        ids = by_genome.get(genome, [])
        for sid in ids:
            if sid not in sequences:
                raise ValueError(f"missing observed protein sequence: {sid}; do not substitute a nearest allele")
            if set(sequences[sid]) - set(AA):
                raise ValueError(f"noncanonical or incomplete protein: {sid}")
            if sid not in cache:
                cache[sid] = kmer_features(sequences[sid], k)
            matrix[i, :-1] += cache[sid]
        if ids:
            matrix[i, :-1] /= len(ids)
        matrix[i, -1] = len(ids)
    return matrix


def order_columns(frame: pd.DataFrame) -> pd.DataFrame:
    """Reindex to COLUMN_ORDER; unknown columns are schema drift, abort.

    Shared with 20_embed_baseline (its ``order_columns`` guards the same tuple):
    presence and embedding metrics.csv stay column-for-column concatenatable.
    """
    unknown = set(frame.columns) - set(COLUMN_ORDER)
    if unknown:
        raise ValueError(f"metrics rows carry columns outside the 16 schema: {sorted(unknown)}")
    return frame.reindex(columns=list(COLUMN_ORDER))


def run_pipeline(labels, splits_dir, inventory, drugs, splits, models, seeds,
                 threshold, n_boot, reference, label_sha, feature_mode="presence",
                 fasta_path=None, k=K):
    from sklearn.feature_extraction import DictVectorizer

    records = feature_records(inventory)
    rows = []
    for split in splits:
        sp, contract = verified_split(splits_dir / (split + ".npz"), labels, label_sha)
        for species in sorted(labels.species.unique()):
            for drug in drugs:
                cells = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
                tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
                te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
                y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
                y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
                summary = {"split": split, "species": species, "drug": drug,
                           "feature_mode": feature_mode, "n_train": len(tr), "n_test": len(te),
                           "n_train_R": int(y_tr.sum()), "n_test_R": int(y_te.sum()),
                           "n_test_S": int(len(te) - y_te.sum()),
                           "bootstrap_unit": contract["group_key"],
                           "n_test_groups": len(set(sp["group_ids"][te])),
                           "labels_sha256": label_sha}
                if len(tr) == 0 or len(te) == 0 or len(set(y_tr)) < 2:
                    for model in models:
                        rows.append({**summary, "model": model, "status": "UNAVAILABLE_CLASS_COUNTS"})
                    continue
                genomes = labels.iloc[np.concatenate([tr, te])].genome_id.tolist()
                if feature_mode == "presence":
                    vectorizer = DictVectorizer(sparse=True)
                    X_tr = vectorizer.fit_transform([records.get(g, {}) for g in genomes[:len(tr)]])
                    X_te = vectorizer.transform([records.get(g, {}) for g in genomes[len(tr):]])
                    if X_tr.shape[1] == 0:
                        raise ValueError("no training features in this cell")
                else:
                    if fasta_path is None:
                        raise ValueError("pooled_kmer requires --fasta")
                    matrix = pooled_features(genomes, inventory, fasta_path, k)
                    X_tr, X_te = matrix[:len(tr)], matrix[len(tr):]
                for row in evaluate_cell(X_tr, y_tr, X_te, y_te, models, seeds,
                                         threshold, n_boot, reference, groups=sp["group_ids"][te]):
                    rows.append({**row, **summary, "status": "OK" if len(set(y_te)) == 2 else "SINGLE_CLASS_TEST"})
    return order_columns(pd.DataFrame(rows))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--inventory", type=Path, default=REPO / "data/processed/audit_v3/gene_inventory.csv")
    ap.add_argument("--feature-mode", choices=("presence", "pooled_kmer"), default="presence")
    ap.add_argument("--fasta", type=Path)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--drugs")
    ap.add_argument("--splits", default=",".join(ALL_SPLITS))
    ap.add_argument("--models", default="logreg,rf")
    ap.add_argument("--seeds", default="42,43,44")
    ap.add_argument("--threshold", type=float, default=THRESHOLD)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--reference", default="logreg")
    ap.add_argument("--k", type=int, default=K)
    args = ap.parse_args(argv)
    labels, _ = split_module().load_labels(args.labels)
    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    models = tuple(args.models.split(","))
    if set(models) - set(MODEL_CHOICES):
        raise ValueError("unknown model")
    if args.n_boot < 1 or not 0 <= args.threshold <= 1:
        raise ValueError("invalid bootstrap count or threshold")
    # Validate every requested split before any expensive training.
    for name in args.splits.split(","):
        verified_split(args.splits_dir / (name + ".npz"), labels, sha256_file(args.labels))
    out = run_pipeline(labels, args.splits_dir, inventory,
                       args.drugs.split(",") if args.drugs else sorted(labels.drug.unique()),
                       args.splits.split(","), models, tuple(map(int, args.seeds.split(","))),
                       args.threshold, args.n_boot, args.reference, sha256_file(args.labels),
                       args.feature_mode, args.fasta, args.k)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, index=False)
    provenance = {"labels_sha256": sha256_file(args.labels), "inventory_sha256": sha256_file(args.inventory),
                  "fasta_sha256": sha256_file(args.fasta) if args.fasta else None,
                  "sample_unit": "genome_id x drug", "feature_mode": args.feature_mode,
                  "threshold": args.threshold, "threshold_role": "diagnostic, not clinical",
                  "G2": "NOT_EVALUATED", "n_boot": args.n_boot, "seeds": args.seeds,
                  "exact_sequence_audit": dict(EXACT_SEQUENCE_RUNTIME_AUDIT)}
    args.out.with_suffix(".json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(f"wrote {len(out)} species/drug/model cells to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
