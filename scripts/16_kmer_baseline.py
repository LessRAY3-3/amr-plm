#!/usr/bin/env python3
"""Stage 4 step 3: k-mer baseline train/eval over the four frozen splits.

Inputs:
  data/processed/labels_gene_drug.csv        (scripts/14_build_labels.py)
  data/processed/splits/{split}.npz          (scripts/15_make_splits.py)
  gene FASTA, headers = gene_seq_id          (per-gene protein sequences)

Model: 3-mer amino-acid count frequencies (20^3 = 8000 dims; windows with
non-standard residues are skipped) -> one of LogisticRegression / RandomForest
/ XGBoost per seed. Task per (split, drug): binary R vs non-R (y = 1 iff
sir == "R"; I counts as non-resistant).

Metrics per (split, drug, model), all implemented in numpy:
  AUROC, AUPRC (grouped average precision), MCC@threshold (default 0.5),
  ECE (10 equal-width bins), 3-seed mean +- std (sample std, ddof=1), plus a
  paired bootstrap 95% CI (B default 10,000 per project statistics rules,
  fresh Generator(seed=42) per call -- QSAR experiments/paired_bootstrap.py
  conventions, trimmed to a single-model CI + model-vs-reference delta CI on
  the seed-mean test scores). Degenerate cells (single-class test labels or
  unlearnable train) are written with NaN metrics, never silently dropped.

Output: one csv row per (split, drug, model) with
  auroc/auprc/mcc/ece mean+-std, auroc_ci_lo/hi, delta_auroc_vs_<ref>
  (+ paired CI) where ref defaults to logreg.

Usage (repo root):
  .venv/bin/python scripts/16_kmer_baseline.py
  .venv/bin/python scripts/16_kmer_baseline.py --models logreg,rf --n-boot 10000
"""

from __future__ import annotations

import argparse
import math
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data" / "processed" / "labels_gene_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data" / "processed" / "splits"
DEFAULT_FASTA = REPO / "data" / "processed" / "gene_sequences.fa"
DEFAULT_OUT = REPO / "results" / "kmer_baseline_metrics.csv"

ALL_SPLITS = ("random", "mmseqs2_40", "family", "time")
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


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name, chunks = None, []
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name, chunks = line[1:].split()[0], []
            elif name is not None:
                chunks.append(line)
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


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
    """Expected calibration error, equal-width bins."""
    y = np.asarray(y, dtype=np.float64)
    score = np.asarray(score, dtype=np.float64)
    if len(y) == 0:
        return math.nan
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

def bootstrap_ci(
    y: np.ndarray,
    score: np.ndarray,
    metric: str,
    n_boot: int = N_BOOT,
    seed: int = BOOT_SEED,
    threshold: float = THRESHOLD,
) -> tuple[float, float]:
    """Percentile 95% CI of `metric` by resampling test rows (nan dropped).

    Fresh Generator(seed) per call, chunked index draws (QSAR paired_bootstrap
    style) so the result is order-independent and memory stays bounded.
    """
    y = np.asarray(y)
    score = np.asarray(score)
    n = len(y)
    if n == 0 or math.isnan(metric_fn(metric, y, score, threshold)):
        return math.nan, math.nan
    rng = np.random.default_rng(seed)
    vals = np.empty(n_boot, dtype=np.float64)
    chunk = 500
    pos = 0
    while pos < n_boot:
        b = min(chunk, n_boot - pos)
        idx = rng.integers(0, n, size=(b, n))
        for r in range(b):
            vals[pos + r] = metric_fn(metric, y[idx[r]], score[idx[r]], threshold)
        pos += b
    vals = vals[np.isfinite(vals)]
    if len(vals) == 0:
        return math.nan, math.nan
    lo, hi = np.percentile(vals, CI_PCT)
    return float(lo), float(hi)


def paired_bootstrap_delta(
    y: np.ndarray,
    score_a: np.ndarray,
    score_b: np.ndarray,
    metric: str = "auroc",
    n_boot: int = N_BOOT,
    seed: int = BOOT_SEED,
    threshold: float = THRESHOLD,
) -> tuple[float, float, float]:
    """Paired CI for delta = metric(a) - metric(b): the same resample index
    rows are applied to both score vectors (QSAR convention). Returns
    (point, lo, hi); degenerate resamples dropped."""
    y = np.asarray(y)
    score_a = np.asarray(score_a)
    score_b = np.asarray(score_b)
    n = len(y)
    point = metric_fn(metric, y, score_a, threshold) - metric_fn(
        metric, y, score_b, threshold
    )
    if n == 0 or not np.isfinite(point):
        return point, math.nan, math.nan
    rng = np.random.default_rng(seed)
    deltas = np.empty(n_boot, dtype=np.float64)
    chunk = 500
    pos = 0
    while pos < n_boot:
        b = min(chunk, n_boot - pos)
        idx = rng.integers(0, n, size=(b, n))
        for r in range(b):
            ya, yb = y[idx[r]], y[idx[r]]
            ma = metric_fn(metric, ya, score_a[idx[r]], threshold)
            mb = metric_fn(metric, yb, score_b[idx[r]], threshold)
            deltas[pos + r] = ma - mb
        pos += b
    deltas = deltas[np.isfinite(deltas)]
    if len(deltas) == 0:
        return float(point), math.nan, math.nan
    lo, hi = np.percentile(deltas, CI_PCT)
    return float(point), float(lo), float(hi)


# ---------------------------------------------------------------- models

def get_model(name: str, seed: int):
    """Model factory; sklearn/xgboost imported lazily (CI installs neither)."""
    if name == "logreg":
        from sklearn.linear_model import LogisticRegression

        return LogisticRegression(max_iter=2000, random_state=seed)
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
            clf.fit(X_tr, y_tr)
            scores.append(clf.predict_proba(X_te)[:, 1].astype(np.float64))
        except ImportError:
            raise
        except Exception as exc:  # single-class train, xgboost guard, ...
            warnings.warn(f"[16] {model} seed={seed} failed ({exc}); cell -> NaN",
                          stacklevel=2)
            return None
    return scores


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
) -> list[dict]:
    """Train every model on the same cell; one metrics row per model.

    CI rows are computed on the per-molecule mean of the seed scores; the
    delta CI compares that mean against the reference model's mean on the
    exact same test rows (paired).
    """
    scores_by_model: dict[str, list[np.ndarray]] = {}
    for model in models:
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("always")
                scores = _seed_scores(model, X_train, y_train, X_test, seeds)
        except ImportError as exc:  # e.g. xgboost not installed -- omit, don't crash
            warnings.warn(f"[16] model '{model}' unavailable ({exc}) -- skipped",
                          stacklevel=2)
            continue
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
            "n_boot": n_boot,
        }
        if not per_seed:
            for m in METRIC_NAMES:
                row[f"{m}_mean"] = math.nan
                row[f"{m}_std"] = math.nan
            row["auroc_ci_lo"] = row["auroc_ci_hi"] = math.nan
            row["delta_auroc_ref"] = row["delta_ci_lo"] = row["delta_ci_hi"] = math.nan
            rows.append(row)
            continue

        for m in METRIC_NAMES:
            vals = [metric_fn(m, y_test, s, threshold) for s in per_seed]
            vals = [v for v in vals if np.isfinite(v)]
            row[f"{m}_mean"] = float(np.mean(vals)) if vals else math.nan
            row[f"{m}_std"] = float(np.std(vals, ddof=1)) if len(vals) > 1 else (
                0.0 if vals else math.nan
            )

        mean_score = np.mean(np.stack(per_seed), axis=0)
        row["auroc_ci_lo"], row["auroc_ci_hi"] = bootstrap_ci(
            y_test, mean_score, "auroc", n_boot=n_boot, seed=BOOT_SEED,
            threshold=threshold,
        )
        if model != reference and ref_mean is not None:
            point, lo, hi = paired_bootstrap_delta(
                y_test, mean_score, ref_mean, "auroc", n_boot=n_boot,
                seed=BOOT_SEED, threshold=threshold,
            )
            row["delta_auroc_ref"] = point
            row["delta_ci_lo"], row["delta_ci_hi"] = lo, hi
        else:
            row["delta_auroc_ref"] = row["delta_ci_lo"] = row["delta_ci_hi"] = math.nan
        rows.append(row)
    return rows


# ---------------------------------------------------------------- pipeline

def run_pipeline(
    labels: pd.DataFrame,
    splits_dir: Path,
    fasta_path: Path,
    drugs: list[str],
    splits: list[str],
    models: tuple[str, ...],
    seeds: tuple[int, ...],
    threshold: float,
    n_boot: int,
    reference: str,
    k: int = K,
) -> pd.DataFrame:
    """All (split, drug, model) cells -> metrics DataFrame."""
    seqs = read_fasta(fasta_path)
    feat_cache: dict[str, np.ndarray] = {}
    rows = []
    row_drug = labels["drug"].to_numpy()

    for split in splits:
        npz_path = splits_dir / f"{split}.npz"
        if not npz_path.is_file():
            raise SystemExit(f"split npz not found: {npz_path} (run scripts/15 first)")
        sp = np.load(npz_path)
        train_idx = np.asarray(sp["train_idx"], dtype=np.int64)
        test_idx = np.asarray(sp["test_idx"], dtype=np.int64)

        for drug in drugs:
            cell_rows = np.flatnonzero(row_drug == drug)
            if len(cell_rows) == 0:
                continue
            tr = train_idx[np.isin(train_idx, cell_rows)]
            te = test_idx[np.isin(test_idx, cell_rows)]
            if len(tr) == 0 or len(te) == 0:
                warnings.warn(f"[16] {split}/{drug}: empty train "
                              f"({len(tr)}) or test ({len(te)}) -- skipped",
                              stacklevel=2)
                continue

            want = np.concatenate([tr, te])  # label-row indices: train block, then test
            genes = labels["gene_seq_id"].to_numpy()[want]
            X_all = np.zeros((len(want), len(kmer_vocab(k))), dtype=np.float64)
            for i, gid in enumerate(genes):
                vec = feat_cache.get(gid)
                if vec is None:
                    if gid not in seqs:
                        raise SystemExit(
                            f"sequence missing for {gid} in {fasta_path} -- aborting"
                        )
                    vec = kmer_features(seqs[gid], k)
                    feat_cache[gid] = vec
                X_all[i] = vec
            y_all = (labels["sir"].to_numpy()[want] == "R").astype(np.int64)
            n_tr = len(tr)
            X_tr, y_tr = X_all[:n_tr], y_all[:n_tr]
            X_te, y_te = X_all[n_tr:], y_all[n_tr:]

            cell = evaluate_cell(X_tr, y_tr, X_te, y_te, models, seeds,
                                 threshold=threshold, n_boot=n_boot,
                                 reference=reference)
            for r in cell:
                rows.append({"split": split, "drug": drug, **r})
            print(f"[16] {split}/{drug}: n_train={n_tr} n_test={len(te)} "
                  f"models={','.join(models)}")
    return pd.DataFrame(rows)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="k-mer baseline over frozen splits (step 16)")
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--drugs", default=None,
                    help="comma-separated subset (default: every drug in labels)")
    ap.add_argument("--splits", default=",".join(ALL_SPLITS))
    ap.add_argument("--models", default=",".join(MODEL_CHOICES),
                    help="comma-separated: " + ",".join(MODEL_CHOICES))
    ap.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    ap.add_argument("--k", type=int, default=K)
    ap.add_argument("--threshold", type=float, default=THRESHOLD)
    ap.add_argument("--n-boot", type=int, default=N_BOOT,
                    help="bootstrap resamples (project rule: 10000 for main results)")
    ap.add_argument("--reference", default="logreg",
                    help="model for the paired delta-auroc columns")
    args = ap.parse_args(argv)

    if not args.labels.is_file():
        print(f"ERROR: labels not found: {args.labels} (run scripts/14 first)",
              file=sys.stderr)
        return 2
    if not args.fasta.is_file():
        print(f"ERROR: gene FASTA not found: {args.fasta}", file=sys.stderr)
        return 2

    labels = pd.read_csv(args.labels, dtype=str, keep_default_na=False)
    splits = [s.strip() for s in args.splits.split(",") if s.strip()]
    drugs = ([d.strip() for d in args.drugs.split(",") if d.strip()]
             if args.drugs else sorted(labels["drug"].unique()))
    models = tuple(m.strip() for m in args.models.split(",") if m.strip())
    seeds = tuple(int(s) for s in args.seeds.split(",") if s.strip())
    bad = [m for m in models if m not in MODEL_CHOICES]
    if bad:
        print(f"ERROR: unknown model(s): {bad}; choices {list(MODEL_CHOICES)}",
              file=sys.stderr)
        return 2

    table = run_pipeline(labels, args.splits_dir, args.fasta, drugs, splits,
                         models, seeds, args.threshold, args.n_boot,
                         args.reference, k=args.k)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out, index=False)
    n_nan = int(table["auroc_mean"].isna().sum()) if len(table) else 0
    print(f"[16] {len(table)} rows -> {args.out} "
          f"({n_nan} row(s) with undefined AUROC, kept as NaN)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
