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
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import read_fasta, sha256_file, arrays_sha256

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v2/labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/audit_v2/splits"
DEFAULT_FASTA = REPO / "data" / "processed" / "gene_sequences.fa"
DEFAULT_OUT = REPO / "results" / "kmer_baseline_metrics.csv"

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

def resampler(n, groups=None):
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


def bootstrap_ci(y, score, metric, n_boot=N_BOOT, seed=BOOT_SEED,
                 threshold=THRESHOLD, groups=None):
    y, score = np.asarray(y), np.asarray(score)
    if len(y) == 0 or not np.isfinite(metric_fn(metric, y, score, threshold)):
        return math.nan, math.nan
    rng = np.random.default_rng(seed)
    vals = []
    draw = resampler(len(y), groups)
    for _ in range(n_boot):
        idx = draw(rng)
        val = metric_fn(metric, y[idx], score[idx], threshold)
        if np.isfinite(val):
            vals.append(val)
    if not vals:
        return math.nan, math.nan
    return tuple(float(x) for x in np.percentile(vals, CI_PCT))


def paired_bootstrap_delta(y, score_a, score_b, metric="auroc", n_boot=N_BOOT,
                           seed=BOOT_SEED, threshold=THRESHOLD, groups=None):
    y, score_a, score_b = map(np.asarray, (y, score_a, score_b))
    point = metric_fn(metric, y, score_a, threshold) - metric_fn(metric, y, score_b, threshold)
    if len(y) == 0 or not np.isfinite(point):
        return point, math.nan, math.nan
    rng = np.random.default_rng(seed)
    vals = []
    draw = resampler(len(y), groups)
    for _ in range(n_boot):
        idx = draw(rng)
        val = metric_fn(metric, y[idx], score_a[idx], threshold) - metric_fn(metric, y[idx], score_b[idx], threshold)
        if np.isfinite(val):
            vals.append(val)
    if not vals:
        return point, math.nan, math.nan
    lo, hi = np.percentile(vals, CI_PCT)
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
        except Exception as exc:
            raise RuntimeError(f"{model} seed={seed} failed") from exc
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
    groups=None,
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
            threshold=threshold, groups=groups,
        )
        if model != reference and ref_mean is not None:
            point, lo, hi = paired_bootstrap_delta(
                y_test, mean_score, ref_mean, "auroc", n_boot=n_boot,
                seed=BOOT_SEED, threshold=threshold, groups=groups,
            )
            row["delta_auroc_ref"] = point
            row["delta_ci_lo"], row["delta_ci_hi"] = lo, hi
        else:
            row["delta_auroc_ref"] = row["delta_ci_lo"] = row["delta_ci_hi"] = math.nan
        rows.append(row)
    return rows


# ---------------------------------------------------------------- pipeline


def split_module():
    spec = importlib.util.spec_from_file_location("amr_splits", REPO / "scripts/15_make_splits.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def verified_split(path, labels, label_sha):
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
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--inventory", type=Path, default=REPO / "data/processed/audit_v2/gene_inventory.csv")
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
                  "G2": "NOT_EVALUATED", "n_boot": args.n_boot, "seeds": args.seeds}
    args.out.with_suffix(".json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(f"wrote {len(out)} species/drug/model cells to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
