#!/usr/bin/env python3
"""Allele-embedding genome baseline on the frozen audit_v3 splits (schema = 16).

Stage-4 pLM half evaluation: per-genome features from
results/embeddings/genome_features_esmc600m.npz (mean-pooled ESMC-600M allele
embeddings, 1152 dims) are evaluated with the exact 16_kmer_baseline kernel —
same frozen splits (verified against the labels SHA), same species x drug
cells, same logreg/rf/xgb 3-seed protocol, grouped bootstrap B=10,000, ECE —
so results sit next to the presence baseline with an aligned metrics.csv
schema (feature_mode="allele_embedding" vs "presence").

sklearn/xgboost load lazily through 16's get_model (never imported here);
torch is not needed (cache read only). Genomes absent from the feature cache
get a zero vector and are counted in the provenance JSON — never dropped.

Usage (repo root): .venv/bin/python scripts/20_embed_baseline.py
"""
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_OUT = REPO / "results/embed_baseline/metrics.csv"

ALL_SPLITS = ("random", "genome_clonal", "family", "time")
MODEL_CHOICES = ("logreg", "rf", "xgb")
DEFAULT_SEEDS = (42, 43, 44)
FEATURE_MODE = "allele_embedding"
THRESHOLD = 0.5
N_BOOT = 10_000

# Column order of results/kmer_baseline/metrics.csv (presence run; schema owner
# is 16_kmer_baseline.COLUMN_ORDER); kept identical so the two CSVs concatenate
# column-for-column. Historical columns keep their original order; the
# seed/bootstrap accounting metadata (n_seeds / seed_status / per-metric finite
# seed counts / effective bootstrap replicates) is appended at the end.
METRIC_META_COLUMNS = (
    "n_seeds", "seed_status",
    "auroc_n_seeds", "auprc_n_seeds", "mcc_n_seeds", "ece_n_seeds",
    "auroc_ci_n_boot_valid", "delta_ci_n_boot_valid",
)
COLUMN_ORDER = (
    "model", "n_train", "n_test", "threshold", "seeds", "n_boot",
    "auroc_mean", "auroc_std", "auprc_mean", "auprc_std",
    "mcc_mean", "mcc_std", "ece_mean", "ece_std",
    "auroc_ci_lo", "auroc_ci_hi", "delta_auroc_ref", "delta_ci_lo", "delta_ci_hi",
    "split", "species", "drug", "feature_mode",
    "n_train_R", "n_test_R", "n_test_S", "bootstrap_unit", "n_test_groups",
    "labels_sha256", "status",
) + METRIC_META_COLUMNS

_M16 = None


def baseline16():
    """Load 16_kmer_baseline (verified_split/evaluate_cell kernel; lazy sklearn)."""
    global _M16
    if _M16 is None:
        path = Path(__file__).resolve().parent / "16_kmer_baseline.py"
        spec = importlib.util.spec_from_file_location("amr_16_kmer", path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        _M16 = module
    return _M16


def load_feature_lookup(path: Path) -> tuple[dict[str, np.ndarray], dict]:
    """genome_id -> float32 feature vector, plus the npz's sha256 provenance."""
    path = Path(path)
    with np.load(path, allow_pickle=False) as data:
        gids = data["genome_ids"].astype(str)
        features = data["features"].astype(np.float32)
        provenance = {key: str(data[key]) for key in
                      ("sha256", "variants_sha256", "labels_sha256") if key in data.files}
        if "embedding_contract" in data.files:
            provenance["embedding_contract"] = json.loads(str(data["embedding_contract"]))
    if features.ndim != 2 or features.shape[0] != len(gids):
        raise ValueError("feature cache genome_ids/features shape mismatch")
    if len(set(gids)) != len(gids):
        raise ValueError("duplicate genome ids in feature cache")
    if not np.isfinite(features).all():
        raise ValueError("non-finite values in feature cache")
    lookup = {genome: features[i] for i, genome in enumerate(gids)}
    provenance["dim"] = int(features.shape[1])
    return lookup, provenance


def feature_matrix(lookup: dict[str, np.ndarray], genome_ids: list[str]) -> tuple[np.ndarray, int]:
    """Stack genome features in order; unseen genomes get a zero vector."""
    if not lookup:
        raise ValueError("empty feature cache")
    dim = next(iter(lookup.values())).shape[0]
    zero = np.zeros(dim, dtype=np.float32)
    missing = sum(1 for g in genome_ids if g not in lookup)
    matrix = np.stack([lookup.get(g, zero) for g in genome_ids]).astype(np.float32)
    return matrix, missing


def run_pipeline(m16, labels, splits_dir, lookup, drugs, splits, models, seeds,
                 threshold, n_boot, reference, label_sha) -> tuple[pd.DataFrame, int]:
    """16.run_pipeline semantics with embeddings replacing inventory features."""
    rows: list[dict] = []
    zero_filled = 0
    for split in splits:
        sp, contract = m16.verified_split(Path(splits_dir) / (split + ".npz"), labels, label_sha)
        for species in sorted(labels.species.unique()):
            for drug in drugs:
                cells = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
                tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
                te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
                y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
                y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
                summary = {"split": split, "species": species, "drug": drug,
                           "feature_mode": FEATURE_MODE,
                           "n_train": int(len(tr)), "n_test": int(len(te)),
                           "n_train_R": int(y_tr.sum()), "n_test_R": int(y_te.sum()),
                           "n_test_S": int(len(te) - y_te.sum()),
                           "bootstrap_unit": contract["group_key"],
                           "n_test_groups": len(set(sp["group_ids"][te])),
                           "labels_sha256": label_sha}
                if len(tr) == 0 or len(te) == 0 or len(set(y_tr)) < 2:
                    for model in models:
                        rows.append({**summary, "model": model,
                                     "status": "UNAVAILABLE_CLASS_COUNTS"})
                    continue
                tr_genomes = labels.iloc[tr].genome_id.tolist()
                te_genomes = labels.iloc[te].genome_id.tolist()
                X_tr, miss_tr = feature_matrix(lookup, tr_genomes)
                X_te, miss_te = feature_matrix(lookup, te_genomes)
                zero_filled = max(zero_filled, miss_tr + miss_te)
                for row in m16.evaluate_cell(X_tr, y_tr, X_te, y_te, models, seeds,
                                             threshold, n_boot, reference,
                                             groups=sp["group_ids"][te]):
                    rows.append({**row, **summary,
                                 "status": "OK" if len(set(y_te)) == 2
                                 else "SINGLE_CLASS_TEST"})
    return pd.DataFrame(rows), zero_filled


def order_columns(frame: pd.DataFrame) -> pd.DataFrame:
    """Reindex to the 16 presence-run schema; unknown columns are drift, abort."""
    unknown = set(frame.columns) - set(COLUMN_ORDER)
    if unknown:
        raise ValueError(f"metrics rows carry columns outside the 16 schema: {sorted(unknown)}")
    return frame.reindex(columns=list(COLUMN_ORDER))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--drugs")
    ap.add_argument("--splits", default=",".join(ALL_SPLITS))
    ap.add_argument("--models", default=",".join(MODEL_CHOICES))
    ap.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    ap.add_argument("--threshold", type=float, default=THRESHOLD)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--reference", default="logreg")
    args = ap.parse_args(argv)

    m16 = baseline16()
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    models = tuple(args.models.split(","))
    if set(models) - set(MODEL_CHOICES):
        raise ValueError("unknown model")
    if args.n_boot < 1 or not 0 <= args.threshold <= 1:
        raise ValueError("invalid bootstrap count or threshold")
    if not args.features.is_file():
        raise SystemExit(f"feature cache not found: {args.features}")

    # Validate every requested split before any expensive training (fail closed).
    splits = tuple(args.splits.split(","))
    for name in splits:
        m16.verified_split(args.splits_dir / (name + ".npz"), labels, label_sha)

    lookup, feat_prov = load_feature_lookup(args.features)
    frame, zero_filled = run_pipeline(
        m16, labels, args.splits_dir, lookup,
        args.drugs.split(",") if args.drugs else sorted(labels.drug.unique()),
        splits, models, tuple(int(s) for s in args.seeds.split(",")),
        args.threshold, args.n_boot, args.reference, label_sha,
    )
    frame = order_columns(frame)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.out, index=False)

    provenance = {
        "labels_sha256": label_sha,
        "features": str(args.features),
        "features_sha256": sha256_file(args.features),
        "features_cache_sha256": feat_prov.get("sha256", ""),
        "features_dim": feat_prov.get("dim"),
        "zero_filled_genomes_max_per_cell": zero_filled,
        "sample_unit": "genome_id x drug",
        "feature_mode": FEATURE_MODE,
        "threshold": args.threshold,
        "threshold_role": "diagnostic, not clinical",
        "G2": "NOT_EVALUATED",
        "n_boot": args.n_boot,
        "seeds": args.seeds,
        "exact_sequence_audit": dict(m16.EXACT_SEQUENCE_RUNTIME_AUDIT),
    }
    args.out.with_suffix(".json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(f"wrote {len(frame)} species/drug/model cells to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
