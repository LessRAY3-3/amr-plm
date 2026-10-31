#!/usr/bin/env python3
"""Paired ΔAUROC: frozen ESMC-600M allele embeddings vs presence baseline (G2).

Stage-4 pLM half G2 evidence. For every species x drug cell the two feature
modes (presence from audit_v3 gene_inventory via DictVectorizer, exactly as
16_kmer_baseline presence branch; allele_embedding from
genome_features_esmc600m.npz via 20_embed_baseline lookup, zero-fill for
unseen genomes) are trained on the same frozen split rows with the same
3-seed protocol, and the AUROC difference (embedding - presence) gets a
grouped bootstrap B=10,000 paired CI (identical resamples for both scores,
BOOT_SEED from 16). The presence side is re-fit here because metrics.csv
stores no per-genome scores; within-run deltas are internally consistent.

Frozen-split verification (labels SHA + arrays checksum + leakage asserts)
runs through 16.verified_split before any training.

Usage (repo root): .venv/bin/python scripts/21_g2_paired_delta.py
       (win4070: ~/miniforge3/envs/amr/bin/python scripts/21_g2_paired_delta.py)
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
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_OUT = REPO / "results/embed_baseline/paired_delta_vs_presence.csv"

ALL_SPLITS = ("random", "genome_clonal")
MODEL_CHOICES = ("logreg", "rf", "xgb")
DEFAULT_SEEDS = (42, 43, 44)
N_BOOT = 10_000


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def cell_rows(m16, m20, labels, sp, contract, species, drug, records, lookup,
              models, seeds, n_boot, label_sha) -> list[dict]:
    """One paired-delta row per model for one split x species x drug cell."""
    from sklearn.feature_extraction import DictVectorizer

    cells = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
    tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
    te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
    y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
    y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
    summary = {
        "split": str(sp.get("split_name", contract.get("split", ""))),
        "species": species,
        "drug": drug,
        "n_train": int(len(tr)),
        "n_test": int(len(te)),
        "n_train_R": int(y_tr.sum()),
        "n_test_R": int(y_te.sum()),
        "n_test_S": int(len(te) - y_te.sum()),
        "bootstrap_unit": str(contract.get("group_key", "")),
        "labels_sha256": label_sha,
    }
    if len(tr) == 0 or len(te) == 0 or len(set(y_tr)) < 2:
        return [{**summary, "model": m, "status": "UNAVAILABLE_CLASS_COUNTS"}
                for m in models]

    tr_genomes = labels.iloc[tr].genome_id.tolist()
    te_genomes = labels.iloc[te].genome_id.tolist()
    # presence side: 16_kmer_baseline presence branch, verbatim per-cell fit
    vectorizer = DictVectorizer(sparse=True)
    x_p_tr = vectorizer.fit_transform([records.get(g, {}) for g in tr_genomes])
    x_p_te = vectorizer.transform([records.get(g, {}) for g in te_genomes])
    if x_p_tr.shape[1] == 0:
        raise ValueError(f"no presence training features in cell {species}/{drug}")
    # embedding side: 20_embed_baseline lookup with zero-fill accounting
    x_e_tr, miss_tr = m20.feature_matrix(lookup, tr_genomes)
    x_e_te, miss_te = m20.feature_matrix(lookup, te_genomes)
    groups = sp["group_ids"][te]

    rows = []
    for model in models:
        scores_p = m16._seed_scores(model, x_p_tr, y_tr, x_p_te, seeds)
        scores_e = m16._seed_scores(model, x_e_tr, y_tr, x_e_te, seeds)
        mean_p = np.mean(np.stack(scores_p), axis=0)
        mean_e = np.mean(np.stack(scores_e), axis=0)
        auroc_p = float(m16.metric_fn("auroc", y_te, mean_p))
        auroc_e = float(m16.metric_fn("auroc", y_te, mean_e))
        point, lo, hi = m16.paired_bootstrap_delta(
            y_te, mean_e, mean_p, "auroc", n_boot=n_boot, seed=m16.BOOT_SEED,
            groups=groups,
        )
        rows.append({
            **summary,
            "model": model,
            "auroc_presence": auroc_p,
            "auroc_embedding": auroc_e,
            "delta_auroc": float(point),
            "delta_ci_lo": float(lo),
            "delta_ci_hi": float(hi),
            "n_missing_embedding": int(miss_tr + miss_te),
            "status": "OK" if len(set(y_te)) == 2 else "SINGLE_CLASS_TEST",
        })
    return rows


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--drugs")
    ap.add_argument("--splits", default=",".join(ALL_SPLITS))
    ap.add_argument("--models", default=",".join(MODEL_CHOICES))
    ap.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    args = ap.parse_args(argv)

    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    models = tuple(args.models.split(","))
    if set(models) - set(MODEL_CHOICES):
        raise ValueError("unknown model")
    if args.n_boot < 1:
        raise ValueError("invalid bootstrap count")
    if not args.features.is_file():
        raise SystemExit(f"feature cache not found: {args.features}")

    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    lookup, feat_prov = m20.load_feature_lookup(args.features)
    cached_label_sha = feat_prov.get("labels_sha256")
    if cached_label_sha != label_sha:
        raise ValueError(
            "stale feature cache: labels_sha256 "
            f"{cached_label_sha!r} != current labels {label_sha!r}")
    seeds = tuple(int(s) for s in args.seeds.split(","))
    drugs = args.drugs.split(",") if args.drugs else sorted(labels.drug.unique())

    rows: list[dict] = []
    for split in args.splits.split(","):
        sp, contract = m16.verified_split(
            args.splits_dir / (split + ".npz"), labels, label_sha)
        for species in sorted(labels.species.unique()):
            for drug in drugs:
                rows.extend(cell_rows(
                    m16, m20, labels, sp, contract, species, drug, records,
                    lookup, models, seeds, args.n_boot, label_sha))

    frame = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.out, index=False)
    provenance = {
        "labels_sha256": label_sha,
        "features": str(args.features),
        "features_sha256": sha256_file(args.features),
        "features_cache_sha256": feat_prov.get("sha256", ""),
        "features_dim": feat_prov.get("dim"),
        "inventory": str(args.inventory),
        "inventory_sha256": sha256_file(args.inventory),
        "delta_definition": "auroc_embedding - auroc_presence, paired grouped bootstrap",
        "n_boot": args.n_boot,
        "seeds": args.seeds,
        "splits": args.splits,
        "splits_dir": str(args.splits_dir),
        "splits_npz_sha256": {
            split: sha256_file(args.splits_dir / (split + ".npz"))
            for split in args.splits.split(",")
        },
        "models": args.models,
        "G2_binding_split": "genome_clonal",
        "presence_note": (
            "presence side re-fit in-run (metrics.csv stores no scores); "
            "point estimates reproduce 16_kmer_baseline presence rows up to "
            "cross-machine float noise"
        ),
    }
    args.out.with_suffix(".json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(f"wrote {len(frame)} paired-delta rows to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
