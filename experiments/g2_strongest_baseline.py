#!/usr/bin/env python3
"""G2 cross-model paired delta: strongest embedding vs strongest presence model.

The G2 v4 gate binds genome_clonal and asks whether the frozen embedding beats
the *strongest* non-pLM baseline. Within-model deltas (scripts/21) answer the
feature-ablation question; this script answers the gate question directly by
pairing each embedding model against the best presence model (logreg on the
clonal medians) on identical test rows, with the same grouped bootstrap
B=10,000 / BOOT_SEED protocol as 16/21.

Reuses 16 (split verification, training, paired bootstrap) and 20 (feature
lookup) via importlib, same as scripts/21_g2_paired_delta.py.

Usage (repo root): .venv/bin/python experiments/g2_strongest_baseline.py
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]

if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import sha256_file  # noqa: E402
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_G1 = REPO / "data/processed/audit_v3/g1_counts_with_clones.csv"
DEFAULT_OUT = REPO / "results/embed_baseline/paired_delta_g2_strongest.csv"

SPLIT = "genome_clonal"
EMBED_MODELS = ("rf", "xgb")
PRESENCE_REF = "logreg"
DEFAULT_SEEDS = (42, 43, 44)
N_BOOT = 10_000


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def pass_cells(path: Path) -> set[tuple[str, str]]:
    with path.open() as fh:
        rows = list(csv.DictReader(fh))
    return {(r["species"], r["drug"]) for r in rows if r["verdict"].startswith("PASS")}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--g1", type=Path, default=DEFAULT_G1)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--embed-models", default=",".join(EMBED_MODELS))
    ap.add_argument("--presence-ref", default=PRESENCE_REF)
    ap.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    args = ap.parse_args(argv)

    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    seeds = tuple(int(s) for s in args.seeds.split(","))
    if not args.features.is_file():
        raise SystemExit(f"feature cache not found: {args.features}")
    cells = pass_cells(args.g1)

    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    lookup, feat_prov = m20.load_feature_lookup(args.features)
    embed_models = tuple(args.embed_models.split(","))

    from sklearn.feature_extraction import DictVectorizer

    sp, contract = m16.verified_split(
        args.splits_dir / (SPLIT + ".npz"), labels, label_sha)
    rows = []
    for species in sorted(labels.species.unique()):
        for drug in sorted(labels.drug.unique()):
            if (species, drug) not in cells:
                continue
            idx = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
            tr = sp["train_idx"][np.isin(sp["train_idx"], idx)]
            te = sp["test_idx"][np.isin(sp["test_idx"], idx)]
            y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
            y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
            summary = {
                "split": SPLIT, "species": species, "drug": drug,
                "presence_ref_model": args.presence_ref,
                "n_train": int(len(tr)), "n_test": int(len(te)),
                "bootstrap_unit": str(contract.get("group_key", "")),
                "labels_sha256": label_sha,
            }
            if len(tr) == 0 or len(te) == 0 or len(set(y_tr)) < 2:
                for model in embed_models:
                    rows.append({**summary, "embed_model": model,
                                 "status": "UNAVAILABLE_CLASS_COUNTS"})
                continue
            tr_genomes = labels.iloc[tr].genome_id.tolist()
            te_genomes = labels.iloc[te].genome_id.tolist()
            vectorizer = DictVectorizer(sparse=True)
            x_p_tr = vectorizer.fit_transform([records.get(g, {}) for g in tr_genomes])
            x_p_te = vectorizer.transform([records.get(g, {}) for g in te_genomes])
            x_e_tr, miss_tr = m20.feature_matrix(lookup, tr_genomes)
            x_e_te, miss_te = m20.feature_matrix(lookup, te_genomes)
            groups = sp["group_ids"][te]

            ref_scores = m16._seed_scores(
                args.presence_ref, x_p_tr, y_tr, x_p_te, seeds)
            mean_ref = np.mean(np.stack(ref_scores), axis=0)
            auroc_ref = float(m16.metric_fn("auroc", y_te, mean_ref))
            for model in embed_models:
                scores_e = m16._seed_scores(model, x_e_tr, y_tr, x_e_te, seeds)
                mean_e = np.mean(np.stack(scores_e), axis=0)
                auroc_e = float(m16.metric_fn("auroc", y_te, mean_e))
                point, lo, hi = m16.paired_bootstrap_delta(
                    y_te, mean_e, mean_ref, "auroc", n_boot=args.n_boot,
                    seed=m16.BOOT_SEED, groups=groups)
                rows.append({
                    **summary, "embed_model": model,
                    "auroc_embed": auroc_e, "auroc_presence_ref": auroc_ref,
                    "delta_auroc": float(point),
                    "delta_ci_lo": float(lo), "delta_ci_hi": float(hi),
                    "n_missing_embedding": int(miss_tr + miss_te),
                    "status": "OK" if len(set(y_te)) == 2 else "SINGLE_CLASS_TEST",
                })

    frame = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.out, index=False)
    provenance = {
        "labels_sha256": label_sha,
        "features": str(args.features),
        "features_sha256": sha256_file(args.features),
        "features_cache_sha256": feat_prov.get("sha256", ""),
        "inventory_sha256": sha256_file(args.inventory),
        "split": SPLIT,
        "presence_ref_model": args.presence_ref,
        "embed_models": args.embed_models,
        "delta_definition": (
            "auroc_embed_model - auroc_presence_ref, paired grouped bootstrap"
        ),
        "n_boot": args.n_boot,
        "seeds": args.seeds,
        "G2_gate": "delta_ci_lo > 0 on genome_clonal PASS cells",
    }
    args.out.with_suffix(".json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(f"wrote {len(frame)} G2 cross-model rows to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
