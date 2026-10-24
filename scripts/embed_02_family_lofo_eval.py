#!/usr/bin/env python3
"""LOFO family attribution eval: family-split win cells, minimal model set.

Reuses 21_g2_paired_delta cell assembly (frozen family split, presence from
audit_v3 gene_inventory via DictVectorizer, embedding lookup with zero-fill)
and 16_kmer grouped paired bootstrap — without modifying either script.

Win cells (family fold, Ec; defining model only — not logreg+rf+xgb):
  piperacillin/tazobactam × logreg   (Δ_full ≈ +0.814)
  ertapenem              × logreg    (Δ_full ≈ +0.483)
  ceftazidime            × xgb       (Δ_full ≈ +0.288)

Presence side is fit once per cell and reused for every feature variant
(presence does not depend on the LOFO pool). Embedding side is re-fit per
variant. Variants: full + one LOFO npz per --families token.

Outputs: results/embed_baseline/family_lofo_eval.csv (long: variant × cell)
Usage (repo root): ~/miniforge3/envs/amr/bin/python scripts/embed_02_family_lofo_eval.py \
    --families TEM,SHV,CTX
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
DEFAULT_FULL = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_OUT = REPO / "results/embed_baseline/family_lofo_eval.csv"

# (species, drug, model) — defining model of each win cell (not all 3 models).
WIN_CELLS = (
    ("Escherichia coli", "piperacillin/tazobactam", "logreg"),
    ("Escherichia coli", "ertapenem", "logreg"),
    ("Escherichia coli", "ceftazidime", "xgb"),
)
DEFAULT_SEEDS = (42, 43, 44)
N_BOOT = 10_000
SPLIT = "family"


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--full", type=Path, default=DEFAULT_FULL)
    ap.add_argument("--lofo-dir", type=Path, default=REPO / "results/embeddings")
    ap.add_argument("--families", default="TEM,SHV,CTX")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    args = ap.parse_args(argv)

    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    seeds = tuple(int(s) for s in args.seeds.split(","))

    families = [f.strip().upper() for f in args.families.split(",") if f.strip()]
    variants: list[tuple[str, Path]] = [("full", args.full)]
    for fam in families:
        path = args.lofo_dir / f"genome_features_esmc600m_lofo_{fam}.npz"
        if not path.is_file():
            raise SystemExit(f"LOFO npz not found: {path}")
        variants.append((f"lofo_{fam}", path))

    for path, _ in [(p, None) for _, p in variants]:
        if not path.is_file():
            raise SystemExit(f"feature cache not found: {path}")

    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    sp, contract = m16.verified_split(
        args.splits_dir / (SPLIT + ".npz"), labels, label_sha)
    if contract.get("split") != SPLIT:
        raise ValueError(f"expected {SPLIT} split, got {contract.get('split')}")

    # Preload every feature lookup once.
    lookups: dict[str, dict[str, np.ndarray]] = {}
    prov: dict[str, dict] = {}
    for tag, path in variants:
        lookup, feat_prov = m20.load_feature_lookup(path)
        lookups[tag] = lookup
        prov[tag] = {"path": str(path), "sha256": sha256_file(path), **feat_prov}

    rows: list[dict] = []
    for species, drug, model in WIN_CELLS:
        cells = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
        tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
        te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
        y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
        y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
        summary = {
            "split": SPLIT,
            "species": species,
            "drug": drug,
            "model": model,
            "n_train": int(len(tr)),
            "n_test": int(len(te)),
            "n_train_R": int(y_tr.sum()),
            "n_test_R": int(y_te.sum()),
            "n_test_S": int(len(te) - y_te.sum()),
            "bootstrap_unit": str(contract.get("group_key", "")),
            "labels_sha256": label_sha,
            "seeds": ",".join(str(s) for s in seeds),
            "n_boot": int(args.n_boot),
        }
        if len(tr) == 0 or len(te) == 0 or len(set(y_tr)) < 2:
            for tag, _ in variants:
                rows.append({**summary, "variant": tag, "status": "UNAVAILABLE_CLASS_COUNTS"})
            continue

        tr_genomes = labels.iloc[tr].genome_id.tolist()
        te_genomes = labels.iloc[te].genome_id.tolist()
        # Presence: fit once, reuse across variants (invariant to LOFO pools).
        from sklearn.feature_extraction import DictVectorizer
        vectorizer = DictVectorizer(sparse=True)
        x_p_tr = vectorizer.fit_transform([records.get(g, {}) for g in tr_genomes])
        x_p_te = vectorizer.transform([records.get(g, {}) for g in te_genomes])
        if x_p_tr.shape[1] == 0:
            raise ValueError(f"no presence training features in cell {species}/{drug}")
        scores_p = m16._seed_scores(model, x_p_tr, y_tr, x_p_te, seeds)
        mean_p = np.mean(np.stack(scores_p), axis=0)
        auroc_p = float(m16.metric_fn("auroc", y_te, mean_p))
        groups = sp["group_ids"][te]

        for tag, _ in variants:
            x_e_tr, miss_tr = m20.feature_matrix(lookups[tag], tr_genomes)
            x_e_te, miss_te = m20.feature_matrix(lookups[tag], te_genomes)
            scores_e = m16._seed_scores(model, x_e_tr, y_tr, x_e_te, seeds)
            mean_e = np.mean(np.stack(scores_e), axis=0)
            auroc_e = float(m16.metric_fn("auroc", y_te, mean_e))
            point, lo, hi = m16.paired_bootstrap_delta(
                y_te, mean_e, mean_p, "auroc", n_boot=args.n_boot,
                seed=m16.BOOT_SEED, groups=groups,
            )
            rows.append({
                **summary,
                "variant": tag,
                "auroc_presence": auroc_p,
                "auroc_embedding": auroc_e,
                "delta_auroc": float(point),
                "delta_ci_lo": float(lo),
                "delta_ci_hi": float(hi),
                "emb_excess": float(auroc_e - 0.5),
                "n_missing_embedding": int(miss_tr + miss_te),
                "status": "OK" if len(set(y_te)) == 2 else "SINGLE_CLASS_TEST",
            })
        print(f"[lofo_eval] {drug}×{model}: presence={auroc_p:.4f} "
              f"n_test={len(te)} variants={len(variants)}", flush=True)

    frame = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.out, index=False)
    provenance = {
        "labels_sha256": label_sha,
        "split": SPLIT,
        "win_cells": [list(c) for c in WIN_CELLS],
        "families": families,
        "variants": prov,
        "presence_note": "presence fit once per cell, reused across variants",
        "delta_definition": "auroc_embedding - auroc_presence, paired grouped bootstrap",
        "n_boot": args.n_boot,
        "seeds": args.seeds,
    }
    args.out.with_suffix(".json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(f"wrote {len(frame)} LOFO eval rows to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
