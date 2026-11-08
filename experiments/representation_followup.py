#!/usr/bin/env python3
"""Post-hoc fixed-representation boundary, negative controls and deletion influence.

Protocol: docs/audit_followup_2026-11-08.md (hashed before results). No historical
artifact writes, no gate changes, no hyperparameter search. CPU-only cached features.
Each completed cell is immutable and resume verifies inputs/code/protocol hashes.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import itertools
import json
import os
import platform
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from amr_contract import sha256_file  # noqa: E402

SEEDS = (42, 43, 44)
MAP_SEEDS = tuple(range(2026110800, 2026110820))
N_BOOT = 10000
SPLITS = ("random", "genome_clonal", "family", "time", "family_era_matched")
LABELS = "data/processed/audit_v3/labels_genome_drug.csv"
INVENTORY = "data/processed/audit_v3/gene_inventory.csv"
FEATURES = "results/embeddings/genome_features_esmc600m.npz"
ALLELES = "results/embeddings/esmc600m_allele.npz"
VARIANTS = "data/processed/amrfinder_variants.csv"
CLONES = "data/processed/genome_clones.csv"
PROTOCOL = "docs/audit_followup_2026-11-08.md"


def load(name, rel):
    spec = importlib.util.spec_from_file_location(name, REPO / rel)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def split_path(split):
    folder = "splits_era_matched" if split == "family_era_matched" else "splits"
    return REPO / "data/processed" / folder / (split + ".npz")


def row_groups(x):
    """Exact sparse values AND column positions; no tolerance-based merging."""
    x = x.tocsr(copy=True)
    x.sum_duplicates()
    x.eliminate_zeros()
    x.sort_indices()
    mapping, groups = {}, []
    for i in range(x.shape[0]):
        a, b = x.indptr[i:i + 2]
        key = (tuple(x.indices[a:b]), tuple(x.data[a:b]))
        groups.append(mapping.setdefault(key, len(mapping)))
    return np.asarray(groups, dtype=int)


def representation_boundary(y, score, groups, auc):
    oracle = np.zeros(len(y))
    mixed_samples = mixed_groups = pairs = 0
    concordant = 0.0
    rows = []
    for g in np.unique(groups):
        ix = groups == g
        yg, sg = y[ix], score[ix]
        p, n = int(yg.sum()), int(len(yg) - yg.sum())
        oracle[ix] = p / len(yg)
        val = auc(yg, sg) if p and n else float("nan")
        rows.append({"presence_group": int(g), "n": len(yg), "n_R": p,
                     "n_S": n, "embedding_within_auc": val})
        if p and n:
            mixed_groups += 1
            mixed_samples += len(yg)
            pairs += p * n
            concordant += val * p * n
    return {"n_presence_vectors": len(np.unique(groups)),
            "n_mixed_groups": mixed_groups, "n_mixed_samples": mixed_samples,
            "n_within_group_RS_pairs": pairs,
            "within_group_concordance": concordant / pairs if pairs else float("nan"),
            "empirical_test_label_oracle_auc": auc(y, oracle)}, rows


def deletion_influence(y, a, b, groups, auc):
    full = auc(y, a) - auc(y, b)
    rows = []
    for group in sorted(set(groups)):
        ix = groups != group
        valid = len(set(y[ix])) == 2
        delta = auc(y[ix], a[ix]) - auc(y[ix], b[ix]) if valid else float("nan")
        rows.append({"deleted_group": str(group), "n_removed": int((~ix).sum()),
                     "n_remaining": int(ix.sum()),
                     "status": "OK" if valid else "SINGLE_CLASS_AFTER_DELETION",
                     "delta_after": delta, "delta_change": delta - full,
                     "strict_sign_flip": bool(valid and delta * full < 0)})
    valid_rows = [r for r in rows if r["status"] == "OK"]
    return {"n_deletions": len(rows), "n_valid_deletions": len(valid_rows),
            "n_unevaluable_deletions": len(rows) - len(valid_rows),
            "n_sign_flips": sum(r["strict_sign_flip"] for r in rows),
            "min_delta": min((r["delta_after"] for r in valid_rows), default=float("nan")),
            "max_delta": max((r["delta_after"] for r in valid_rows), default=float("nan")),
            "max_abs_change": max((abs(r["delta_change"]) for r in valid_rows),
                                  default=float("nan"))}, rows


def clone_units(gids, clones):
    def unit(g):
        c = str(clones.get(g, "")).strip()
        return "genome:" + g if not c or "UNMAPPED" in c.upper() or c.lower() == "nan" else c
    return np.array([unit(g) for g in gids])


def control_embeddings(embedding, families, kind, seed):
    rng = np.random.default_rng(seed)
    if kind == "shuffle_family":
        result = embedding.copy()
        for family in sorted(set(families)):
            ix = np.flatnonzero(families == family)
            result[ix] = embedding[rng.permutation(ix)]
        return result
    if kind == "random_identity":
        result = rng.normal(size=embedding.shape).astype(np.float32)
        result *= (np.linalg.norm(embedding, axis=1) /
                   np.linalg.norm(result, axis=1))[:, None]
        return result
    raise ValueError(kind)


def pool_selected(gids, members, embedding):
    result = np.zeros((len(gids), embedding.shape[1]), dtype=np.float32)
    for i, g in enumerate(gids):
        ids = members.get(g, [])
        if len(ids):
            result[i] = np.mean(embedding[ids], axis=0).astype(np.float32)
    return result


def paired(m16, y, a, b, groups):
    info = {}
    d, lo, hi = m16.paired_bootstrap_delta(y, a, b, n_boot=N_BOOT, seed=42,
                                          groups=groups, info=info)
    return {"delta": d, "ci_lo": lo, "ci_hi": hi,
            "n_boot_valid": info["n_boot_valid"]}


def write_csv(path, rows):
    temp = path.with_suffix(path.suffix + ".tmp")
    pd.DataFrame(rows).to_csv(temp, index=False)
    temp.replace(path)


def summarize(out):
    entries = sorted((out / "cells").glob("*/summary.json"))
    rows = [json.loads(p.read_text()) for p in entries]
    write_csv(out / "cells.csv", rows)
    controls = []
    for p in sorted((out / "cells").glob("*/controls.csv")):
        controls.extend(pd.read_csv(p).to_dict("records"))
    if controls:
        df = pd.DataFrame(controls)
        write_csv(out / "controls.csv", controls)
        grouped = df.groupby(["split", "species", "drug", "kind"], sort=True)
        summaries = []
        for keys, g in grouped:
            summaries.append(dict(zip(["split", "species", "drug", "kind"], keys)) | {
                "n_mappings": len(g), "control_auc_mean": g.control_auc.mean(),
                "control_auc_std_maps": g.control_auc.std(ddof=1),
                "original_minus_control_mean": g.delta.mean(),
                "delta_min": g.delta.min(), "delta_max": g.delta.max(),
                "n_original_point_better": int(g.delta.gt(0).sum()),
                "interpretation": "exploratory mapping distribution; not independent samples"})
        write_csv(out / "control_summary.csv", summaries)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-check", action="store_true")
    ap.add_argument("--out", type=Path, default=REPO / "results/audit_followup_20261108/analysis")
    ap.add_argument("--splits", default=",".join(SPLITS))
    ap.add_argument("--cell-limit", type=int, help="timing-only pilot; use a separate output")
    args = ap.parse_args()
    if args.self_check:
        self_check()
        return
    if os.environ.get("AMR_LOGREG_SOLVER", "lbfgs") != "lbfgs":
        raise SystemExit("protocol fixes lbfgs")
    splits = tuple(args.splits.split(","))
    if set(splits) - set(SPLITS):
        raise SystemExit("unknown split")
    m16 = load("followup16", "scripts/16_kmer_baseline.py")
    m20 = load("followup20", "scripts/20_embed_baseline.py")
    pool = load("followup_pool", "scripts/embed_02_genome_pool.py")
    m17 = pool.allele_module()
    inputs = [LABELS, INVENTORY, FEATURES, ALLELES, VARIANTS, CLONES, PROTOCOL,
              "scripts/16_kmer_baseline.py", "scripts/20_embed_baseline.py",
              "scripts/embed_02_genome_pool.py", "scripts/17b_embed_alleles.py",
              "scripts/15_make_splits.py", "scripts/amr_contract.py",
              "experiments/representation_followup.py"]
    for split in splits:
        p = split_path(split)
        inputs.extend([str(p.relative_to(REPO)), str(p.with_suffix('.json').relative_to(REPO))])
    hashes = {p: sha256_file(REPO / p) for p in inputs}
    identity = {"input_sha256": hashes, "seeds": SEEDS, "mapping_seeds": MAP_SEEDS,
                "n_boot": N_BOOT, "splits": splits, "cell_limit": args.cell_limit,
                "numpy": np.__version__, "pandas": pd.__version__}
    import sklearn
    import scipy
    identity.update({"sklearn": sklearn.__version__, "scipy": scipy.__version__})
    identity = json.loads(json.dumps(identity))
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    anchor = out / "run_contract.json"
    if anchor.exists():
        if json.loads(anchor.read_text()) != identity:
            raise SystemExit("resume contract differs; use a new output directory")
    else:
        anchor.write_text(json.dumps(identity, indent=2) + "\n")
        (out / "host.json").write_text(json.dumps({"host": platform.node(),
                                                   "python": sys.version}, indent=2) + "\n")
    labels, _ = m16.split_module().load_labels(REPO / LABELS)
    lookup, provenance = m20.load_feature_lookup(REPO / FEATURES)
    if provenance.get("labels_sha256") != hashes[LABELS] or provenance.get("sha256") != hashes[ALLELES]:
        raise SystemExit("stale features/allele lineage")
    inventory = pd.read_csv(REPO / INVENTORY, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    ids, embedding, _ = pool.load_allele_cache(REPO / ALLELES)
    variants = pd.read_csv(REPO / VARIANTS, dtype=str, keep_default_na=False)
    if provenance.get("variants_sha256") != hashes[VARIANTS]:
        raise SystemExit("stale variants")
    allele_rows = m17.protein_allele_rows(variants)
    index = {a: i for i, a in enumerate(ids)}
    members = {}
    for g, frame in allele_rows.groupby("genome_id", sort=True):
        members[g] = [index[a] for a in sorted(set(frame.allele_id)) if a in index]
    # Rebuild the WHOLE cache before analysis; exact equality includes zero rows.
    all_gids = sorted(lookup)
    rebuilt = pool_selected(all_gids, members, embedding)
    original = np.stack([lookup[g] for g in all_gids])
    if not np.array_equal(rebuilt, original):
        raise SystemExit("repool drift: original genome cache not reproduced")
    del rebuilt, original
    families = np.array([m17.family_from_symbol("bla" + a) for a in ids]) if hasattr(m17, "family_from_symbol") else None
    if families is None:
        def family(a):
            for f in ("CTX-M", "TEM", "SHV", "KPC", "OXA"):
                if a.startswith(f):
                    return f
            # Avoid shuffling unrelated rare families into a single OTHER bucket.
            return a.rsplit("-", 1)[0]
        families = np.array([family(a) for a in ids])
    controls = {(kind, seed): control_embeddings(embedding, families, kind, seed)
                for kind in ("shuffle_family", "random_identity") for seed in MAP_SEEDS}
    clones = pd.read_csv(REPO / CLONES, dtype=str, keep_default_na=False)
    clone_lookup = dict(zip(clones.genome_id, clones.clone_group))
    (out / "cells").mkdir(exist_ok=True)
    from sklearn.feature_extraction import DictVectorizer
    count = 0
    for split in splits:
        sp, contract = m16.verified_split(split_path(split), labels, hashes[LABELS])
        for species, drug in itertools.product(sorted(labels.species.unique()), sorted(labels.drug.unique())):
            key = {"split": split, "species": species, "drug": drug}
            slug = hashlib.sha256(json.dumps(key, sort_keys=True).encode()).hexdigest()[:16]
            cell_dir = out / "cells" / slug
            cell_dir.mkdir(exist_ok=True)
            done = cell_dir / "summary.json"
            if done.exists():
                continue
            mask = (labels.species.eq(species) & labels.drug.eq(drug)).to_numpy()
            tr = sp["train_idx"][mask[sp["train_idx"]]]
            te = sp["test_idx"][mask[sp["test_idx"]]]
            ytr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
            y = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
            summary = key | {"n_train": len(tr), "n_test": len(te), "n_train_R": int(ytr.sum()),
                             "n_test_R": int(y.sum()), "n_test_S": int(len(y) - y.sum()),
                             "bootstrap_unit": contract["group_key"]}
            if len(set(ytr)) < 2 or len(set(y)) < 2:
                summary["status"] = "UNAVAILABLE_TRAIN" if len(set(ytr)) < 2 else "SINGLE_CLASS_TEST"
                done.write_text(json.dumps(summary, indent=2) + "\n")
                continue
            tr_g = labels.iloc[tr].genome_id.tolist()
            te_g = labels.iloc[te].genome_id.tolist()
            dv = DictVectorizer(sparse=True)
            xp = dv.fit_transform([records.get(g, {}) for g in tr_g])
            xp_te = dv.transform([records.get(g, {}) for g in te_g])
            xe, miss_tr = m20.feature_matrix(lookup, tr_g)
            xe_te, miss_te = m20.feature_matrix(lookup, te_g)
            if miss_tr + miss_te:
                raise SystemExit("missing original embeddings")
            p = np.stack(m16._seed_scores("logreg", xp, ytr, xp_te, SEEDS))
            e = np.stack(m16._seed_scores("logreg", xe, ytr, xe_te, SEEDS))
            pm, em = p.mean(axis=0), e.mean(axis=0)
            group_ids = sp["group_ids"][te]
            summary.update({"status": "OK", "presence_auc": m16.auroc(y, pm),
                            "embedding_auc": m16.auroc(y, em)})
            for name, preds in (("presence", p), ("embedding", e)):
                values = [m16.auroc(y, pred) for pred in preds]
                summary[name + "_seed_auc_mean"] = float(np.mean(values))
                summary[name + "_seed_auc_std"] = float(np.std(values, ddof=1))
            summary.update(paired(m16, y, em, pm, group_ids))
            eq = row_groups(xp_te)
            boundary, group_rows = representation_boundary(y, em, eq, m16.auroc)
            summary.update(boundary)
            write_csv(cell_dir / "representation_groups.csv", group_rows)
            np.savez_compressed(cell_dir / "predictions.npz", genome_ids=np.array(te_g, dtype=str),
                                y=y, presence=p, embedding=e, presence_group=eq,
                                group_ids=np.asarray(group_ids, dtype=str))
            for unit, gs in (("genome", np.array(te_g)), ("clone", clone_units(te_g, clone_lookup))):
                stats, influence = deletion_influence(y, em, pm, gs, m16.auroc)
                summary.update({unit + "_" + k: v for k, v in stats.items()})
                write_csv(cell_dir / (unit + "_influence.csv"), influence)
            if split in ("family", "family_era_matched"):
                cr = []
                for (kind, seed), vectors in controls.items():
                    cx = pool_selected(tr_g, members, vectors)
                    ct = pool_selected(te_g, members, vectors)
                    scores = np.stack(m16._seed_scores("logreg", cx, ytr, ct, SEEDS))
                    mean = scores.mean(axis=0)
                    values = [m16.auroc(y, v) for v in scores]
                    cr.append(key | {"kind": kind, "mapping_seed": seed,
                                     "control_auc": m16.auroc(y, mean),
                                     "control_seed_auc_mean": float(np.mean(values)),
                                     "control_seed_auc_std": float(np.std(values, ddof=1))}
                              | paired(m16, y, em, mean, group_ids))
                    np.savez_compressed(cell_dir / f"{kind}_{seed}.npz", scores=scores)
                write_csv(cell_dir / "controls.csv", cr)
            temp = done.with_suffix('.tmp')
            temp.write_text(json.dumps(summary, indent=2) + "\n")
            temp.replace(done)
            print(json.dumps(key | {"status": "DONE", "delta": summary["delta"]}), flush=True)
            count += 1
            if args.cell_limit and count >= args.cell_limit:
                summarize(out)
                print("PILOT ONLY", flush=True)
                return
    rows = summarize(out)
    manifest = {str(p.relative_to(out)): sha256_file(p) for p in sorted(out.rglob('*'))
                if p.is_file() and p.name not in ('manifest.json', 'COMPLETE')}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (out / "COMPLETE").write_text(f"{len(rows)} cells; protocol and code hashed in run_contract.json\n")
    print("COMPLETE", len(rows), flush=True)


def self_check():
    from scipy import sparse
    from sklearn.metrics import roc_auc_score
    x = sparse.csr_matrix([[1, 0], [1, 0], [0, 1], [0, 1]])
    g = row_groups(x)
    y = np.array([0, 1, 1, 0])
    scores = np.array([0.1, 0.9, 0.8, 0.2])
    summary, _ = representation_boundary(y, scores, g, roc_auc_score)
    assert summary['empirical_test_label_oracle_auc'] == 0.5
    assert summary['within_group_concordance'] == 1.0
    assert summary['n_within_group_RS_pairs'] == 2
    # Exhaustively verify the oracle maximises all group orders on small examples.
    for yy in itertools.product([0, 1], repeat=5):
        if len(set(yy)) < 2:
            continue
        yy = np.array(yy)
        gg = np.array([0, 0, 1, 1, 2])
        oracle, _ = representation_boundary(yy, np.arange(5), gg, roc_auc_score)
        best = max(roc_auc_score(yy, np.array(order)[gg]) for order in itertools.permutations(range(3)))
        assert abs(best - oracle['empirical_test_label_oracle_auc']) < 1e-12
    stats, _ = deletion_influence(np.array([0, 0, 1]), np.array([.1, .2, .9]),
                                  np.array([.9, .2, .1]), np.array(['a', 'b', 'c']), roc_auc_score)
    assert stats['n_unevaluable_deletions'] == 1
    assert len(set(clone_units(['a', 'b'], {'a': 'UNMAPPED', 'b': 'UNMAPPED'}))) == 2
    z = np.arange(24, dtype=np.float32).reshape(6, 4)
    f = np.array(['A'] * 3 + ['B'] * 3)
    zz = control_embeddings(z, f, 'shuffle_family', 42)
    assert {tuple(v) for v in zz[:3]} == {tuple(v) for v in z[:3]}
    rr = control_embeddings(z, f, 'random_identity', 42)
    assert np.allclose(np.linalg.norm(z, axis=1), np.linalg.norm(rr, axis=1))
    assert np.array_equal(rr, control_embeddings(z, f, 'random_identity', 42))
    print('SELF-CHECK OK')


if __name__ == '__main__':
    main()
