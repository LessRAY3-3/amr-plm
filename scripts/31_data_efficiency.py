#!/usr/bin/env python3
"""Data-efficiency learning curves: does the embedding edge grow as train data shrinks?

Task-C RQ. On the frozen splits (family primary, random control) and the two
established feature modes — presence (audit_v3 gene_inventory via DictVectorizer,
16_kmer_baseline presence branch) and allele_embedding (frozen ESMC-600M
genome_features_esmc600m.npz via 20_embed_baseline lookup, zero-fill) — the
training cells are subsampled to fractions of their full train rows (default
5/10/25/50/100%) under 3 subsample seeds (42/43/44). The test set is the frozen
split's test_idx and is never subsampled. One AUROC is recorded per
(fraction, feature, model, seed, species, drug); the core quantity is the
paired per-cell Δ = auroc_embedding − auroc_presence on the identical train
subsample, summarised as 3-seed mean ± std of the cell-macro average.

Subsample policy (deterministic, nested): per (split, species, drug, seed) one
stratified permutation of the train rows per class; each fraction takes a
prefix of that permutation (round-half-up per class, both classes must keep ≥1
row or the (cell, fraction, seed) is UNAVAILABLE_SUBSAMPLE); fraction 1.0 uses
the full train in original order, so the 100% rows reproduce the standard
3-seed protocol exactly. Presence vocabulary is fit on the subsample only
(honest low-data simulation); embeddings are a fixed dim-1152 cache.

No bootstrap here: uncertainty for this sweep is the 3-seed spread of the
macro Δ (per-cell B=10,000 paired CIs remain available in
results/embed_baseline/paired_delta_* at fraction=100%). Fail-closed: frozen
split verification (labels SHA + arrays checksum) before any training; stale
embedding cache (labels_sha256 mismatch) aborts.

Usage (repo root): .venv/bin/python scripts/31_data_efficiency.py
       (full grid):  .venv/bin/python scripts/31_data_efficiency.py --models logreg,rf,xgb
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import zlib
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_OUT_DIR = REPO / "results/data_efficiency"

DEFAULT_SPLITS = ("family", "random")
MODEL_CHOICES = ("logreg", "rf", "xgb")
DEFAULT_MODELS = "logreg"
DEFAULT_SEEDS = (42, 43, 44)
DEFAULT_FRACTIONS = (0.05, 0.10, 0.25, 0.50, 1.00)

STATUS_OK = "OK"
STATUS_CELL = "UNAVAILABLE_CLASS_COUNTS"
STATUS_SUB = "UNAVAILABLE_SUBSAMPLE"
STATUS_TEST = "SINGLE_CLASS_TEST"

CURVES_COLUMNS = (
    "split", "species", "drug", "model", "fraction", "seed", "feature_mode",
    "n_train_full", "n_train_sub", "n_train_sub_R", "n_train_sub_S",
    "n_test", "n_test_R", "n_test_S", "auroc", "status",
)
DELTA_COLUMNS = (
    "split", "species", "drug", "model", "fraction", "seed",
    "n_train_sub", "auroc_presence", "auroc_embedding", "delta_auroc", "status",
)
SUMMARY_COLUMNS = (
    "split", "model", "fraction", "n_cells",
    "auroc_presence_mean", "auroc_presence_std",
    "auroc_embedding_mean", "auroc_embedding_std",
    "delta_mean", "delta_std",
)


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def cell_rng(seed: int, split: str, species: str, drug: str) -> np.random.Generator:
    """Deterministic per-(split, species, drug, seed) RNG for the subsample draws."""
    tag = zlib.crc32(f"{split}|{species}|{drug}".encode()) & 0xFFFFFFFF
    return np.random.default_rng([seed, tag])


def stratified_scheme(y: np.ndarray, rng: np.random.Generator) -> dict[int, np.ndarray]:
    """One shuffled permutation of the row indices per class (nested prefixes)."""
    return {
        cls: rng.permutation(np.flatnonzero(y == cls))
        for cls in (0, 1)
    }


def take_fraction(scheme: dict[int, np.ndarray], n_rows: int,
                  fraction: float) -> np.ndarray | None:
    """Prefix of each class permutation; None when a class would empty out.

    Fraction 1.0 returns the full train in original order (standard 3-seed
    protocol anchor). Otherwise each class keeps round-half-up(fraction * n_c)
    rows and must keep at least one.
    """
    if fraction >= 1.0:
        return np.arange(n_rows)
    parts = []
    for cls in (0, 1):
        n_cls = len(scheme[cls])
        k = int(np.floor(fraction * n_cls + 0.5))
        if k < 1:
            return None
        parts.append(scheme[cls][:k])
    return np.concatenate(parts)


def cell_rows(m16, m20, labels, sp, contract, split, species, drug, records,
              lookup, models, seeds, fractions, label_sha) -> list[dict]:
    """One curves row per (fraction, seed, model, feature) for one cell."""
    from sklearn.feature_extraction import DictVectorizer

    cells = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
    tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
    te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
    y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
    y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
    base = {
        "split": split, "species": species, "drug": drug,
        "n_train_full": int(len(tr)), "n_test": int(len(te)),
        "n_test_R": int(y_te.sum()), "n_test_S": int(len(te) - y_te.sum()),
    }
    if len(tr) == 0 or len(te) == 0 or len(set(y_tr)) < 2:
        return [{**base, "model": m, "fraction": f, "seed": s,
                 "feature_mode": feat, "n_train_sub": 0,
                 "n_train_sub_R": 0, "n_train_sub_S": 0, "auroc": math_nan(),
                 "status": STATUS_CELL}
                for m in models for f in fractions for s in seeds
                for feat in ("presence", "allele_embedding")]

    tr_genomes = labels.iloc[tr].genome_id.tolist()
    te_genomes = labels.iloc[te].genome_id.tolist()
    # embedding side: fixed cache, zero-fill for unseen genomes (20 convention)
    x_e_tr_full, _ = m20.feature_matrix(lookup, tr_genomes)
    x_e_te, _ = m20.feature_matrix(lookup, te_genomes)

    rows: list[dict] = []
    for seed in seeds:
        scheme = stratified_scheme(y_tr, cell_rng(seed, split, species, drug))
        for fraction in fractions:
            sub = take_fraction(scheme, len(y_tr), fraction)
            summary = {**base, "fraction": fraction, "seed": seed}
            if sub is None:
                for m in models:
                    for feat in ("presence", "allele_embedding"):
                        rows.append({**summary, "model": m, "feature_mode": feat,
                                     "n_train_sub": 0, "n_train_sub_R": 0,
                                     "n_train_sub_S": 0, "auroc": math_nan(),
                                     "status": STATUS_SUB})
                continue
            y_sub = y_tr[sub]
            sub_counts = {
                "n_train_sub": int(len(sub)),
                "n_train_sub_R": int(y_sub.sum()),
                "n_train_sub_S": int(len(sub) - y_sub.sum()),
            }
            sub_genomes = [tr_genomes[i] for i in sub]
            # presence side: vocabulary fit on the subsample only
            vectorizer = DictVectorizer(sparse=True)
            x_p_tr = vectorizer.fit_transform([records.get(g, {}) for g in sub_genomes])
            x_p_te = vectorizer.transform([records.get(g, {}) for g in te_genomes])
            if x_p_tr.shape[1] == 0:
                raise ValueError(
                    f"no presence training features in cell {species}/{drug} "
                    f"fraction={fraction} seed={seed}")
            x_e_tr = x_e_tr_full[sub]
            features = {"presence": (x_p_tr, x_p_te),
                        "allele_embedding": (x_e_tr, x_e_te)}
            for m in models:
                for feat, (x_tr, x_te) in features.items():
                    scores = m16._seed_scores(m, x_tr, y_sub, x_te, (seed,))
                    auroc = m16.metric_fn("auroc", y_te, scores[0])
                    status = STATUS_OK if np.isfinite(auroc) else STATUS_TEST
                    rows.append({**summary, "model": m, "feature_mode": feat,
                                 **sub_counts, "auroc": float(auroc),
                                 "status": status})
    return rows


def math_nan() -> float:
    return float("nan")


def paired_delta_rows(curves: pd.DataFrame) -> pd.DataFrame:
    """Per (cell, fraction, seed, model): embedding − presence on the same subsample."""
    key = ["split", "species", "drug", "model", "fraction", "seed"]
    stacked = curves.set_index(key + ["feature_mode"])
    auc = stacked["auroc"].unstack("feature_mode")
    st = stacked["status"].unstack("feature_mode")
    n_sub = stacked["n_train_sub"].unstack("feature_mode")
    rows = []
    for idx in auc.index:
        rec = dict(zip(key, idx))
        st_p, st_e = st.loc[idx, "presence"], st.loc[idx, "allele_embedding"]
        auc_p, auc_e = auc.loc[idx, "presence"], auc.loc[idx, "allele_embedding"]
        n = n_sub.loc[idx, "presence"]
        if st_p == STATUS_OK and st_e == STATUS_OK and np.isfinite(auc_p) and np.isfinite(auc_e):
            rows.append({**rec, "n_train_sub": int(n),
                         "auroc_presence": float(auc_p),
                         "auroc_embedding": float(auc_e),
                         "delta_auroc": float(auc_e - auc_p),
                         "status": STATUS_OK})
        else:
            worst = STATUS_TEST
            for cand in (STATUS_SUB, STATUS_CELL):
                if cand in (st_p, st_e):
                    worst = cand
            rows.append({**rec, "n_train_sub": int(n) if np.isfinite(n) else 0,
                         "auroc_presence": float(auc_p) if np.isfinite(auc_p) else math_nan(),
                         "auroc_embedding": float(auc_e) if np.isfinite(auc_e) else math_nan(),
                         "delta_auroc": math_nan(),
                         "status": worst})
    return pd.DataFrame(rows, columns=list(DELTA_COLUMNS))


def summarise(curves: pd.DataFrame, seeds: tuple[int, ...]) -> pd.DataFrame:
    """Macro means on tasks evaluable for every fraction, seed and feature mode.

    The same task set is used across the entire curve within each split/model.
    Raw rows, including unavailable tasks, remain in curves.csv and delta_curves.csv.
    """
    if not seeds or len(set(seeds)) != len(seeds):
        raise ValueError("summary seeds must be nonempty and unique")
    keys = ["split", "model", "fraction", "seed", "species", "drug", "feature_mode"]
    if curves.duplicated(keys).any():
        raise ValueError("duplicate learning-curve observations")
    rows = []
    for (split, model), model_rows in curves.groupby(["split", "model"], sort=True):
        fractions = sorted(model_rows.fraction.unique())
        ok = model_rows[model_rows.status.eq(STATUS_OK)]
        if not np.isfinite(ok.auroc).all():
            raise ValueError("non-finite AUROC in an OK learning-curve row")
        cell_sets = []
        for fraction in fractions:
            for seed in seeds:
                for feature in ("presence", "allele_embedding"):
                    selected = ok[ok.fraction.eq(fraction) & ok.seed.eq(seed)
                                  & ok.feature_mode.eq(feature)]
                    cell_sets.append(set(map(tuple, selected[["species", "drug"]].to_numpy())))
        common = set.intersection(*cell_sets) if cell_sets else set()
        if not common:
            continue
        cells = sorted(common)
        for fraction in fractions:
            per_seed_cc = []
            for seed in seeds:
                group = ok[ok.fraction.eq(fraction) & ok.seed.eq(seed)]
                presence = group[group.feature_mode.eq("presence")].set_index(["species", "drug"])
                embedding = group[group.feature_mode.eq("allele_embedding")].set_index(["species", "drug"])
                p_vals = presence.loc[cells, "auroc"]
                e_vals = embedding.loc[cells, "auroc"]
                per_seed_cc.append((float(p_vals.mean()), float(e_vals.mean()),
                                    float((e_vals - p_vals).mean())))
            arr = np.asarray(per_seed_cc, dtype=float)
            rows.append({
                "split": split, "model": model, "fraction": fraction,
                "n_cells": len(common),
                "auroc_presence_mean": float(arr[:, 0].mean()),
                "auroc_presence_std": float(arr[:, 0].std(ddof=1)) if len(arr) > 1 else math_nan(),
                "auroc_embedding_mean": float(arr[:, 1].mean()),
                "auroc_embedding_std": float(arr[:, 1].std(ddof=1)) if len(arr) > 1 else math_nan(),
                "delta_mean": float(arr[:, 2].mean()),
                "delta_std": float(arr[:, 2].std(ddof=1)) if len(arr) > 1 else math_nan(),
            })
    return pd.DataFrame(rows, columns=list(SUMMARY_COLUMNS)).sort_values(
        ["split", "model", "fraction"]).reset_index(drop=True)


def delta_trend(summary: pd.DataFrame, model: str = "logreg") -> list[dict]:
    """Per split: Δ at each fraction, low-vs-full comparison, monotonicity flag."""
    trends = []
    sub = summary[summary.model.eq(model)]
    for split, grp in sub.groupby("split"):
        grp = grp.sort_values("fraction")
        deltas = {float(r.fraction): (float(r.delta_mean), float(r.delta_std))
                  for r in grp.itertuples()}
        lo, hi = min(deltas), max(deltas)
        delta_lo, delta_hi = deltas[lo], deltas[hi]
        fracs = sorted(deltas)
        diffs = [deltas[fracs[i + 1]][0] - deltas[fracs[i]][0] for i in range(len(fracs) - 1)]
        shrinking_grows = all(d <= 0 for d in diffs)  # Δ non-increasing as data grows
        trends.append({
            "split": split, "model": model,
            "delta_by_fraction": {str(f): {"mean": deltas[f][0], "std": deltas[f][1]}
                                  for f in fracs},
            "delta_at_lowest_fraction": {"fraction": lo, "mean": delta_lo[0], "std": delta_lo[1]},
            "delta_at_full_fraction": {"fraction": hi, "mean": delta_hi[0], "std": delta_hi[1]},
            "delta_low_minus_full": delta_lo[0] - delta_hi[0],
            "monotone_growth_toward_less_data": bool(shrinking_grows),
        })
    return trends


def write_figure(summary: pd.DataFrame, out: Path, model: str = "logreg") -> bool:
    """AUROC learning curves + Δ vs fraction (logreg only); lazy matplotlib."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return False
    sub = summary[summary.model.eq(model)]
    if sub.empty:
        return False
    splits = [s for s in DEFAULT_SPLITS if s in set(sub.split)]
    fig, axes = plt.subplots(1, len(splits) + 1, figsize=(4.5 * (len(splits) + 1), 4))
    if len(splits) + 1 == 1:
        axes = [axes]
    for ax, split in zip(axes, splits):
        grp = sub[sub.split.eq(split)]
        for feat, style in (("presence", "o-"), ("allele_embedding", "s-")):
            col = "auroc_presence_mean" if feat == "presence" else "auroc_embedding_mean"
            std_col = col.replace("_mean", "_std")
            ax.errorbar(grp["fraction"], grp[col], yerr=grp[std_col],
                        fmt=style, label=feat, capsize=3)
        ax.set_xscale("log")
        ax.set_xlabel("train fraction")
        ax.set_ylabel("macro AUROC")
        ax.set_title(f"{split} ({model})")
        ax.legend()
        ax.grid(True, alpha=0.3)
    ax = axes[-1]
    for split, style in zip(splits, ("o-", "s-")):
        grp = sub[sub.split.eq(split)]
        ax.errorbar(grp["fraction"], grp["delta_mean"], yerr=grp["delta_std"],
                    fmt=style, label=split, capsize=3)
    ax.axhline(0.0, color="gray", lw=1)
    ax.set_xscale("log")
    ax.set_xlabel("train fraction")
    ax.set_ylabel("Δ AUROC (embedding − presence)")
    ax.set_title(f"low-data advantage ({model})")
    ax.legend()
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return True


def md_table(frame: pd.DataFrame) -> str:
    """Minimal dependency-free markdown table (tabulate is not a repo dep)."""
    cols = list(frame.columns)

    def fmt(v):
        if isinstance(v, float):
            return "nan" if not np.isfinite(v) else f"{v:.4f}"
        return str(v)

    header = "| " + " | ".join(cols) + " |"
    sep = "|" + "|".join("---" for _ in cols) + "|"
    body = ["| " + " | ".join(fmt(v) for v in row) + " |"
            for row in frame.to_numpy(dtype=object)]
    return "\n".join([header, sep, *body])


def render_markdown(summary: pd.DataFrame, trends: list[dict], provenance: dict,
                    figure_ok: bool) -> str:
    lines = [
        "# Data-efficiency learning curves (Task C)",
        "",
        "RQ: does the frozen ESMC-600M embedding advantage over the presence",
        "baseline grow as labelled training data shrinks?",
        "",
        "## Protocol",
        "",
        f"- Splits: {provenance['splits']} (frozen, verified; family = primary).",
        f"- Fractions: {provenance['fractions']} × seeds {provenance['seeds']}; "
        "stratified nested subsample per cell/seed; test set frozen, never subsampled.",
        f"- Features: presence (DictVectorizer fit on each subsample) vs "
        f"allele_embedding (ESMC-600M mean-pool, dim {provenance['features_dim']}, zero-fill).",
        f"- Models: {provenance['models']}. Uncertainty = 3-seed mean ± std of the "
        "complete-case cell-macro AUROC/Δ (no bootstrap in this sweep).",
        "",
        "## Learning-curve summary (macro over complete-case cells)",
        "",
        md_table(summary),
        "",
        "## Δ (embedding − presence) trend",
        "",
    ]
    for t in trends:
        parts = ", ".join(
            f"{f}: {v['mean']:+.4f}±{v['std']:.4f}"
            for f, v in sorted(t["delta_by_fraction"].items(), key=lambda kv: float(kv[0])))
        lines.append(f"- **{t['split']}** ({t['model']}): {parts} — "
                     f"Δ(lowest)−Δ(full) = {t['delta_low_minus_full']:+.4f}; "
                     f"monotone growth toward less data: "
                     f"{'yes' if t['monotone_growth_toward_less_data'] else 'no'}.")
    lines += [
        "",
        "## Notes",
        "",
        "- Small fractions carry large subsample variance; read 5%/10% rows with "
        "their 3-seed std, not as point estimates.",
        "- fraction=1.0 reproduces the standard 3-seed protocol (full train, "
        "original order); per-cell paired bootstrap CIs at 100% live in "
        "`results/embed_baseline/paired_delta_vs_presence_*.csv`.",
        "- Cells whose subsample loses a class are UNAVAILABLE_SUBSAMPLE and "
        "retained in the raw tables. Within each split/model, the macro curve uses only "
        "tasks evaluable for every requested fraction, seed and feature mode; "
        "this fixed cohort is selected by availability and is not all registered tasks.",
    ]
    if figure_ok:
        lines += ["", "![learning curves](learning_curve.png)"]
    lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--splits", default=",".join(DEFAULT_SPLITS))
    ap.add_argument("--models", default=DEFAULT_MODELS)
    ap.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    ap.add_argument("--fractions",
                    default=",".join(f"{f:g}" for f in DEFAULT_FRACTIONS))
    ap.add_argument("--drugs")
    ap.add_argument("--no-figure", action="store_true")
    args = ap.parse_args(argv)

    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    models = tuple(m.strip() for m in args.models.split(","))
    if not models or set(models) - set(MODEL_CHOICES):
        raise ValueError("unknown model")
    seeds = tuple(int(s) for s in args.seeds.split(","))
    if len(seeds) < 1:
        raise ValueError("at least one seed required")
    fractions = tuple(float(f) for f in args.fractions.split(","))
    if not fractions or any(not 0 < f <= 1 for f in fractions):
        raise ValueError("fractions must be in (0, 1]")
    splits = tuple(s.strip() for s in args.splits.split(","))
    if not args.features.is_file():
        raise SystemExit(f"feature cache not found: {args.features}")

    # fail-closed: frozen splits verified before any training
    for name in splits:
        m16.verified_split(args.splits_dir / (name + ".npz"), labels, label_sha)

    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    lookup, feat_prov = m20.load_feature_lookup(args.features)
    cached_label_sha = feat_prov.get("labels_sha256")
    if cached_label_sha != label_sha:
        raise ValueError(
            "stale feature cache: labels_sha256 "
            f"{cached_label_sha!r} != current labels {label_sha!r}")

    drugs = args.drugs.split(",") if args.drugs else sorted(labels.drug.unique())
    rows: list[dict] = []
    for split in splits:
        sp, contract = m16.verified_split(
            args.splits_dir / (split + ".npz"), labels, label_sha)
        for species in sorted(labels.species.unique()):
            for drug in drugs:
                rows.extend(cell_rows(
                    m16, m20, labels, sp, contract, split, species, drug,
                    records, lookup, models, seeds, fractions, label_sha))

    curves = pd.DataFrame(rows, columns=list(CURVES_COLUMNS))
    delta = paired_delta_rows(curves)
    summary = summarise(curves, seeds)
    trends = delta_trend(summary, model=models[0])

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    curves_path = out_dir / "curves.csv"
    summary_path = out_dir / "summary.csv"
    delta_path = out_dir / "delta_curves.csv"
    curves.to_csv(curves_path, index=False)
    summary.to_csv(summary_path, index=False)
    delta.to_csv(delta_path, index=False)

    provenance = {
        "script": "scripts/31_data_efficiency.py",
        "script_sha256": sha256_file(Path(__file__)),
        "labels_sha256": label_sha,
        "splits": args.splits,
        "splits_dir": str(args.splits_dir),
        "splits_npz_sha256": {
            split: sha256_file(args.splits_dir / (split + ".npz"))
            for split in splits},
        "splits_arrays_sha256": {
            split: json.loads((args.splits_dir / (split + ".json")).read_text())["arrays_sha256"]
            for split in splits},
        "inventory": str(args.inventory),
        "inventory_sha256": sha256_file(args.inventory),
        "features": str(args.features),
        "features_sha256": sha256_file(args.features),
        "features_cache_sha256": feat_prov.get("sha256", ""),
        "features_dim": feat_prov.get("dim"),
        "models": args.models,
        "seeds": args.seeds,
        "fractions": args.fractions,
        "drugs": args.drugs or "ALL",
        "subsample_policy": (
            "stratified nested prefixes of one per-class permutation per "
            "(split, species, drug, seed); round-half-up per class; both classes "
            "must keep >=1 row else UNAVAILABLE_SUBSAMPLE; fraction=1.0 = full "
            "train in original order"),
        "presence_fit": "DictVectorizer fit on the subsample of each (cell, fraction, seed)",
        "embedding_fill": "zero vector for genomes absent from the cache (20_embed_baseline)",
        "test_policy": "frozen split test_idx, never subsampled",
        "bootstrap": "none; uncertainty = 3-seed mean±std of complete-case cell-macro values",
        "summary_cohort": "fixed per split/model across every requested fraction, seed and both feature modes",
        "delta_definition": "auroc_embedding - auroc_presence, paired on identical subsample",
        "G2_binding_split": "genome_clonal (not evaluated here)",
    }
    (out_dir / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")

    figure_ok = False
    if not args.no_figure:
        figure_ok = write_figure(summary, out_dir / "learning_curve.png", model=models[0])

    md = render_markdown(summary, trends, provenance, figure_ok)
    (out_dir / "data_efficiency.md").write_text(md)
    (out_dir / "delta_trends.json").write_text(json.dumps(trends, indent=2) + "\n")

    sidecars = [curves_path, summary_path, delta_path,
                out_dir / "provenance.json", out_dir / "data_efficiency.md",
                out_dir / "delta_trends.json"]
    if figure_ok:
        sidecars.append(out_dir / "learning_curve.png")
    (out_dir / "sha256sums.txt").write_text(
        "".join(f"{sha256_file(p)}  {p.name}\n" for p in sidecars))

    print(f"wrote {len(curves)} curve rows / {len(delta)} delta rows / "
          f"{len(summary)} summary rows to {out_dir}")
    for t in trends:
        print(f"trend[{t['split']}]: Δ(low)−Δ(full)={t['delta_low_minus_full']:+.4f} "
              f"monotone={t['monotone_growth_toward_less_data']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
