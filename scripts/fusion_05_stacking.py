#!/usr/bin/env python3
"""Task-A2 late fusion: presence ⊕ ESMC-600M stacking via group-aware OOF (four splits).

After fusion_04 showed naive early concatenation fails both criteria (family
rescue kept only 3/10 with 4 regressions; random 1 significant regression),
this script evaluates the late-fusion alternative on the same frozen audit_v3
kernel: for every split x species x drug x model(logreg/rf/xgb) cell, base
learners (presence one-hot + frozen ESMC-600M mean-pooled embedding) produce
out-of-fold probabilities under StratifiedGroupKFold (groups = the split
contract group_key: genome_id, cluster_id on genome_clonal) so the level-2
learner never sees its own training labels; level-2 is either a logistic
regression on the two OOF probability columns or a convex weighted average
whose weight is chosen by OOF AUROC on a fixed 101-point grid (ties -> median
of the argmax set). Level-2 is applied to the full-train base test
probabilities; the 3-seed mean-of-scores convention matches fusion_04.

Arms per cell: presence, embedding, presence+embedding (naive concat, same
fit as fusion_04), stacking_lr, stacking_wavg. Seven in-run grouped paired
deltas (B=10,000, seed 42, unit = contract group_key) keep every comparison
on identical test rows. Criteria follow fusion_04: (1) family rescue keep —
of the cells where embedding significantly beats presence (delta CI_lo>0),
how many stacking_lr still significantly beats presence, with zero
significant regressions; (2) random/time no-drop — zero significant
stacking-vs-presence regressions on random 17 G1-PASS cells and all time OK
cells. A-path (fusion_v2 concat) numbers are cited from
results/fusion_v2/paired_delta.csv when present, else from the published
fusion_summary.md counts.

Quality gates (fail-closed; abort before outputs):
  1. frozen-split verification for every requested split;
  2. embedding cache labels_sha256 == current labels SHA;
  3. presence x logreg AUROC reproduction within 1e-3 (kmer metrics for
     random/genome_clonal; embed_baseline paired CSVs for family/time);
  4. embedding x logreg AUROC reproduction within 1e-3 (family/time).

Outputs (results/stacking_v2/):
  stacking_metrics.csv    long format: split x species x drug x model x feature_set
  paired_delta.csv        one row per split x species x drug x model, five arms
                          + seven paired deltas with 95% CIs
  oof_predictions.csv.gz  per-seed OOF base probabilities for OK stacking cells
  layer2_weights.csv      level-2 coefficients/weights + OOF AUROCs per seed
  stacking_summary.md     criteria tables incl. A-path comparison
  (all get .sha256 sidecars; provenance in stacking_v2_provenance.json)

Usage (repo root): .venv/bin/python scripts/fusion_05_stacking.py
Run on win4070 for final numbers (rf-arm cross-machine drift contract).
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import platform
import time
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_G1 = REPO / "data/processed/audit_v3/g1_counts_with_clones.csv"
DEFAULT_GATE_KMER = REPO / "results/kmer_baseline/metrics.csv"
DEFAULT_GATE_FAMILY = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
DEFAULT_GATE_TIME = REPO / "results/embed_baseline/paired_delta_vs_presence_time.csv"
DEFAULT_FUSION_V2 = REPO / "results/fusion_v2/paired_delta.csv"
DEFAULT_OUT_DIR = REPO / "results/stacking_v2"

ALL_SPLITS = ("random", "genome_clonal", "family", "time")
MODEL_CHOICES = ("logreg", "rf", "xgb")
DEFAULT_SEEDS = (42, 43, 44)
N_BOOT = 10_000
GATE_TOL = 1e-3
OOF_N_SPLITS = 5
OOF_FOLD_SEED = 42
LAYER2_LR_SEED = 42
WAVG_GRID = np.linspace(0.0, 1.0, 101)
CHECKPOINT_NAME = "checkpoint_{split}_rows.csv.gz"
OOF_CHECKPOINT_NAME = "checkpoint_{split}_oof.csv.gz"
L2_CHECKPOINT_NAME = "checkpoint_{split}_layer2.csv.gz"

# Published A-path criteria counts (results/fusion_v2/fusion_summary.md, m4air),
# used only when the fusion_v2 paired_delta.csv is unavailable on this host.
A_PATH_PUBLISHED = {
    "family_rescue_total": 10,
    "family_rescue_held_concat": 3,
    "family_regression_concat": 4,
    "random_regression_concat": 1,
    "time_regression_concat": 0,
    "source": "cited from results/fusion_v2/fusion_summary.md (m4air, sklearn 1.9.1 arm64)",
}

CONCAT_SET = "presence+embedding"
ARMS = ("presence", "embedding", CONCAT_SET, "stacking_lr", "stacking_wavg")
STACK_ARMS = ("stacking_lr", "stacking_wavg")
DELTA_COMPARISONS = (
    ("embedding", "presence", "embedding_vs_presence"),
    (CONCAT_SET, "presence", "concat_vs_presence"),
    (CONCAT_SET, "embedding", "concat_vs_embedding"),
    ("stacking_lr", "presence", "stack_lr_vs_presence"),
    ("stacking_lr", "embedding", "stack_lr_vs_embedding"),
    ("stacking_lr", CONCAT_SET, "stack_lr_vs_concat"),
    ("stacking_wavg", "presence", "stack_wavg_vs_presence"),
)
G1_PASS_VERDICTS = ("PASS", "PASS+CLONE_WARNING")


class StackOOFError(RuntimeError):
    """OOF fold training degenerated (single-class fold train, etc.)."""


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def build_matrix(parts: dict[str, object], keys: tuple[str, ...]):
    """Concatenate selected feature blocks; single dense block stays dense."""
    from scipy import sparse

    if len(keys) == 1:
        return parts[keys[0]]
    return sparse.hstack(
        [parts[k] if sparse.issparse(parts[k]) else sparse.csr_matrix(parts[k])
         for k in keys], format="csr")


def oof_base_scores(m16, model: str, X, y_tr, groups, seeds: tuple[int, ...],
                    n_splits: int) -> dict[int, np.ndarray]:
    """Per-seed OOF probability column via StratifiedGroupKFold (leak-safe).

    Fold assignment uses a fixed seed so all model seeds share the same
    group folds; only the base-learner fit differs per model seed. A fold
    whose training portion is single-class cannot fit a calibrated base
    learner — raise StackOOFError (the cell is recorded fail-closed, never
    silently imputed).
    """
    from sklearn.model_selection import StratifiedGroupKFold

    oof: dict[int, np.ndarray] = {}
    for seed in seeds:
        col = np.full(len(y_tr), np.nan, dtype=np.float64)
        sgkf = StratifiedGroupKFold(n_splits=n_splits, shuffle=True,
                                    random_state=OOF_FOLD_SEED)
        for tr_idx, va_idx in sgkf.split(np.zeros(len(y_tr)), y_tr, groups):
            y_fold = y_tr[tr_idx]
            if len(set(y_fold)) < 2:
                raise StackOOFError(
                    f"{model} seed={seed}: single-class OOF fold train "
                    f"(n_R={int(y_fold.sum())}/{len(y_fold)})")
            clf = m16.get_model(model, seed)
            clf.fit(X[tr_idx], y_fold)
            proba = clf.predict_proba(X[va_idx])
            if proba.shape[1] != 2:
                raise StackOOFError(
                    f"{model} seed={seed}: OOF fold proba columns {proba.shape[1]} != 2")
            col[va_idx] = proba[:, 1]
        if not np.all(np.isfinite(col)):
            raise StackOOFError(f"{model} seed={seed}: incomplete OOF coverage")
        oof[seed] = col
    return oof


def fit_layer2_lr(oof_p: np.ndarray, oof_e: np.ndarray, y_tr):
    """Level-2 logistic regression on the two OOF probability columns."""
    from sklearn.linear_model import LogisticRegression

    z = np.column_stack([oof_p, oof_e])
    clf = LogisticRegression(max_iter=2000, random_state=LAYER2_LR_SEED)
    clf.fit(z, y_tr)
    return clf


def predict_layer2_lr(clf, p_p: np.ndarray, p_e: np.ndarray) -> np.ndarray:
    return clf.predict_proba(np.column_stack([p_p, p_e]))[:, 1]


def fit_layer2_wavg(m16, oof_p: np.ndarray, oof_e: np.ndarray, y_tr) -> float:
    """Convex weight on the presence OOF column maximizing OOF AUROC."""
    vals = np.array([
        m16.metric_fn("auroc", y_tr, w * oof_p + (1.0 - w) * oof_e)
        for w in WAVG_GRID])
    if not np.all(np.isfinite(vals)):
        raise StackOOFError("layer2 wavg: non-finite OOF AUROC on grid")
    maxima = np.flatnonzero(vals == vals.max())
    return float(WAVG_GRID[maxima[len(maxima) // 2]])


def predict_layer2_wavg(w: float, p_p: np.ndarray, p_e: np.ndarray) -> np.ndarray:
    return w * p_p + (1.0 - w) * p_e


def oof_fold_count(groups, y_tr) -> int:
    n_groups = len(set(groups))
    minority = int(min(np.sum(y_tr == 0), np.sum(y_tr == 1)))
    return max(2, min(OOF_N_SPLITS, n_groups, len(y_tr), minority))


def cell_rows(m16, m20, labels, sp, contract, species, drug, records, lookup,
              models, seeds, label_sha, dump_oof: bool) -> tuple[list[dict], list[dict], list[dict]]:
    """Five arms x every model for one split x species x drug cell."""
    from sklearn.feature_extraction import DictVectorizer

    cells = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
    tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
    te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
    y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
    y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
    summary = {
        "split": str(sp.get("split_name", contract.get("split", contract.get("name", "")))),
        "species": species,
        "drug": drug,
        "n_train": int(len(tr)),
        "n_test": int(len(te)),
        "n_train_R": int(y_tr.sum()),
        "n_test_R": int(y_te.sum()),
        "n_test_S": int(len(te) - y_te.sum()),
        "bootstrap_unit": str(contract.get("group_key", "")),
        "n_test_groups": len(set(sp["group_ids"][te])) if len(te) else 0,
        "labels_sha256": label_sha,
    }
    if len(tr) == 0 or len(te) == 0 or len(set(y_tr)) < 2:
        unavailable = [{**summary, "model": m, "feature_set": fs,
                        "status": "UNAVAILABLE_CLASS_COUNTS"}
                       for m in models for fs in ARMS]
        return unavailable, [], []

    tr_genomes = labels.iloc[tr].genome_id.tolist()
    te_genomes = labels.iloc[te].genome_id.tolist()
    # presence side: 16/21 per-cell DictVectorizer branch, verbatim.
    # The vocabulary is inventory-derived (binary values); fitting it on the
    # full train leaks no labels, and fold-val-only keys stay all-zero columns.
    vectorizer = DictVectorizer(sparse=True)
    x_p_tr = vectorizer.fit_transform([records.get(g, {}) for g in tr_genomes])
    x_p_te = vectorizer.transform([records.get(g, {}) for g in te_genomes])
    if x_p_tr.shape[1] == 0:
        raise ValueError(f"no presence training features in cell {species}/{drug}")
    x_e_tr, miss_tr = m20.feature_matrix(lookup, tr_genomes)
    x_e_te, miss_te = m20.feature_matrix(lookup, te_genomes)
    parts_tr = {"p": x_p_tr, "e": x_e_tr}
    parts_te = {"p": x_p_te, "e": x_e_te}
    groups_tr = sp["group_ids"][tr]
    groups_te = sp["group_ids"][te]
    test_two_class = len(set(y_te)) == 2
    n_splits = oof_fold_count(groups_tr, y_tr)

    # base arms (concat identical to fusion_04 presence+embedding fit)
    scores_by: dict[tuple[str, str], list[np.ndarray]] = {}
    for model in models:
        for fs_name, keys in (("presence", ("p",)), ("embedding", ("e",)),
                              (CONCAT_SET, ("p", "e"))):
            X_tr = build_matrix(parts_tr, keys)
            X_te = build_matrix(parts_te, keys)
            scores_by[(model, fs_name)] = m16._seed_scores(model, X_tr, y_tr, X_te, seeds)

    # stacking arms: OOF level-1 -> level-2 -> full-train base test probs
    stack_status: dict[str, str | None] = {m: None for m in models}
    stack_error: dict[str, str] = {}
    stack_scores: dict[tuple[str, str], list[np.ndarray]] = {}
    layer2_rows: list[dict] = []
    oof_rows: list[dict] = []
    for model in models:
        try:
            oof_p = oof_base_scores(m16, model, parts_tr["p"], y_tr, groups_tr, seeds, n_splits)
            oof_e = oof_base_scores(m16, model, parts_tr["e"], y_tr, groups_tr, seeds, n_splits)
        except StackOOFError as exc:
            stack_status[model] = "OOF_FAILED"
            stack_error[model] = str(exc)
            continue
        lr_clfs, wavg_ws = {}, {}
        stack_scores[(model, "stacking_lr")] = []
        stack_scores[(model, "stacking_wavg")] = []
        for i, seed in enumerate(seeds):
            p_p = scores_by[(model, "presence")][i]
            p_e = scores_by[(model, "embedding")][i]
            try:
                lr_clfs[seed] = fit_layer2_lr(oof_p[seed], oof_e[seed], y_tr)
                wavg_ws[seed] = fit_layer2_wavg(m16, oof_p[seed], oof_e[seed], y_tr)
            except StackOOFError as exc:
                stack_status[model] = "OOF_FAILED"
                stack_error[model] = str(exc)
                break
            stack_scores[(model, "stacking_lr")].append(
                predict_layer2_lr(lr_clfs[seed], p_p, p_e))
            stack_scores[(model, "stacking_wavg")].append(
                predict_layer2_wavg(wavg_ws[seed], p_p, p_e))
            clf = lr_clfs[seed]
            layer2_rows.append({
                **summary, "model": model, "seed": seed, "n_oof_splits": n_splits,
                "lr_intercept": float(clf.intercept_[0]),
                "lr_coef_presence": float(clf.coef_[0][0]),
                "lr_coef_embedding": float(clf.coef_[0][1]),
                "wavg_weight_presence": float(wavg_ws[seed]),
                "oof_auroc_presence": float(m16.metric_fn("auroc", y_tr, oof_p[seed])),
                "oof_auroc_embedding": float(m16.metric_fn("auroc", y_tr, oof_e[seed])),
                "oof_auroc_lr": float(m16.metric_fn(
                    "auroc", y_tr, predict_layer2_lr(clf, oof_p[seed], oof_e[seed]))),
                "oof_auroc_wavg": float(m16.metric_fn(
                    "auroc", y_tr, predict_layer2_wavg(wavg_ws[seed], oof_p[seed], oof_e[seed]))),
                "status": "OK",
            })
            if dump_oof:
                for j in range(len(tr)):
                    oof_rows.append({
                        "split": summary["split"], "species": species, "drug": drug,
                        "model": model, "seed": seed,
                        "labels_row": int(tr[j]), "genome_id": tr_genomes[j],
                        "group_id": str(groups_tr[j]), "y": int(y_tr[j]),
                        "oof_presence": float(oof_p[seed][j]),
                        "oof_embedding": float(oof_e[seed][j]),
                    })
        else:
            stack_status[model] = None  # loop completed without break
            continue
        # break path: partial layer2 rows for this model are dropped
        layer2_rows = [r for r in layer2_rows if not (r["model"] == model and r["split"] == summary["split"]
                                                      and r["species"] == species and r["drug"] == drug)]
        oof_rows = [r for r in oof_rows if not (r["model"] == model and r["split"] == summary["split"]
                                                and r["species"] == species and r["drug"] == drug)]
        stack_scores.pop((model, "stacking_lr"), None)
        stack_scores.pop((model, "stacking_wavg"), None)

    arm_scores: dict[tuple[str, str], list[np.ndarray]] = dict(scores_by)
    for model in models:
        for arm in STACK_ARMS:
            if (model, arm) in stack_scores:
                arm_scores[(model, arm)] = stack_scores[(model, arm)]

    arm_auroc: dict[tuple[str, str], float] = {}
    for model in models:
        for fs in ARMS:
            if (model, fs) not in arm_scores:
                arm_auroc[(model, fs)] = float("nan")
                continue
            arm_auroc[(model, fs)] = float(m16.metric_fn(
                "auroc", y_te, np.mean(np.stack(arm_scores[(model, fs)]), axis=0)))

    deltas: dict[tuple[str, str], tuple[float, float, float]] = {}
    for model in models:
        means = {fs: (np.mean(np.stack(arm_scores[(model, fs)]), axis=0)
                      if (model, fs) in arm_scores else None) for fs in ARMS}
        for a, b, tag in DELTA_COMPARISONS:
            if means.get(a) is None or means.get(b) is None:
                deltas[(model, tag)] = (float("nan"),) * 3
                continue
            deltas[(model, tag)] = tuple(
                float(v) for v in m16.paired_bootstrap_delta(
                    y_te, means[a], means[b], "auroc", n_boot=m16.N_BOOT,
                    seed=m16.BOOT_SEED, groups=groups_te))

    rows = []
    for model in models:
        oof_fail = stack_status.get(model) is not None
        for fs in ARMS:
            per_seed = [float(m16.metric_fn("auroc", y_te, s))
                        for s in arm_scores.get((model, fs), [])]
            if per_seed and len(per_seed) != len(seeds):
                raise ValueError(f"per-seed AUROCs ({len(per_seed)}) != seeds {seeds}")
            if fs in STACK_ARMS and oof_fail:
                status = "OOF_FAILED"
            elif fs in STACK_ARMS and not per_seed:
                status = "OOF_FAILED"
            else:
                status = "OK" if test_two_class else "SINGLE_CLASS_TEST"
            rows.append({
                **summary,
                "model": model,
                "feature_set": fs,
                "auroc": arm_auroc[(model, fs)],
                **({f"auroc_seed{s}": v for s, v in zip(seeds, per_seed)}
                   if per_seed else {}),
                "auroc_presence": arm_auroc[(model, "presence")],
                "auroc_embedding": arm_auroc[(model, "embedding")],
                "auroc_concat": arm_auroc[(model, CONCAT_SET)],
                "auroc_stacking_lr": arm_auroc[(model, "stacking_lr")],
                "auroc_stacking_wavg": arm_auroc[(model, "stacking_wavg")],
                "n_missing_embedding": int(miss_tr + miss_te),
                "n_oof_splits": n_splits if not oof_fail else 0,
                "oof_error": stack_error.get(model, ""),
                "status": status,
                **{f"delta_{tag}_{suffix}": deltas[(model, tag)][i]
                   for _a, _b, tag in DELTA_COMPARISONS
                   for i, suffix in enumerate(("point", "ci_lo", "ci_hi"))},
            })
    return rows, oof_rows, layer2_rows


def g1_pass_set(g1_path: Path) -> set[tuple[str, str]]:
    g1 = pd.read_csv(g1_path)
    ok = g1[g1.verdict.isin(G1_PASS_VERDICTS)]
    return set(zip(ok.species, ok.drug))


def presence_gate_kmer(frame: pd.DataFrame, ref_path: Path, tol: float) -> list[dict]:
    """random/genome_clonal: logreg presence mean-of-scores vs kmer metrics.csv."""
    ref = pd.read_csv(ref_path)
    ref = ref[(ref.model == "logreg") & (ref.status == "OK")
              & (ref.feature_mode == "presence")]
    ref = ref.set_index(["split", "species", "drug"])
    checks = []
    got = frame[(frame.feature_set == "presence") & (frame.model == "logreg")
                & (frame.status == "OK")]
    for _, row in got.iterrows():
        if row.split not in ("random", "genome_clonal"):
            continue
        key = (row.split, row.species, row.drug)
        if key not in ref.index:
            checks.append({"split": row.split, "species": row.species, "drug": row.drug,
                           "status": "MISSING_IN_REF"})
            continue
        delta = abs(float(row.auroc) - float(ref.loc[key, "auroc_mean"]))
        checks.append({"split": row.split, "species": row.species, "drug": row.drug,
                       "auroc_rerun": float(row.auroc),
                       "auroc_ref": float(ref.loc[key, "auroc_mean"]),
                       "abs_diff": delta, "pass": bool(delta <= tol)})
    return checks


def presence_embedding_gate_paired(frame: pd.DataFrame, ref_path: Path,
                                   split: str, tol: float) -> list[dict]:
    """family/time: logreg presence+embedding AUROC vs the existing paired CSV."""
    ref = pd.read_csv(ref_path)
    ref = ref[(ref.model == "logreg") & (ref.split == split)]
    ref = ref.set_index(["species", "drug"])
    checks = []
    got = frame[(frame.model == "logreg") & (frame.split == split)
                & (frame.status == "OK")]
    for _, row in got.iterrows():
        if row.feature_set not in ("presence", "embedding"):
            continue
        key = (row.species, row.drug)
        if key not in ref.index:
            checks.append({"split": split, "species": row.species, "drug": row.drug,
                           "status": "MISSING_IN_REF"})
            continue
        ref_presence = float(ref.loc[key, "auroc_presence"])
        ref_embedding = float(ref.loc[key, "auroc_embedding"])
        d_p = abs(float(row.auroc) - ref_presence) if row.feature_set == "presence" else None
        d_e = abs(float(row.auroc) - ref_embedding) if row.feature_set == "embedding" else None
        check = {"split": split, "species": row.species, "drug": row.drug,
                 "feature_set": row.feature_set,
                 "auroc_rerun": float(row.auroc),
                 "auroc_ref": ref_presence if row.feature_set == "presence" else ref_embedding,
                 "abs_diff": d_p if d_p is not None else d_e,
                 "pass": bool((d_p if d_p is not None else d_e) <= tol)}
        checks.append(check)
    return checks


def a_path_criteria(paired: pd.DataFrame | None) -> dict:
    """Recompute A-path criteria from fusion_v2 paired_delta, else cite published."""
    if paired is None:
        return dict(A_PATH_PUBLISHED, source_kind="published")
    ok = paired[paired.status.eq("OK")]
    fam = ok[ok.split.eq("family")]
    rescue = fam[fam.delta_embedding_vs_presence_ci_lo > 0]
    held = int((rescue.delta_fusion_vs_presence_ci_lo > 0).sum())
    return {
        "family_rescue_total": int(len(rescue)),
        "family_rescue_held_concat": held,
        "family_regression_concat": int((fam.delta_fusion_vs_presence_ci_hi < 0).sum()),
        "random_regression_concat": int(
            (ok[ok.split.eq("random")].delta_fusion_vs_presence_ci_hi < 0).sum()),
        "time_regression_concat": int(
            (ok[ok.split.eq("time")].delta_fusion_vs_presence_ci_hi < 0).sum()),
        "source": "recomputed in-run from results/fusion_v2/paired_delta.csv",
        "source_kind": "recomputed",
    }


def write_summary(paired: pd.DataFrame, g1: set[tuple[str, str]], out_md: Path,
                  args, a_path: dict) -> None:
    # Criteria rows include OOF_FAILED cells (fail-closed: an unverifiable
    # stacking cell can never count as held / no-drop); medians use OK rows.
    crit = paired[paired.status.isin(("OK", "OOF_FAILED"))]
    ok = paired[paired.status.eq("OK")]

    def cells_for(split: str, restrict_g1: bool = False) -> pd.DataFrame:
        sub = ok[ok.split.eq(split)]
        if restrict_g1 and len(sub):
            mask = sub.apply(lambda r: (r.species, r.drug) in g1, axis=1)
            sub = sub[mask]
        return sub

    def crit_cells_for(split: str, restrict_g1: bool = False) -> pd.DataFrame:
        sub = crit[crit.split.eq(split)]
        if restrict_g1 and len(sub):
            mask = sub.apply(lambda r: (r.species, r.drug) in g1, axis=1)
            sub = sub[mask]
        return sub

    lines = [
        "# Stacking 晚融合主表：presence ⊕ ESMC-600M OOF 融合（四折）",
        "",
        f"- 切分：frozen audit_v3 四折（labels sha `{args.label_sha[:16]}…`）；"
        f"第一层模型：logreg / rf / xgb（presence 与 embedding 两侧同族）；"
        f"OOF = StratifiedGroupKFold（folds={OOF_N_SPLITS}，组 = 合同 group_key："
        f"random/family/time=genome_id，genome_clonal=cluster_id，fold seed="
        f"{OOF_FOLD_SEED}）；第二层：stacking_lr（logreg 于两列 OOF 概率）与 "
        f"stacking_wavg（presence 权重 w 由 OOF AUROC 101 网格学得，平局取 argmax 中位），"
        f"均只见 OOF 不见测试集；seeds {args.seeds} mean-of-scores；"
        f"grouped paired bootstrap B={args.n_boot}（seed 42）。",
        "- 对照臂：presence-only、embedding-only、A 路朴素拼接 presence+embedding"
        "（与 fusion_04 同一 fit，本机 in-run 重算）；A 路判据数字另表引用 "
        f"{a_path['source']}。",
        f"- 质量闸：{'全部通过 (±%.0e)' % GATE_TOL if args.gate_all_pass else '存在不一致——见 provenance'}；"
        "四折 verified_split + 嵌入缓存 labels_sha 验签通过。",
        "",
        "## 五臂对比（AUROC 3-seed mean-of-scores；ΔCI 为 in-run paired bootstrap）",
        "",
    ]

    group_specs = [
        ("random 17 G1 PASS 格", "random", True),
        ("random 全部可评格", "random", False),
        ("genome_clonal 17 G1 PASS 格", "genome_clonal", True),
        ("genome_clonal 全部可评格", "genome_clonal", False),
        ("family 可评格（8 药 × 3 模型 = 24 格）", "family", False),
        ("time 可评格（13 药格 × 3 模型 = 39 格）", "time", False),
    ]
    lines += ["| 评测组 | 格数 | presence 中位 | embedding 中位 | concat 中位 | "
              "stack_lr 中位 | Δ(lr−presence) 中位 | 显著胜 | 显著负 | 点估计负 |",
              "|---|---|---|---|---|---|---|---|---|---|"]

    def verdict_line(sub: pd.DataFrame) -> dict | None:
        n = len(sub)
        if n == 0:
            return None
        d = sub.delta_stack_lr_vs_presence_point
        return {
            "n": n,
            "median_presence": float(sub.auroc_presence.median()),
            "median_embedding": float(sub.auroc_embedding.median()),
            "median_concat": float(sub.auroc_concat.median()),
            "median_lr": float(sub.auroc_stacking_lr.median()),
            "median_d": float(d.median()),
            "sig_win": int((sub.delta_stack_lr_vs_presence_ci_lo > 0).sum()),
            "sig_loss": int((sub.delta_stack_lr_vs_presence_ci_hi < 0).sum()),
            "neg_point": int((d < 0).sum()),
        }

    for name, split, restrict in group_specs:
        st = verdict_line(cells_for(split, restrict))
        if st is None:
            lines.append(f"| {name} | 0 | — | — | — | — | — | — | — | — |")
            continue
        lines.append(
            f"| {name} | {st['n']} | {st['median_presence']:.3f} "
            f"| {st['median_embedding']:.3f} | {st['median_concat']:.3f} "
            f"| {st['median_lr']:.3f} | {st['median_d']:+.3f} | {st['sig_win']} "
            f"| {st['sig_loss']} | {st['neg_point']} |")

    # ---------------------------------------------------------- criterion 1
    fam = crit[crit.split.eq("family")]
    rescue = fam[fam.delta_embedding_vs_presence_ci_lo > 0]
    rescue_cells = set(zip(rescue.species, rescue.drug, rescue.model))
    held_lr = {(r.species, r.drug, r.model)
               for _, r in rescue.iterrows() if r.delta_stack_lr_vs_presence_ci_lo > 0}
    held_wa = {(r.species, r.drug, r.model)
               for _, r in rescue.iterrows() if r.delta_stack_wavg_vs_presence_ci_lo > 0}
    fam_losses_lr = fam[fam.delta_stack_lr_vs_presence_ci_hi < 0]
    fam_losses_wa = fam[fam.delta_stack_wavg_vs_presence_ci_hi < 0]
    c1_total = len(rescue_cells)
    c1_pass = (len(held_lr) == c1_total and len(fam_losses_lr) == 0 and c1_total > 0)

    lines += [
        "",
        "## 判据 1：family 救援保持（24 格）",
        "",
        f"- 定义：R = embedding 对 presence 显著翻盘格（in-run ΔCI_lo>0，计数 "
        f"**{c1_total}/24**，与 A 路 10/24 对照）。救援保持 ⇔ R 内 stack_lr 对 "
        f"presence 仍显著翻盘**全部保持**且 24 格内无显著回退（ΔCI_hi<0 计 0）；"
        f"OOF_FAILED 格按丢失计（fail-closed）。",
        f"- R 内保持：stack_lr **{len(held_lr)}/{c1_total}**，stack_wavg "
        f"**{len(held_wa)}/{c1_total}**；显著回退：stack_lr "
        f"{len(fam_losses_lr)} 格，stack_wavg {len(fam_losses_wa)} 格；"
        f"family OOF_FAILED 格：{int((fam.status == 'OOF_FAILED').sum())}。",
        f"- **判据 1 结论：{'成立' if c1_pass else '不成立'}**",
        "",
    ]
    if rescue_cells:
        lines.append("R 格明细（species / drug / model：presence / embedding / concat / "
                     "stack_lr / stack_wavg，stack_lr ΔCI）：")
        for s, d_, m in sorted(rescue_cells):
            row = fam[(fam.species == s) & (fam.drug == d_) & (fam.model == m)].iloc[0]
            mark = "保持" if (s, d_, m) in held_lr else "丢失"
            lines.append(
                f"- {s} / {d_} / {m}: {row.auroc_presence:.3f} / {row.auroc_embedding:.3f}"
                f" / {row.auroc_concat:.3f} / {row.auroc_stacking_lr:.3f}"
                f" / {row.auroc_stacking_wavg:.3f}；stack_lr Δ="
                f"{row.delta_stack_lr_vs_presence_point:+.3f} "
                f"[{row.delta_stack_lr_vs_presence_ci_lo:+.3f}, "
                f"{row.delta_stack_lr_vs_presence_ci_hi:+.3f}] — {mark}")

    # ---------------------------------------------------------- criterion 2
    rand17 = crit_cells_for("random", True)
    time_c = crit_cells_for("time", False)
    rand_loss = rand17[rand17.delta_stack_lr_vs_presence_ci_hi < 0]
    time_loss = time_c[time_c.delta_stack_lr_vs_presence_ci_hi < 0]
    rand_loss_wa = rand17[rand17.delta_stack_wavg_vs_presence_ci_hi < 0]
    time_loss_wa = time_c[time_c.delta_stack_wavg_vs_presence_ci_hi < 0]
    rand_oof_fail = int((rand17.status == "OOF_FAILED").sum())
    time_oof_fail = int((time_c.status == "OOF_FAILED").sum())
    c2_pass = (len(rand_loss) == 0 and len(time_loss) == 0
               and rand_oof_fail == 0 and time_oof_fail == 0
               and len(rand17) > 0 and len(time_c) > 0)
    lines += [
        "",
        "## 判据 2：random / time 不掉于 presence（random 17 G1 PASS 格 + time 可评格）",
        "",
        "- 定义：不掉点 ⇔ stack_lr 对 presence 无显著回退格（ΔCI_hi<0 计 0）"
        "且无 OOF_FAILED 格（fail-closed：不可评即不通过）同时覆盖 random 17 G1 "
        "PASS 格与 time 全部可评格；点估计负格数与 Δ 中位作为上下文。",
        f"- random 17 格（{len(rand17)} 模型格）：stack_lr 显著回退 "
        f"**{len(rand_loss)}**（stack_wavg {len(rand_loss_wa)}），OOF_FAILED "
        f"{rand_oof_fail}，"
        f"点估计负 {int((rand17.delta_stack_lr_vs_presence_point < 0).sum())}/"
        f"{len(rand17)}，Δ 中位 "
        f"{float(rand17.delta_stack_lr_vs_presence_point.median()):+.3f}。",
        f"- time 可评格（{len(time_c)} 格）：stack_lr 显著回退 **{len(time_loss)}**"
        f"（stack_wavg {len(time_loss_wa)}），OOF_FAILED {time_oof_fail}，点估计负 "
        f"{int((time_c.delta_stack_lr_vs_presence_point < 0).sum())}/{len(time_c)}，"
        f"Δ 中位 {float(time_c.delta_stack_lr_vs_presence_point.median()):+.3f}。",
        f"- **判据 2 结论：{'成立' if c2_pass else '不成立'}**",
    ]
    for tag_name, loss_frame in (("random", rand_loss), ("time", time_loss)):
        if len(loss_frame):
            lines.append(f"- {tag_name} stack_lr 显著回退明细：")
            for _, r in loss_frame.iterrows():
                lines.append(
                    f"  - {r.species} / {r.drug} / {r.model}: stack_lr "
                    f"{r.auroc_stacking_lr:.3f} vs presence {r.auroc_presence:.3f}，"
                    f"Δ={r.delta_stack_lr_vs_presence_point:+.3f} "
                    f"[{r.delta_stack_lr_vs_presence_ci_lo:+.3f}, "
                    f"{r.delta_stack_lr_vs_presence_ci_hi:+.3f}]")

    # ---------------------------------------------------------- A-path table
    lines += [
        "",
        "## 与 A 路（朴素拼接 fusion_v2）对比",
        "",
        "| 判据指标 | A 路 concat（fusion_v2，m4air 产） | stacking_lr（本机 in-run） | "
        "stacking_wavg（本机 in-run） |",
        "|---|---|---|---|",
        f"| family 救援保持 | {a_path['family_rescue_held_concat']}"
        f"/{a_path['family_rescue_total']} | {len(held_lr)}/{c1_total} | "
        f"{len(held_wa)}/{c1_total} |",
        f"| family 显著回退格 | {a_path['family_regression_concat']} | "
        f"{len(fam_losses_lr)} | {len(fam_losses_wa)} |",
        f"| random（全可评格）显著回退格 | {a_path['random_regression_concat']} | "
        f"{int((crit[crit.split.eq('random')].delta_stack_lr_vs_presence_ci_hi < 0).sum())} | "
        f"{int((crit[crit.split.eq('random')].delta_stack_wavg_vs_presence_ci_hi < 0).sum())} |",
        f"| time 显著回退格 | {a_path['time_regression_concat']} | "
        f"{len(time_loss)} | {len(time_loss_wa)} |",
        "",
        f"- A 路数字来源：{a_path['source']}。random 列口径差异注记：A 路引用值按"
        "fusion_summary.md 的随机全可评格口径；本机 random 17 G1 格回退见判据 2。",
        "- 本机 concat 臂为 4070 in-run 重算，rf 格与 m4 产物可能有跨机树拟合漂移"
        "（logreg/xgb 闸内一致）；A 路引用数字不改。",
    ]

    # ------------------------------------------------------ stacking vs concat
    lines += [
        "",
        "## stack_lr vs concat / vs embedding（上下文，非判据）",
        "",
    ]
    for name, split, restrict in group_specs:
        sub = cells_for(split, restrict)
        if len(sub) == 0:
            continue
        d_lc = sub.delta_stack_lr_vs_concat_point
        d_le = sub.delta_stack_lr_vs_embedding_point
        lines.append(
            f"- {name}：Δ(lr−concat) 中位 {float(d_lc.median()):+.3f}，"
            f"显著胜 {int((sub.delta_stack_lr_vs_concat_ci_lo > 0).sum())}，"
            f"显著负 {int((sub.delta_stack_lr_vs_concat_ci_hi < 0).sum())}；"
            f"Δ(lr−embedding) 中位 {float(d_le.median()):+.3f}，"
            f"显著胜 {int((sub.delta_stack_lr_vs_embedding_ci_lo > 0).sum())}，"
            f"显著负 {int((sub.delta_stack_lr_vs_embedding_ci_hi < 0).sum())}")

    oof_fail = paired[paired.status.eq("OOF_FAILED")]
    lines += [
        "",
        "## 异常与口径备注",
        "",
        f"- OOF 失败格（OOF_FAILED，stacking 臂不参与判据）：{len(oof_fail)}；"
        "明细见 paired_delta.csv 的 oof_error 列。",
        "- 层 2 权重/系数与 OOF AUROC 见 layer2_weights.csv；完整 OOF 概率见 "
        "oof_predictions.csv.gz。词表在全训练集上拟合（inventory 派生、二值、"
        "无标签泄漏），折内仅模型拟合分组。",
        "- genome_clonal 的 bootstrap 单位为 cluster_id，其余三折为 genome_id——"
        "与 16/21/fusion_04 一致。",
        "- 判据完整格级数字见 paired_delta.csv；机器署名与 sha 见 "
        "stacking_v2_provenance.json。未做 git commit；experiments/LOG.md 未写"
        "（按任务要求）。",
        "",
    ]
    out_md.write_text("\n".join(lines) + "\n")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--g1", type=Path, default=DEFAULT_G1)
    ap.add_argument("--gate-kmer", type=Path, default=DEFAULT_GATE_KMER)
    ap.add_argument("--gate-family", type=Path, default=DEFAULT_GATE_FAMILY)
    ap.add_argument("--gate-time", type=Path, default=DEFAULT_GATE_TIME)
    ap.add_argument("--fusion-v2", type=Path, default=DEFAULT_FUSION_V2)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--splits", default=",".join(ALL_SPLITS))
    ap.add_argument("--drugs")
    ap.add_argument("--models", default=",".join(MODEL_CHOICES))
    ap.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--gate-tol", type=float, default=GATE_TOL)
    ap.add_argument("--no-oof-dump", action="store_true",
                    help="skip writing per-seed OOF probability rows")
    ap.add_argument("--no-resume", action="store_true",
                    help="ignore per-split checkpoints and recompute everything")
    args = ap.parse_args(argv)
    if args.n_boot != N_BOOT:
        raise SystemExit(f"n_boot must stay {N_BOOT} (pre-registered contract)")
    if tuple(int(s) for s in args.seeds.split(",")) != DEFAULT_SEEDS:
        raise SystemExit(f"seeds must stay {DEFAULT_SEEDS} (pre-registered contract)")

    t0 = time.time()
    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    args.label_sha = label_sha
    models = tuple(args.models.split(","))
    seeds = tuple(int(s) for s in args.seeds.split(","))
    splits = tuple(args.splits.split(","))
    if set(models) - set(MODEL_CHOICES):
        raise SystemExit("unknown model")
    if set(splits) - set(ALL_SPLITS):
        raise SystemExit("unknown split")
    if not args.features.is_file():
        raise SystemExit(f"feature cache not found: {args.features}")

    # fail-closed: verify every requested split before any training
    for name in splits:
        m16.verified_split(args.splits_dir / (name + ".npz"), labels, label_sha)

    lookup, feat_prov = m20.load_feature_lookup(args.features)
    cached_label_sha = feat_prov.get("labels_sha256")
    if cached_label_sha != label_sha:
        raise SystemExit(
            f"stale feature cache: labels_sha256 {cached_label_sha!r} != current {label_sha!r}")

    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    drugs = args.drugs.split(",") if args.drugs else sorted(labels.drug.unique())

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    rows: list[dict] = []
    oof_all: list[dict] = []
    l2_all: list[dict] = []
    for split in splits:
        ck_rows = out_dir / CHECKPOINT_NAME.format(split=split)
        if ck_rows.is_file() and not args.no_resume:
            part = pd.read_csv(ck_rows)
            rows.extend(part.to_dict("records"))
            ck_oof = out_dir / OOF_CHECKPOINT_NAME.format(split=split)
            if ck_oof.is_file():
                oof_all.extend(pd.read_csv(ck_oof).to_dict("records"))
            ck_l2 = out_dir / L2_CHECKPOINT_NAME.format(split=split)
            if ck_l2.is_file():
                l2_all.extend(pd.read_csv(ck_l2).to_dict("records"))
            print(f"[stacking-v2] split={split} resumed from checkpoint "
                  f"({len(part)} rows)", flush=True)
            continue
        sp, contract = m16.verified_split(
            args.splits_dir / (split + ".npz"), labels, label_sha)
        sp = dict(sp)
        sp["split_name"] = split
        split_rows: list[dict] = []
        split_oof: list[dict] = []
        split_l2: list[dict] = []
        for species in sorted(labels.species.unique()):
            for drug in drugs:
                r, o, l2 = cell_rows(
                    m16, m20, labels, sp, contract, species, drug, records,
                    lookup, models, seeds, label_sha, dump_oof=not args.no_oof_dump)
                split_rows.extend(r)
                split_oof.extend(o)
                split_l2.extend(l2)
        rows.extend(split_rows)
        oof_all.extend(split_oof)
        l2_all.extend(split_l2)
        pd.DataFrame(split_rows).to_csv(ck_rows, index=False, compression="gzip")
        if split_oof:
            pd.DataFrame(split_oof).to_csv(
                out_dir / OOF_CHECKPOINT_NAME.format(split=split), index=False,
                compression="gzip")
        if split_l2:
            pd.DataFrame(split_l2).to_csv(
                out_dir / L2_CHECKPOINT_NAME.format(split=split), index=False,
                compression="gzip")
        print(f"[stacking-v2] split={split} done at {time.time() - t0:.0f}s "
              f"({len(split_rows)} rows, {len(split_oof)} oof)", flush=True)

    frame = pd.DataFrame(rows)

    # quality gates (fail-closed) — base arms only; stacking has no prior artifact
    gate: dict[str, list[dict]] = {}
    gate["presence_kmer_random_clonal"] = presence_gate_kmer(
        frame, args.gate_kmer, args.gate_tol)
    gate["presence_family"] = [
        c for c in presence_embedding_gate_paired(
            frame, args.gate_family, "family", args.gate_tol)
        if c.get("feature_set") == "presence"]
    gate["embedding_family"] = [
        c for c in presence_embedding_gate_paired(
            frame, args.gate_family, "family", args.gate_tol)
        if c.get("feature_set") == "embedding"]
    gate["presence_time"] = [
        c for c in presence_embedding_gate_paired(
            frame, args.gate_time, "time", args.gate_tol)
        if c.get("feature_set") == "presence"]
    gate["embedding_time"] = [
        c for c in presence_embedding_gate_paired(
            frame, args.gate_time, "time", args.gate_tol)
        if c.get("feature_set") == "embedding"]
    failed = {k: [c for c in v if not c.get("pass", False)]
              for k, v in gate.items()}
    failed = {k: v for k, v in failed.items() if v}
    args.gate_all_pass = not failed
    if failed:
        raise SystemExit(f"reproduction gates FAILED: {json.dumps(failed, default=str)[:2000]}")

    metrics_cols = [
        "split", "species", "drug", "n_train", "n_test", "n_train_R", "n_test_R",
        "n_test_S", "bootstrap_unit", "n_test_groups", "labels_sha256",
        "model", "feature_set", "auroc",
        *[f"auroc_seed{s}" for s in seeds],
        "auroc_presence", "auroc_embedding", "auroc_concat",
        "auroc_stacking_lr", "auroc_stacking_wavg",
        "n_missing_embedding", "n_oof_splits", "oof_error", "status",
    ]
    frame.reindex(columns=metrics_cols).to_csv(out_dir / "stacking_metrics.csv", index=False)

    paired_cols = [
        "split", "species", "drug", "n_train", "n_test", "n_train_R", "n_test_R",
        "n_test_S", "bootstrap_unit", "n_test_groups", "labels_sha256",
        "model", "status", "oof_error",
        "auroc_presence", "auroc_embedding", "auroc_concat",
        "auroc_stacking_lr", "auroc_stacking_wavg",
        *[f"delta_{tag}_{suffix}"
          for _a, _b, tag in DELTA_COMPARISONS
          for suffix in ("point", "ci_lo", "ci_hi")],
    ]
    paired = frame[frame.feature_set.eq("stacking_lr")][paired_cols].copy()
    paired.to_csv(out_dir / "paired_delta.csv", index=False)

    if oof_all:
        oof_frame = pd.DataFrame(oof_all)
        oof_frame.to_csv(out_dir / "oof_predictions.csv.gz", index=False,
                         compression="gzip", float_format="%.6f")
    if l2_all:
        l2_frame = pd.DataFrame(l2_all)
        l2_frame.to_csv(out_dir / "layer2_weights.csv", index=False,
                        float_format="%.6f")

    a_path_paired = None
    if args.fusion_v2.is_file():
        a_path_paired = pd.read_csv(args.fusion_v2)
    a_path = a_path_criteria(a_path_paired)

    g1_set = g1_pass_set(args.g1)
    write_summary(paired, g1_set, out_dir / "stacking_summary.md", args, a_path)

    provenance = {
        "labels_sha256": label_sha,
        "labels": str(args.labels),
        "splits_dir": str(args.splits_dir),
        "splits_npz_sha256": {s: sha256_file(args.splits_dir / (s + ".npz")) for s in splits},
        "inventory": str(args.inventory),
        "inventory_sha256": sha256_file(args.inventory),
        "features": str(args.features),
        "features_sha256": sha256_file(args.features),
        "features_cache_sha256": feat_prov.get("sha256", ""),
        "features_dim": feat_prov.get("dim"),
        "arms": list(ARMS),
        "models": args.models,
        "seeds": args.seeds,
        "n_boot": N_BOOT,
        "oof": {
            "cv": "StratifiedGroupKFold",
            "n_splits_max": OOF_N_SPLITS,
            "fold_seed": OOF_FOLD_SEED,
            "groups": ("split contract group_key (genome_id; cluster_id on "
                       "genome_clonal)"),
            "vocab_note": ("presence DictVectorizer fit on full train; inventory-"
                           "derived binary vocabulary, no label leakage"),
        },
        "layer2": {
            "stacking_lr": f"LogisticRegression(max_iter=2000, random_state={LAYER2_LR_SEED})",
            "stacking_wavg": ("w*presence + (1-w)*embedding, w in grid(101) maximizing "
                              "OOF AUROC, ties -> median argmax"),
        },
        "bootstrap": ("grouped paired (16.paired_bootstrap_delta, seed=42, "
                      "unit=contract group_key: genome_id except genome_clonal=cluster_id)"),
        "delta_definition": ("AUROC_arm_a - AUROC_arm_b on the in-run 3-seed "
                             "mean-of-scores of the same test rows"),
        "delta_comparisons": [t for _a, _b, t in DELTA_COMPARISONS],
        "sample_unit": "genome_id x drug",
        "gates": gate,
        "gate_tol": args.gate_tol,
        "g1_pass_cells": sorted([list(c) for c in g1_set]),
        "a_path_citation": a_path,
        "host": platform.node(),
        "python": platform.python_version(),
        "elapsed_s": round(time.time() - t0, 1),
        "script": str(Path(__file__).resolve()),
        "script_sha256": sha256_file(Path(__file__).resolve()),
    }
    (out_dir / "stacking_v2_provenance.json").write_text(
        json.dumps(provenance, indent=2) + "\n")

    products = ["stacking_metrics.csv", "paired_delta.csv", "layer2_weights.csv",
                "stacking_summary.md", "stacking_v2_provenance.json"]
    if oof_all:
        products.append("oof_predictions.csv.gz")
    for name in products:
        p = out_dir / name
        (out_dir / (name + ".sha256")).write_text(f"{sha256_file(p)}  {name}\n")

    n_ok = int((frame.status == "OK").sum())
    n_oof_fail = int((frame.status == "OOF_FAILED").sum())
    print(f"[stacking-v2] {len(frame)} rows ({n_ok} OK, {n_oof_fail} OOF_FAILED) "
          f"-> {out_dir}; elapsed {time.time() - t0:.0f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
