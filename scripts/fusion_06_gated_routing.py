#!/usr/bin/env python3
"""Task-A3 novelty-gated routing: OOF-learned hard/soft routers (five arms).

A/A2 showed unconditional fusion fails both criteria (naive concat keeps only
3/10 family rescues with 4 regressions; stacking_lr keeps 3/10). The rescue
decomposition (results/rescue_decomposition) and the era-matched controlled
experiment (results/era_matched) both point at a conditional alternative:
route per test genome by GENE novelty — presence when in-distribution,
embedding when novel-family genes are detected.

Gate features (per test genome, per cell; vocabulary = the cell's train
inventory keys, identical to the presence DictVectorizer vocabulary):
  frac_oov           fraction of the genome's feature keys outside the vocab
  n_oov              count of OOV keys
  novel_family_frac  fraction of keys whose gene family has no member in the
                     train vocabulary (primary gate scalar: family-level
                     novelty is the rescue driver per rescue_decomposition)
  n_novel_family     count of novel-family keys
  emb_cos_dist_nn    1 - max cosine similarity to capped train embeddings
                     (deterministic stride cap EMB_NN_CAP; diagnostic only)
  emb_cos_dist_mean  1 - cosine similarity to the train mean embedding
                     (diagnostic only)

Hard router: threshold t on novel_family_frac is learned per cell x model x
seed by maximizing OOF routed AUROC over a fixed grid (unique OOF novelty
values, midpoints, and all-presence / all-embedding sentinels); ties -> the
SMALLEST t. If that smallest argmax threshold is inactive on OOF (routes no
OOF genome, i.e. presence is OOF-optimal and no active threshold ties it),
fall back to the pre-registered default t = 0 — "any detected gene novelty
routes to embedding". The fallback generalizes the degenerate all-zero case:
without it, the ~0.2% of train genomes whose fold-train vocab misses a rare
chromosomal gene family (novel_family_frac 0.2-0.33) sit above the entire
family test-novelty bulk and pin t at 0.2-0.5, making the router inert on
exactly the split it must rescue (observed in the local logreg pipeline
smoke; rule frozen before the final win4070 run). OOF novelty is computed
w.r.t. each fold's train vocab (full-train vocab would make every train
genome zero-OOV by construction).

Soft router: the same t, continuous weight w = 1 - exp(-K * max(nov - t, 0))
with fixed K = SOFT_K; blended score (1-w)*presence + w*embedding.

Protocol otherwise mirrors fusion_05 (logreg/rf/xgb, seeds 42/43/44,
StratifiedGroupKFold OOF, grouped paired bootstrap B=10,000 seed 42, unit =
contract group_key). Extra arm: family_era_matched from
data/processed/splits_era_matched (the B2 controlled split), gated against
results/era_matched/paired_delta_era_matched.csv.

Quality gates (fail-closed; abort before outputs):
  1. frozen-split verification for every requested split;
  2. embedding cache labels_sha256 == current labels SHA;
  3. presence x logreg AUROC reproduction within 1e-3 (kmer metrics for
     random/genome_clonal; embed_baseline paired CSVs for family/time);
  4. embedding x logreg AUROC reproduction within 1e-3 (family/time);
  5. presence/embedding x logreg AUROC reproduction within 1e-3 on
     family_era_matched vs results/era_matched/paired_delta_era_matched.csv.

Criteria (same definitions as A/A2):
  1. family rescue keep — of the cells where embedding significantly beats
     presence (in-run delta CI_lo>0), how many hard/soft routes still
     significantly beat presence; target >= concat's 3/10, ideal 10/10.
  2. random/time no-drop — zero significant route-vs-presence regressions
     (delta CI_hi<0) on random 17 G1-PASS cells and all time OK cells.
A/A2 numbers are cited from results/fusion_v2 and results/stacking_v2
paired CSVs (recomputed in-run from those files; never modified).

Outputs (results/gated_routing/):
  routing_definition.json     gate features + router protocol (this contract)
  paired_delta.csv            one row per split x species x drug x model,
                              four arms + five paired deltas with 95% CIs
  routing_thresholds.csv      learned t per cell x model x seed + OOF stats
  novelty_test_features.csv.gz per test genome gate features (all splits)
  gated_routing_summary.md    criteria tables incl. A/A2 and era-matched
  (all get .sha256 sidecars; provenance in gated_routing_provenance.json)

Pure-logic helpers (threshold grid/learning, soft weight, novelty features)
are exercised by tests/test_gated_routing.py via the ``--self-check``
subprocess (era_matched_eval precedent; test_ci_hygiene whitelist untouched).

Usage (repo root): .venv/bin/python scripts/fusion_06_gated_routing.py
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
DEFAULT_ERA_SPLITS_DIR = REPO / "data/processed/splits_era_matched"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_G1 = REPO / "data/processed/audit_v3/g1_counts_with_clones.csv"
DEFAULT_GATE_KMER = REPO / "results/kmer_baseline/metrics.csv"
DEFAULT_GATE_FAMILY = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
DEFAULT_GATE_TIME = REPO / "results/embed_baseline/paired_delta_vs_presence_time.csv"
DEFAULT_GATE_ERA = REPO / "results/era_matched/paired_delta_era_matched.csv"
DEFAULT_FUSION_V2 = REPO / "results/fusion_v2/paired_delta.csv"
DEFAULT_STACKING_V2 = REPO / "results/stacking_v2/paired_delta.csv"
DEFAULT_OUT_DIR = REPO / "results/gated_routing"

FROZEN_SPLITS = ("random", "genome_clonal", "family", "time")
ERA_SPLITS = ("family_era_matched",)
ALL_SPLITS = FROZEN_SPLITS + ERA_SPLITS
MODEL_CHOICES = ("logreg", "rf", "xgb")
DEFAULT_SEEDS = (42, 43, 44)
N_BOOT = 10_000
GATE_TOL = 1e-3
OOF_N_SPLITS = 5
OOF_FOLD_SEED = 42
GATE_SCALAR = "novel_family_frac"
SOFT_K = 20.0
EMB_NN_CAP = 2048
CHECKPOINT_NAME = "checkpoint_{split}_rows.csv.gz"
TH_CHECKPOINT_NAME = "checkpoint_{split}_thresholds.csv.gz"
FEAT_CHECKPOINT_NAME = "checkpoint_{split}_novelty.csv.gz"

# Published A / A2 criteria counts (fusion_summary.md / stacking_summary.md),
# used only when the paired CSVs are unavailable on this host. Random counts
# are given in both scopes: _g1 = 17 G1-PASS cells (both summaries' 判据 2),
# bare = all evaluable random cells (stacking_summary 对照表 A 路 = 2).
A_PATH_PUBLISHED = {
    "family_rescue_total": 10,
    "family_rescue_held_concat": 3,
    "family_regression_concat": 4,
    "random_regression_concat_g1": 1,
    "random_regression_concat": 2,
    "time_regression_concat": 0,
    "source": ("cited from results/fusion_v2/fusion_summary.md (G1 scope) "
               "+ stacking_summary.md 对照表 (all-scope)"),
}
A2_PATH_PUBLISHED = {
    "family_rescue_total": 10,
    "family_rescue_held_stack_lr": 3,
    "family_regression_stack_lr": 4,
    "random_regression_stack_lr_g1": 1,
    "random_regression_stack_lr": 4,
    "time_regression_stack_lr": 0,
    "source": "cited from results/stacking_v2/stacking_summary.md",
}

ARMS = ("presence", "embedding", "route_hard", "route_soft")
ROUTE_ARMS = ("route_hard", "route_soft")
DELTA_COMPARISONS = (
    ("embedding", "presence", "embedding_vs_presence"),
    ("route_hard", "presence", "route_hard_vs_presence"),
    ("route_soft", "presence", "route_soft_vs_presence"),
    ("route_hard", "embedding", "route_hard_vs_embedding"),
    ("route_soft", "embedding", "route_soft_vs_embedding"),
)
G1_PASS_VERDICTS = ("PASS", "PASS+CLONE_WARNING")


class RouteOOFError(RuntimeError):
    """OOF fold training or threshold learning degenerated (fail-closed)."""


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ---------------------------------------------------------------------------
# Pure-logic helpers (exercised by --self-check; no artifact reads)
# ---------------------------------------------------------------------------


def novelty_features_for_genome(
    keys: set[str], vocab: set[str], family_columns: dict[str, str],
    train_families: set[str],
) -> dict[str, float]:
    """Gene-side novelty features for one genome against one train vocabulary.

    ``novel_family_frac`` is the primary gate scalar (family-level novelty;
    rescue_decomposition + era_matched). OOV here is a pure set difference on
    inventory-derived feature keys — no labels involved.
    """
    oov = keys - vocab
    n = len(keys)
    novel = 0
    for key in oov:
        fam = key_to_family_local(key, family_columns)
        if fam not in train_families:
            novel += 1
    return {
        "n_oov": float(len(oov)),
        "frac_oov": (len(oov) / n) if n else 0.0,
        "n_novel_family": float(novel),
        "novel_family_frac": (novel / n) if n else 0.0,
    }


def key_to_family_local(key: str, family_columns: dict[str, str]) -> str:
    """Delegate to experiments/rescue_decomposition.key_to_family semantics."""
    return key_to_family_impl(key, family_columns)


# Bound at import time by main/self_check after loading rescue_decomposition;
# the local shim keeps the pure-logic surface importable for self-check.
def _identity_family(key: str, family_columns: dict[str, str]) -> str:
    kind, _, symbol = key.partition(":")
    annotated = family_columns.get(key, "OTHER")
    if annotated and annotated != "OTHER":
        return annotated
    if kind == "chromosomal_point":
        return "CHR:" + symbol.split("_", 1)[0]
    return "OTHER"


key_to_family_impl = _identity_family


def bind_key_to_family(func) -> None:
    global key_to_family_impl
    key_to_family_impl = func


def threshold_grid(nov: np.ndarray) -> np.ndarray:
    """Candidate thresholds: sentinels + unique OOF novelty values + midpoints.

    Routed set {nov > t} only changes at unique values, so midpoints just
    duplicate neighbouring routed sets; they are kept so the grid is explicit
    about the open/closed boundary (nov > t, equality -> presence).
    """
    vals = np.unique(np.asarray(nov, dtype=float))
    vals = vals[np.isfinite(vals)]
    if len(vals) == 0:
        return np.array([-1.0, 2.0])
    mids = (vals[:-1] + vals[1:]) / 2.0 if len(vals) > 1 else np.empty(0)
    return np.unique(np.concatenate([[-1.0], vals, mids, [2.0]]))


def learn_threshold(y_tr, oof_p, oof_e, nov, auroc_fn) -> tuple[float, dict]:
    """Maximize OOF routed AUROC over the grid; ties -> smallest active t.

    Active = routes at least one OOF genome to the embedding arm
    (t < max(nov)). If the smallest argmax threshold is inactive — presence
    is OOF-optimal and no active threshold ties it — fall back to the
    pre-registered default t = 0 ('any detected gene novelty routes to
    embedding', the rescue-decomposition default). Without the fallback the
    rare fold-unseen-family train genomes (novel_family_frac 0.2-0.33,
    ~0.2% of OOF rows) pin t above the family test-novelty bulk and the
    router never fires on the rescue split.
    """
    grid = threshold_grid(nov)
    aucs = np.array([
        auroc_fn(y_tr, np.where(nov > t, oof_e, oof_p)) for t in grid])
    if not np.all(np.isfinite(aucs)):
        raise RouteOOFError("non-finite OOF AUROC on threshold grid")
    best = float(aucs.max())
    argmax = grid[aucs == best]
    nov_max = float(np.max(nov))
    t_smallest = float(argmax.min())
    if t_smallest < nov_max:
        t, t_source = t_smallest, "argmax_smallest"
    else:
        t, t_source = 0.0, "default_zero"
    stats = {
        "t": t,
        "t_source": t_source,
        "oof_auroc_best": best,
        "oof_auroc_presence": float(auroc_fn(y_tr, oof_p)),
        "oof_auroc_embedding": float(auroc_fn(y_tr, oof_e)),
        "oof_novelty_min": float(np.min(nov)),
        "oof_novelty_max": nov_max,
        "oof_novelty_mean": float(np.mean(nov)),
        "oof_frac_novelty_gt_0": float(np.mean(nov > 0)),
        "n_grid": int(len(grid)),
        "n_argmax": int(len(argmax)),
    }
    return t, stats


def soft_weight(nov: np.ndarray, t: float, k: float = SOFT_K) -> np.ndarray:
    """w = 1 - exp(-k * max(nov - t, 0)); continuous, w(t) = 0, monotone."""
    nov = np.asarray(nov, dtype=float)
    return 1.0 - np.exp(-k * np.maximum(nov - t, 0.0))


def route_scores(p_p: np.ndarray, p_e: np.ndarray, nov: np.ndarray,
                 t: float) -> tuple[np.ndarray, np.ndarray]:
    hard = np.where(nov > t, p_e, p_p)
    w = soft_weight(nov, t)
    soft = (1.0 - w) * p_p + w * p_e
    return hard, soft


def emb_cosine_block(x_ref: np.ndarray, x_query: np.ndarray) -> dict[str, np.ndarray]:
    """Cosine distances from each query row to (a) the nearest ref row and
    (b) the ref mean. Zero rows (missing embeddings) get distance 1.0.
    Diagnostic only — never the gate scalar.
    """
    def _norm_rows(x: np.ndarray) -> np.ndarray:
        xn = np.linalg.norm(x, axis=1, keepdims=True)
        xn[xn == 0] = 1.0
        return x / xn

    ref_n = _norm_rows(np.asarray(x_ref, dtype=np.float64))
    q_n = _norm_rows(np.asarray(x_query, dtype=np.float64))
    mean_ref = ref_n.mean(axis=0)
    mean_norm = np.linalg.norm(mean_ref)
    if mean_norm == 0:
        dist_mean = np.ones(len(q_n))
    else:
        dist_mean = 1.0 - q_n @ (mean_ref / mean_norm)
    if len(ref_n) == 0:
        dist_nn = np.ones(len(q_n))
    else:
        sims = q_n @ ref_n.T
        dist_nn = 1.0 - sims.max(axis=1)
    zero_q = ~np.any(np.asarray(x_query), axis=1)
    dist_nn = np.where(zero_q, 1.0, dist_nn)
    dist_mean = np.where(zero_q, 1.0, dist_mean)
    return {"emb_cos_dist_nn": dist_nn, "emb_cos_dist_mean": dist_mean}


def cap_rows(x: np.ndarray, cap: int = EMB_NN_CAP) -> np.ndarray:
    """Deterministic stride cap so large train sets stay tractable."""
    n = len(x)
    if n <= cap:
        return x
    idx = np.unique(np.linspace(0, n - 1, cap).astype(int))
    return x[idx]


def self_check() -> int:
    """Pure-logic assertions on synthetic inputs; no artifact is read."""
    family_columns = {
        "bla_protein:blaCTX-M-15": "CTX-M",
        "bla_protein:blaTEM-1": "TEM",
    }
    bind_key_to_family(_fallback_key_to_family)

    vocab = {"bla_protein:blaTEM-1", "chromosomal_point:gyrA_S83L"}
    train_families = {"TEM", "CHR:gyrA"}
    feats = novelty_features_for_genome(
        {"bla_protein:blaTEM-1", "bla_protein:blaCTX-M-15",
         "chromosomal_point:gyrA_S83L"},
        vocab, family_columns, train_families)
    assert feats["n_oov"] == 1.0, feats
    assert feats["frac_oov"] == 1 / 3, feats
    assert feats["n_novel_family"] == 1.0, feats
    assert abs(feats["novel_family_frac"] - 1 / 3) < 1e-12, feats
    in_vocab = novelty_features_for_genome(
        set(vocab), vocab, family_columns, train_families)
    assert in_vocab == {"n_oov": 0.0, "frac_oov": 0.0,
                        "n_novel_family": 0.0, "novel_family_frac": 0.0}, in_vocab

    # threshold grid: sentinels + uniques + midpoints, deterministic order
    grid = threshold_grid(np.array([0.0, 0.0, 0.05]))
    assert grid.tolist() == [-1.0, 0.0, 0.025, 0.05, 2.0], grid

    def auroc_simple(y, s):
        y = np.asarray(y)
        s = np.asarray(s)
        pos, neg = s[y == 1], s[y == 0]
        if len(pos) == 0 or len(neg) == 0:
            return float("nan")
        return float((pos[:, None] > neg[None, :]).mean()
                     + 0.5 * (pos[:, None] == neg[None, :]).mean())

    # degenerate OOF novelty (all zero), presence strictly better -> default
    # t = 0 via the inactive-argmax fallback (oof_e must NOT be AUROC-perfect
    # here: with both arms at 1.0 the tie-break would pick t=-1)
    y = np.array([0, 0, 1, 1])
    oof_p = np.array([0.1, 0.2, 0.8, 0.9])   # AUROC 1.0
    oof_e = np.array([0.6, 0.9, 0.9, 0.8])   # AUROC 0.625
    nov0 = np.zeros(4)
    t, stats = learn_threshold(y, oof_p, oof_e, nov0, auroc_simple)
    assert t == 0.0 and stats["t_source"] == "default_zero", (t, stats)
    assert stats["oof_novelty_max"] == 0.0

    # degenerate OOF novelty, embedding better -> all-embedding sentinel
    t2, st2 = learn_threshold(y, oof_e, oof_p, nov0, auroc_simple)
    assert t2 == -1.0 and st2["t_source"] == "argmax_smallest", (t2, st2)

    # non-degenerate: routing the two novel genomes to embedding does not
    # hurt (ties with all-presence at AUROC 1.0); smallest active argmax -> 0.0
    nov = np.array([0.0, 0.0, 0.1, 0.2])
    t3, st3 = learn_threshold(y, oof_p, oof_e, nov, auroc_simple)
    assert t3 <= 0.05, t3
    assert st3["t_source"] == "argmax_smallest", st3

    # non-degenerate, presence strictly better and every active threshold
    # hurts -> smallest argmax is inactive (0.333, routes nothing on OOF)
    # -> default t = 0 (the family-split pathology the fallback fixes)
    nov4 = np.array([0.0, 0.0, 0.333, 0.333])
    oof_e4 = np.array([0.6, 0.9, 0.15, 0.1])
    t4, st4 = learn_threshold(y, oof_p, oof_e4, nov4, auroc_simple)
    assert t4 == 0.0 and st4["t_source"] == "default_zero", (t4, st4)

    # soft weight: w(t)=0, monotone, ~0.95 at (nov-t)=0.15 with K=20
    w = soft_weight(np.array([0.0, 0.05, 0.1, 0.2]), t=0.05)
    assert w[0] == 0.0 and w[1] == 0.0, w
    assert np.all(np.diff(w) >= -1e-15), w
    assert abs(float(soft_weight(np.array([0.2]), 0.05)[0])
               - (1 - np.exp(-3.0))) < 1e-12

    hard, soft = route_scores(oof_p, oof_e, nov, t=0.05)
    assert hard[0] == oof_p[0] and hard[2] == oof_e[2], hard
    assert soft[0] == oof_p[0], soft
    assert soft[2] > oof_p[2] and soft[2] < oof_e[2] or soft[2] == oof_e[2], soft

    # cosine diagnostics: identical -> 0, zero row -> 1.0, opposite -> 1-max-sim
    ref = np.array([[1.0, 0.0], [0.6, 0.8]])
    q = np.array([[1.0, 0.0], [0.0, 0.0], [-1.0, 0.0]])
    dist = emb_cosine_block(ref, q)
    assert abs(dist["emb_cos_dist_nn"][0] - 0.0) < 1e-12, dist
    assert dist["emb_cos_dist_nn"][1] == 1.0, dist
    assert abs(dist["emb_cos_dist_nn"][2] - 1.6) < 1e-12, dist  # 1 - (-0.6)
    assert np.all(dist["emb_cos_dist_nn"] >= 0.0)

    capped = cap_rows(np.arange(5000).reshape(-1, 1), 100)
    assert len(capped) <= 100 and capped[0, 0] == 0
    print("SELF-CHECK OK")
    return 0


def _fallback_key_to_family(key: str, family_columns: dict[str, str]) -> str:
    """Same rules as experiments/rescue_decomposition.key_to_family (kept in
    sync via self_check binding; the runtime path uses the loaded module)."""
    import re

    kind, _, symbol = key.partition(":")
    annotated = family_columns.get(key, "OTHER")
    if annotated and annotated != "OTHER":
        return annotated
    if kind == "chromosomal_point":
        return "CHR:" + symbol.split("_", 1)[0]
    if symbol.startswith("bla") or kind == "bla_promoter_point":
        s = symbol[3:] if symbol.startswith("bla") else symbol
        s = s.split("_", 1)[0]
        if s.endswith("p") and s[:-1] in ("TEM", "SHV"):
            s = s[:-1]
        s = re.sub(r"-\d+[A-Za-z]?$", "", s)
        return s or "OTHER"
    return "OTHER:" + symbol.split("_", 1)[0]


# ---------------------------------------------------------------------------
# OOF machinery (fusion_05 contract, plus fold-train-vocab novelty)
# ---------------------------------------------------------------------------


def oof_fold_count(groups, y_tr) -> int:
    n_groups = len(set(groups))
    minority = int(min(np.sum(y_tr == 0), np.sum(y_tr == 1)))
    return max(2, min(OOF_N_SPLITS, n_groups, len(y_tr), minority))


def oof_base_scores(m16, model: str, X, y_tr, groups, seeds: tuple[int, ...],
                    n_splits: int) -> dict[int, np.ndarray]:
    from sklearn.model_selection import StratifiedGroupKFold

    if len(groups) != len(y_tr):
        raise RouteOOFError("OOF group assignments do not match training rows")
    if n_splits < 2 or len(set(groups)) < n_splits or len(y_tr) < n_splits:
        raise RouteOOFError(
            f"insufficient distinct OOF groups: groups={len(set(groups))}, folds={n_splits}")
    oof: dict[int, np.ndarray] = {}
    for seed in seeds:
        col = np.full(len(y_tr), np.nan, dtype=np.float64)
        sgkf = StratifiedGroupKFold(n_splits=n_splits, shuffle=True,
                                    random_state=OOF_FOLD_SEED)
        for tr_idx, va_idx in sgkf.split(np.zeros(len(y_tr)), y_tr, groups):
            y_fold = y_tr[tr_idx]
            if len(set(y_fold)) < 2:
                raise RouteOOFError(
                    f"{model} seed={seed}: single-class OOF fold train "
                    f"(n_R={int(y_fold.sum())}/{len(y_fold)})")
            clf = m16.get_model(model, seed)
            clf.fit(m16.fit_input(model, X[tr_idx]), y_fold)
            proba = clf.predict_proba(X[va_idx])
            if proba.shape[1] != 2:
                raise RouteOOFError(
                    f"{model} seed={seed}: OOF fold proba columns {proba.shape[1]} != 2")
            col[va_idx] = proba[:, 1]
        if not np.all(np.isfinite(col)):
            raise RouteOOFError(f"{model} seed={seed}: incomplete OOF coverage")
        oof[seed] = col
    return oof


def oof_novelty_scores(y_tr, groups, tr_genomes: list[str], records,
                       family_columns, mrd, n_splits: int) -> np.ndarray:
    """Per-train-genome novel_family_frac w.r.t. its OOF fold-train vocab.

    Full-train vocab would make every train genome zero-OOV by construction;
    the fold-train vocab is the leak-safe OOF analogue of the test-time rule
    (vocab = the data the base learner actually saw).
    """
    from sklearn.model_selection import StratifiedGroupKFold

    nov = np.full(len(y_tr), np.nan, dtype=np.float64)
    genome_arr = np.asarray(tr_genomes, dtype=object)
    sgkf = StratifiedGroupKFold(n_splits=n_splits, shuffle=True,
                                random_state=OOF_FOLD_SEED)
    for tr_idx, va_idx in sgkf.split(np.zeros(len(y_tr)), y_tr, groups):
        fold_vocab: set[str] = set()
        for g in genome_arr[tr_idx]:
            fold_vocab |= set(records.get(str(g), {}))
        fold_families = {mrd.key_to_family(k, family_columns) for k in fold_vocab}
        for j in va_idx:
            keys = set(records.get(str(genome_arr[j]), {}))
            feats = novelty_features_for_genome(
                keys, fold_vocab, family_columns, fold_families)
            nov[j] = feats[GATE_SCALAR]
    if not np.all(np.isfinite(nov)):
        raise RouteOOFError("incomplete OOF novelty coverage")
    return nov


def test_novelty_features(genome_ids: list[str], records, family_columns,
                          mrd, vocab: set[str], train_families: set[str],
                          e_tr: np.ndarray, e_te: np.ndarray) -> pd.DataFrame:
    """Per test genome gate features (gene-side + embedding diagnostics)."""
    emb = emb_cosine_block(cap_rows(np.asarray(e_tr, dtype=np.float64)),
                           np.asarray(e_te, dtype=np.float64))
    rows = []
    for i, g in enumerate(genome_ids):
        keys = set(records.get(g, {}))
        feats = novelty_features_for_genome(
            keys, vocab, family_columns, train_families)
        rows.append({
            "genome_id": g,
            **feats,
            "emb_cos_dist_nn": float(emb["emb_cos_dist_nn"][i]),
            "emb_cos_dist_mean": float(emb["emb_cos_dist_mean"][i]),
            "n_feature_keys": float(len(keys)),
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Cell evaluation
# ---------------------------------------------------------------------------


def cell_rows(m16, m20, labels, sp, contract, species, drug, records, lookup,
              family_columns, mrd, models, seeds, label_sha,
              dump_features: bool) -> tuple[list[dict], list[dict], list[pd.DataFrame]]:
    """Four arms x every model for one split x species x drug cell."""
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
    # presence side: 16/21 per-cell DictVectorizer branch, verbatim
    vectorizer = DictVectorizer(sparse=True)
    x_p_tr = vectorizer.fit_transform([records.get(g, {}) for g in tr_genomes])
    x_p_te = vectorizer.transform([records.get(g, {}) for g in te_genomes])
    if x_p_tr.shape[1] == 0:
        raise ValueError(f"no presence training features in cell {species}/{drug}")
    x_e_tr, miss_tr = m20.feature_matrix(lookup, tr_genomes)
    x_e_te, miss_te = m20.feature_matrix(lookup, te_genomes)
    groups_tr = sp["group_ids"][tr]
    groups_te = sp["group_ids"][te]
    test_two_class = len(set(y_te)) == 2
    n_splits = oof_fold_count(groups_tr, y_tr)

    # gate features
    vocab = set(vectorizer.vocabulary_)
    train_families = {mrd.key_to_family(k, family_columns) for k in vocab}
    feat_te = test_novelty_features(
        te_genomes, records, family_columns, mrd, vocab, train_families,
        x_e_tr, x_e_te)
    feat_te.insert(0, "split", summary["split"])
    feat_te.insert(1, "species", species)
    feat_te.insert(2, "drug", drug)
    feat_te.insert(3, "y", y_te)
    nov_te = feat_te[GATE_SCALAR].to_numpy(dtype=float)
    summary["test_frac_novel_family_any"] = float(np.mean(nov_te > 0))
    summary["test_novel_family_frac_median"] = float(np.median(nov_te))
    summary["test_frac_oov_any"] = float((feat_te["frac_oov"] > 0).mean())

    # base arms (presence / embedding), in-run refit (21 convention)
    scores_by: dict[tuple[str, str], list[np.ndarray]] = {}
    for model in models:
        for fs_name, X_tr, X_te in (
                ("presence", x_p_tr, x_p_te),
                ("embedding", x_e_tr, x_e_te)):
            scores_by[(model, fs_name)] = m16._seed_scores(model, X_tr, y_tr, X_te, seeds)

    # routing arms: OOF-learned threshold per model x seed
    route_status: dict[str, str | None] = {m: None for m in models}
    route_error: dict[str, str] = {}
    route_scores_by: dict[tuple[str, str], list[np.ndarray]] = {}
    th_rows: list[dict] = []

    def _auroc(y, s):
        return m16.metric_fn("auroc", y, s)

    for model in models:
        try:
            oof_p = oof_base_scores(m16, model, x_p_tr, y_tr, groups_tr, seeds, n_splits)
            oof_e = oof_base_scores(m16, model, x_e_tr, y_tr, groups_tr, seeds, n_splits)
            nov_oof = oof_novelty_scores(
                y_tr, groups_tr, tr_genomes, records, family_columns, mrd, n_splits)
        except RouteOOFError as exc:
            route_status[model] = "ROUTE_FAILED"
            route_error[model] = str(exc)
            continue
        route_scores_by[(model, "route_hard")] = []
        route_scores_by[(model, "route_soft")] = []
        ok = True
        for i, seed in enumerate(seeds):
            p_p = scores_by[(model, "presence")][i]
            p_e = scores_by[(model, "embedding")][i]
            try:
                t, stats = learn_threshold(
                    y_tr, oof_p[seed], oof_e[seed], nov_oof, _auroc)
                oof_hard, oof_soft = route_scores(
                    oof_p[seed], oof_e[seed], nov_oof, t)
                stats["oof_auroc_route_hard"] = float(
                    m16.metric_fn("auroc", y_tr, oof_hard))
                stats["oof_auroc_route_soft"] = float(
                    m16.metric_fn("auroc", y_tr, oof_soft))
            except RouteOOFError as exc:
                route_status[model] = "ROUTE_FAILED"
                route_error[model] = str(exc)
                ok = False
                break
            hard, soft = route_scores(p_p, p_e, nov_te, t)
            route_scores_by[(model, "route_hard")].append(hard)
            route_scores_by[(model, "route_soft")].append(soft)
            th_rows.append({
                **summary, "model": model, "seed": seed, "n_oof_splits": n_splits,
                **stats, "status": "OK",
            })
        if not ok:
            route_scores_by.pop((model, "route_hard"), None)
            route_scores_by.pop((model, "route_soft"), None)
            th_rows = [r for r in th_rows
                       if not (r["model"] == model and r["split"] == summary["split"]
                               and r["species"] == species and r["drug"] == drug)]

    arm_scores: dict[tuple[str, str], list[np.ndarray]] = dict(scores_by)
    for model in models:
        for arm in ROUTE_ARMS:
            if (model, arm) in route_scores_by:
                arm_scores[(model, arm)] = route_scores_by[(model, arm)]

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
        route_fail = route_status.get(model) is not None
        for fs in ARMS:
            per_seed = [float(m16.metric_fn("auroc", y_te, s))
                        for s in arm_scores.get((model, fs), [])]
            if per_seed and len(per_seed) != len(seeds):
                raise ValueError(f"per-seed AUROCs ({len(per_seed)}) != seeds {seeds}")
            if fs in ROUTE_ARMS and route_fail:
                status = "ROUTE_FAILED"
            elif fs in ROUTE_ARMS and not per_seed:
                status = "ROUTE_FAILED"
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
                "auroc_route_hard": arm_auroc[(model, "route_hard")],
                "auroc_route_soft": arm_auroc[(model, "route_soft")],
                "n_missing_embedding": int(miss_tr + miss_te),
                "n_oof_splits": n_splits if not route_fail else 0,
                "route_error": route_error.get(model, ""),
                "status": status,
                **{f"delta_{tag}_{suffix}": deltas[(model, tag)][i]
                   for _a, _b, tag in DELTA_COMPARISONS
                   for i, suffix in enumerate(("point", "ci_lo", "ci_hi"))},
            })
    feats_out = [feat_te] if dump_features else []
    return rows, th_rows, feats_out


def metric_auroc(y, score) -> float:
    from sklearn.metrics import roc_auc_score

    return float(roc_auc_score(y, score))


# ---------------------------------------------------------------------------
# Gates
# ---------------------------------------------------------------------------


def g1_pass_set(g1_path: Path) -> set[tuple[str, str]]:
    g1 = pd.read_csv(g1_path)
    ok = g1[g1.verdict.isin(G1_PASS_VERDICTS)]
    return set(zip(ok.species, ok.drug))


def presence_gate_kmer(frame: pd.DataFrame, ref_path: Path, tol: float) -> list[dict]:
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
    ref = pd.read_csv(ref_path)
    ref = ref[ref.model == "logreg"]
    if "split" in ref.columns:
        # family/time refs are multi-split files; the era-matched ref is a
        # single-split file without a split column
        ref = ref[ref.split == split]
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
        diff = d_p if d_p is not None else d_e
        checks.append({"split": split, "species": row.species, "drug": row.drug,
                       "feature_set": row.feature_set,
                       "auroc_rerun": float(row.auroc),
                       "auroc_ref": ref_presence if row.feature_set == "presence" else ref_embedding,
                       "abs_diff": diff, "pass": bool(diff <= tol)})
    return checks


def a_path_criteria(paired: pd.DataFrame | None,
                    g1: set[tuple[str, str]]) -> dict:
    if paired is None:
        return dict(A_PATH_PUBLISHED, source_kind="published")
    evaluable = paired[paired.status.isin(("OK", "OOF_FAILED", "ROUTE_FAILED"))]
    fam = evaluable[evaluable.split.eq("family")]
    rescue = fam[fam.delta_embedding_vs_presence_ci_lo > 0]
    rand = evaluable[evaluable.split.eq("random")]
    rand_g1 = rand[rand.apply(lambda r: (r.species, r.drug) in g1, axis=1)]
    time_ = evaluable[evaluable.split.eq("time")]
    return {
        "family_rescue_total": int(len(rescue)),
        "family_rescue_held_concat": int(
            (rescue.delta_fusion_vs_presence_ci_lo > 0).sum()),
        "family_regression_concat": int(
            (fam.delta_fusion_vs_presence_ci_hi < 0).sum()),
        "random_regression_concat_g1": int(
            (rand_g1.delta_fusion_vs_presence_ci_hi < 0).sum()),
        "random_regression_concat": int(
            (rand.delta_fusion_vs_presence_ci_hi < 0).sum()),
        "time_regression_concat": int(
            (time_.delta_fusion_vs_presence_ci_hi < 0).sum()),
        "source": "recomputed in-run from results/fusion_v2/paired_delta.csv",
        "source_kind": "recomputed",
    }


def a2_path_criteria(paired: pd.DataFrame | None,
                     g1: set[tuple[str, str]]) -> dict:
    if paired is None:
        return dict(A2_PATH_PUBLISHED, source_kind="published")
    # stacking_summary counts R over evaluable rows (OK + OOF_FAILED) — its
    # in-run R is 10/24 with 3 of those on OOF_FAILED rows counted as lost
    evaluable = paired[paired.status.isin(("OK", "OOF_FAILED", "ROUTE_FAILED"))]
    fam = evaluable[evaluable.split.eq("family")]
    rescue = fam[fam.delta_embedding_vs_presence_ci_lo > 0]
    rand = evaluable[evaluable.split.eq("random")]
    rand_g1 = rand[rand.apply(lambda r: (r.species, r.drug) in g1, axis=1)]
    time_ = evaluable[evaluable.split.eq("time")]
    return {
        "family_rescue_total": int(len(rescue)),
        "family_rescue_held_stack_lr": int(
            (rescue.delta_stack_lr_vs_presence_ci_lo > 0).sum()),
        "family_regression_stack_lr": int(
            (fam.delta_stack_lr_vs_presence_ci_hi < 0).sum()),
        "random_regression_stack_lr_g1": int(
            (rand_g1.delta_stack_lr_vs_presence_ci_hi < 0).sum()),
        "random_regression_stack_lr": int(
            (rand.delta_stack_lr_vs_presence_ci_hi < 0).sum()),
        "time_regression_stack_lr": int(
            (time_.delta_stack_lr_vs_presence_ci_hi < 0).sum()),
        "source": "recomputed in-run from results/stacking_v2/paired_delta.csv",
        "source_kind": "recomputed",
    }


# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------


def write_summary(paired: pd.DataFrame, g1: set[tuple[str, str]], out_md: Path,
                  args, a_path: dict, a2_path: dict) -> None:
    # Criteria rows include ROUTE_FAILED cells (fail-closed: an unverifiable
    # routed cell can never count as held / no-drop). Group tables use the
    # same evaluable set so presence/embedding medians match the A/A2 24/39
    # denominators; route columns are NaN on ROUTE_FAILED rows and medians
    # skip them.
    crit = paired[paired.status.isin(("OK", "ROUTE_FAILED"))]

    def cells_for(split: str, restrict_g1: bool = False) -> pd.DataFrame:
        sub = crit[crit.split.eq(split)]
        if restrict_g1 and len(sub):
            mask = sub.apply(lambda r: (r.species, r.drug) in g1, axis=1)
            sub = sub[mask]
        return sub

    def crit_cells_for(split: str, restrict_g1: bool = False) -> pd.DataFrame:
        return cells_for(split, restrict_g1)

    lines = [
        "# 新颖度门控路由主表：presence / embedding 条件路由（四折 + era-matched）",
        "",
        f"- 切分：frozen audit_v3 四折 + `family_era_matched`（labels sha "
        f"`{args.label_sha[:16]}…`）；模型：logreg / rf / xgb；seeds {args.seeds}；"
        f"OOF = StratifiedGroupKFold（folds={OOF_N_SPLITS}，组 = 合同 group_key，"
        f"fold seed={OOF_FOLD_SEED}）；门控标量 = novel_family_frac（训练词表外且"
        f"家族未见键占比）；硬路由阈值 t 逐 cell×model×seed 在 OOF 上最大化 OOF "
        f"AUROC 学得（平局取最小 active t；presence OOF 占优且无 active 平局时"
        f"回退预注册默认 t=0——检出基因新颖性即走嵌入）；软路由 "
        f"w = 1−exp(−{SOFT_K:g}·max(nov−t, 0)) "
        f"共用同一 t；grouped paired bootstrap B={args.n_boot}（seed 42）。",
        "- 对照臂：presence-only、embedding-only（in-run 重拟合，21 口径）；"
        f"A 路（concat）/ A2 路（stacking_lr）判据数字另表引用 {a_path['source']}、"
        f"{a2_path['source']}。",
        f"- 质量闸：{'全部通过 (±%.0e)' % GATE_TOL if args.gate_all_pass else '存在不一致——见 provenance'}；"
        "五个切分 verified_split + 嵌入缓存 labels_sha 验签通过。",
        "",
        "## 四臂对比（AUROC 3-seed mean-of-scores；ΔCI 为 in-run paired bootstrap）",
        "",
    ]

    group_specs = [
        ("random 17 G1 PASS 格", "random", True),
        ("random 全部可评格", "random", False),
        ("genome_clonal 17 G1 PASS 格", "genome_clonal", True),
        ("genome_clonal 全部可评格", "genome_clonal", False),
        ("family 可评格（8 药 × 3 模型 = 24 格）", "family", False),
        ("time 可评格（13 药格 × 3 模型 = 39 格）", "time", False),
        ("family_era_matched 可评格", "family_era_matched", False),
    ]
    lines += ["| 评测组 | 格数 | presence 中位 | embedding 中位 | hard 中位 | soft 中位 | "
              "Δ(hard−presence) 中位 | hard 显著胜 | hard 显著负 | "
              "Δ(soft−presence) 中位 | soft 显著胜 | soft 显著负 |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|"]

    for name, split, restrict in group_specs:
        sub = cells_for(split, restrict)
        n = len(sub)
        if n == 0:
            lines.append(f"| {name} | 0 | — | — | — | — | — | — | — | — | — | — |")
            continue
        dh = sub.delta_route_hard_vs_presence_point
        ds = sub.delta_route_soft_vs_presence_point
        lines.append(
            f"| {name} | {n} | {float(sub.auroc_presence.median()):.3f} "
            f"| {float(sub.auroc_embedding.median()):.3f} "
            f"| {float(sub.auroc_route_hard.median()):.3f} "
            f"| {float(sub.auroc_route_soft.median()):.3f} "
            f"| {float(dh.median()):+.3f} | {int((sub.delta_route_hard_vs_presence_ci_lo > 0).sum())} "
            f"| {int((sub.delta_route_hard_vs_presence_ci_hi < 0).sum())} "
            f"| {float(ds.median()):+.3f} | {int((sub.delta_route_soft_vs_presence_ci_lo > 0).sum())} "
            f"| {int((sub.delta_route_soft_vs_presence_ci_hi < 0).sum())} |")

    # ---------------------------------------------------------- criterion 1
    fam = crit[crit.split.eq("family")]
    rescue = fam[fam.delta_embedding_vs_presence_ci_lo > 0]
    rescue_cells = set(zip(rescue.species, rescue.drug, rescue.model))
    held_hard = {(r.species, r.drug, r.model)
                 for _, r in rescue.iterrows()
                 if pd.notna(r.delta_route_hard_vs_presence_ci_lo)
                 and r.delta_route_hard_vs_presence_ci_lo > 0}
    held_soft = {(r.species, r.drug, r.model)
                 for _, r in rescue.iterrows()
                 if pd.notna(r.delta_route_soft_vs_presence_ci_lo)
                 and r.delta_route_soft_vs_presence_ci_lo > 0}
    fam_losses_hard = fam[fam.delta_route_hard_vs_presence_ci_hi < 0]
    fam_losses_soft = fam[fam.delta_route_soft_vs_presence_ci_hi < 0]
    c1_total = len(rescue_cells)
    # pre-registered thresholds: >=3/10 keeps = pass, 10/10 = full marks;
    # family regressions are reported as context (A/A2 also lost points there)
    c1_pass_hard = len(held_hard) >= 3 and c1_total > 0
    c1_pass_soft = len(held_soft) >= 3 and c1_total > 0
    c1_full_hard = c1_total == 10 and len(held_hard) == c1_total
    c1_full_soft = c1_total == 10 and len(held_soft) == c1_total

    lines += [
        "",
        "## 判据 1：family 救援保持（24 格）",
        "",
        f"- 定义：R = embedding 对 presence 显著翻盘格（in-run ΔCI_lo>0，计数 "
        f"**{c1_total}/24**，与 A/A2 路 10/24 对照）。判据线：R 内路由保持 "
        f"**≥3/10 及格、10/10 满分**；ROUTE_FAILED 格按丢失计（fail-closed）；"
        f"family 内路由对 presence 显著回退（ΔCI_hi<0）作为上下文一并报告"
        f"（A/A2 亦因此失分，不改变本判据的及格线）。",
        f"- R 内保持：hard **{len(held_hard)}/{c1_total}**，soft "
        f"**{len(held_soft)}/{c1_total}**；显著回退：hard {len(fam_losses_hard)} 格，"
        f"soft {len(fam_losses_soft)} 格；family ROUTE_FAILED 格："
        f"{int((fam.status == 'ROUTE_FAILED').sum())}。",
        f"- **判据 1 结论（hard）：{'及格' if c1_pass_hard else '不及格'}"
        f"{'（满分）' if c1_full_hard else ''}**；"
        f"**（soft）：{'及格' if c1_pass_soft else '不及格'}"
        f"{'（满分）' if c1_full_soft else ''}**",
        "",
    ]
    if rescue_cells:
        lines.append("R 格明细（species / drug / model：presence / embedding / hard / soft，"
                     "hard ΔCI / soft ΔCI）：")
        for s, d_, m in sorted(rescue_cells):
            row = fam[(fam.species == s) & (fam.drug == d_) & (fam.model == m)].iloc[0]
            mark_h = "保持" if (s, d_, m) in held_hard else "丢失"
            mark_s = "保持" if (s, d_, m) in held_soft else "丢失"
            lines.append(
                f"- {s} / {d_} / {m}: {row.auroc_presence:.3f} / {row.auroc_embedding:.3f}"
                f" / {row.auroc_route_hard:.3f} / {row.auroc_route_soft:.3f}；"
                f"hard Δ={row.delta_route_hard_vs_presence_point:+.3f} "
                f"[{row.delta_route_hard_vs_presence_ci_lo:+.3f}, "
                f"{row.delta_route_hard_vs_presence_ci_hi:+.3f}] — {mark_h}；"
                f"soft Δ={row.delta_route_soft_vs_presence_point:+.3f} "
                f"[{row.delta_route_soft_vs_presence_ci_lo:+.3f}, "
                f"{row.delta_route_soft_vs_presence_ci_hi:+.3f}] — {mark_s}")

    # ---------------------------------------------------------- criterion 2
    def _loss_detail(frame: pd.DataFrame, tag: str, lines_out: list[str]) -> None:
        if len(frame):
            lines_out.append(f"- {tag} 显著回退明细：")
            for _, r in frame.iterrows():
                lines_out.append(
                    f"  - {r.species} / {r.drug} / {r.model}: hard "
                    f"{r.auroc_route_hard:.3f} vs presence {r.auroc_presence:.3f}，"
                    f"Δ={r.delta_route_hard_vs_presence_point:+.3f} "
                    f"[{r.delta_route_hard_vs_presence_ci_lo:+.3f}, "
                    f"{r.delta_route_hard_vs_presence_ci_hi:+.3f}]")

    rand17 = crit_cells_for("random", True)
    time_c = crit_cells_for("time", False)
    rand_loss_h = rand17[rand17.delta_route_hard_vs_presence_ci_hi < 0]
    time_loss_h = time_c[time_c.delta_route_hard_vs_presence_ci_hi < 0]
    rand_loss_s = rand17[rand17.delta_route_soft_vs_presence_ci_hi < 0]
    time_loss_s = time_c[time_c.delta_route_soft_vs_presence_ci_hi < 0]
    rand_fail = int((rand17.status == "ROUTE_FAILED").sum())
    time_fail = int((time_c.status == "ROUTE_FAILED").sum())
    # primary verdict = task definition (delta CI_hi<0 count == 0 on the
    # evaluable cells); ROUTE_FAILED coverage is a separate fail-closed
    # disclosure (an unevaluable cell is never dressed up as a regression,
    # nor silently counted as evidence of no-drop)
    c2_pass_hard = (len(rand_loss_h) == 0 and len(time_loss_h) == 0
                    and len(rand17) > 0 and len(time_c) > 0)
    c2_pass_soft = (len(rand_loss_s) == 0 and len(time_loss_s) == 0
                    and len(rand17) > 0 and len(time_c) > 0)
    c2_cover_hard = rand_fail == 0 and time_fail == 0
    if c2_cover_hard:
        cover_txt = "是"
    else:
        cover_txt = f"否（random {rand_fail} / time {time_fail} 格不可评，见遗留）"
    lines += [
        "",
        "## 判据 2：random / time 不掉于 presence（random 17 G1 PASS 格 + time 可评格）",
        "",
        "- 定义（任务口径）：不掉点 ⇔ 路由对 presence 显著回退格数（ΔCI_hi<0）"
        "= 0，覆盖 random 17 G1 PASS 格与 time 全部可评格；点估计负格数与 Δ 中位"
        "作为上下文。ROUTE_FAILED（OOF 折退化，多为 train 少数类 1-2 例的结构性"
        "失败，A2 同口径亦有 time 3 格 OOF_FAILED）单独披露为覆盖缺口，fail-closed："
        "既不计入回退，也不作为无回退的正面证据。",
        f"- random 17 格（{len(rand17)} 模型格）：hard 显著回退 **{len(rand_loss_h)}**"
        f"（soft {len(rand_loss_s)}），ROUTE_FAILED {rand_fail}，hard 点估计负 "
        f"{int((rand17.delta_route_hard_vs_presence_point < 0).sum())}/{len(rand17)}，"
        f"Δ 中位 {float(rand17.delta_route_hard_vs_presence_point.median()):+.3f}。",
        f"- time 可评格（{len(time_c)} 格）：hard 显著回退 **{len(time_loss_h)}**"
        f"（soft {len(time_loss_s)}），ROUTE_FAILED {time_fail}，hard 点估计负 "
        f"{int((time_c.delta_route_hard_vs_presence_point < 0).sum())}/{len(time_c)}，"
        f"Δ 中位 {float(time_c.delta_route_hard_vs_presence_point.median()):+.3f}。",
        f"- **判据 2 结论（任务口径，hard）：{'成立' if c2_pass_hard else '不成立'}**；"
        f"**（soft）：{'成立' if c2_pass_soft else '不成立'}**；"
        f"覆盖完整性（ROUTE_FAILED=0）：{cover_txt}",
    ]
    _loss_detail(rand_loss_h, "random hard", lines)
    _loss_detail(time_loss_h, "time hard", lines)

    # ---------------------------------------------------------- A/A2 table
    lines += [
        "",
        "## 与 A 路（concat fusion_v2）/ A2 路（stacking_lr）对比",
        "",
        "| 判据指标 | A 路 concat | A2 路 stacking_lr | 路由 hard | 路由 soft |",
        "|---|---|---|---|---|",
        f"| family 救援保持 | {a_path['family_rescue_held_concat']}"
        f"/{a_path['family_rescue_total']} | {a2_path['family_rescue_held_stack_lr']}"
        f"/{a2_path['family_rescue_total']} | {len(held_hard)}/{c1_total} | "
        f"{len(held_soft)}/{c1_total} |",
        f"| family 显著回退格 | {a_path['family_regression_concat']} | "
        f"{a2_path['family_regression_stack_lr']} | {len(fam_losses_hard)} | "
        f"{len(fam_losses_soft)} |",
        f"| random（17 G1 格）显著回退格 | {a_path['random_regression_concat_g1']} | "
        f"{a2_path['random_regression_stack_lr_g1']} | "
        f"{len(rand_loss_h)} | {len(rand_loss_s)} |",
        f"| random（全可评格）显著回退格 | {a_path['random_regression_concat']} | "
        f"{a2_path['random_regression_stack_lr']} | "
        f"{int((crit[crit.split.eq('random')].delta_route_hard_vs_presence_ci_hi < 0).sum())} | "
        f"{int((crit[crit.split.eq('random')].delta_route_soft_vs_presence_ci_hi < 0).sum())} |",
        f"| time 显著回退格 | {a_path['time_regression_concat']} | "
        f"{a2_path['time_regression_stack_lr']} | {len(time_loss_h)} | {len(time_loss_s)} |",
        "",
        f"- A 路来源：{a_path['source']}；A2 路来源：{a2_path['source']}。"
        "random 两行分别对应 17 G1 PASS 格口径（两份 summary 的判据 2）与"
        "全部可评格口径；A/A2 判据数字为引用，不改。",
    ]

    # ---------------------------------------------------------- era-matched
    era = crit[crit.split.eq("family_era_matched")]
    era_rescue = era[era.delta_embedding_vs_presence_ci_lo > 0]
    era_held_h = int((era_rescue.delta_route_hard_vs_presence_ci_lo > 0).sum())
    era_held_s = int((era_rescue.delta_route_soft_vs_presence_ci_lo > 0).sum())
    lines += [
        "",
        "## era-matched 读数（family_era_matched，受控家族新颖性）",
        "",
        f"- 可评格（OK + ROUTE_FAILED）：{len(era)}；embedding 显著翻盘格 "
        f"（ΔCI_lo>0）：{len(era_rescue)}；hard 保住 **{era_held_h}/{len(era_rescue)}**，"
        f"soft 保住 **{era_held_s}/{len(era_rescue)}**；hard 对 presence 显著回退 "
        f"{int((era.delta_route_hard_vs_presence_ci_hi < 0).sum())} 格，soft "
        f"{int((era.delta_route_soft_vs_presence_ci_hi < 0).sum())} 格。",
    ]
    if len(era_rescue):
        lines.append("era 翻转格明细（logreg 主读数 + 其他模型）：")
        for _, r in era_rescue.sort_values(["model", "drug"]).iterrows():
            mark_h = "保持" if r.delta_route_hard_vs_presence_ci_lo > 0 else "丢失"
            mark_s = "保持" if r.delta_route_soft_vs_presence_ci_lo > 0 else "丢失"
            lines.append(
                f"- {r.species} / {r.drug} / {r.model}: presence {r.auroc_presence:.3f} / "
                f"embedding {r.auroc_embedding:.3f} / hard {r.auroc_route_hard:.3f} / "
                f"soft {r.auroc_route_soft:.3f}；hard — {mark_h}，soft — {mark_s}")

    # ------------------------------------------------------ diagnostics
    lines += [
        "",
        "## 门控诊断（可评格）",
        "",
    ]
    for name, split, restrict in group_specs:
        sub = cells_for(split, restrict)
        if len(sub) == 0:
            continue
        d_h = sub.delta_route_hard_vs_embedding_point
        lines.append(
            f"- {name}：test 携带 novel-family 基因组占比中位 "
            f"{float(sub.test_frac_novel_family_any.median()):.3f}；"
            f"Δ(hard−embedding) 中位 {float(d_h.median()):+.3f}，显著胜 "
            f"{int((sub.delta_route_hard_vs_embedding_ci_lo > 0).sum())}，显著负 "
            f"{int((sub.delta_route_hard_vs_embedding_ci_hi < 0).sum())}")

    n_fail = int(paired.status.eq("ROUTE_FAILED").sum())
    lines += [
        "",
        "## 异常与口径备注",
        "",
        f"- ROUTE_FAILED 格（OOF 折退化 / 阈值学习失败，fail-closed 不参与判据"
        f"正面计数）：{n_fail}；明细见 paired_delta.csv 的 route_error 列。",
        "- 阈值与 OOF 诊断见 routing_thresholds.csv；逐测试基因组门控特征见 "
        "novelty_test_features.csv.gz；路由定义（特征、网格、平局规则、软权重）"
        "见 routing_definition.json。",
        "- OOF 新颖度按折-train 词表计算（全-train 词表会让全部 train 基因组 "
        "OOV=0，退化）；测试侧新颖度按 cell-train 词表（与 presence DictVectorizer "
        "同词表）。emb_cos_dist_* 仅诊断，不参与门控。",
        "- genome_clonal 的 bootstrap 单位为 cluster_id（合同 group_key），"
        "其余四折为 genome_id——与 16/21/fusion_04/05 一致。",
        "- 评测机契约：最终 rf 口径在 win4070 产（跨机 sklearn RF 漂移），"
        "本次运行 host 见 gated_routing_provenance.json；对照臂 A/A2 为引用数字，不改。",
        "- 判据完整格级数字见 paired_delta.csv；机器署名与 sha 见 "
        "gated_routing_provenance.json。未做 git commit；experiments/LOG.md 未写"
        "（按任务要求）。",
        "",
    ]
    out_md.write_text("\n".join(lines) + "\n")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def routing_definition_json(args) -> dict:
    return {
        "schema_version": 1,
        "gate_scalar": GATE_SCALAR,
        "gate_features": [
            "frac_oov", "n_oov", "novel_family_frac", "n_novel_family",
            "emb_cos_dist_nn", "emb_cos_dist_mean",
        ],
        "vocab_rule": ("feature keys = call_kind:gene_symbol from feature_eligible "
                       "inventory rows (16.feature_records); test-time vocab = cell "
                       "train genomes' keys (identical to the presence DictVectorizer "
                       "vocabulary); OOF novelty uses fold-train vocab (leak-safe)"),
        "novel_family_rule": ("OOV key whose gene family (rescue_decomposition."
                              "key_to_family: inventory family column, else symbol "
                              "parse) has no member in the train vocabulary"),
        "hard_router": {
            "rule": "embedding score iff novelty > t else presence score",
            "t_learning": ("per cell x model x seed: grid = sentinels {-1, 2} + "
                           "unique OOF novel_family_frac values + midpoints; "
                           "maximize OOF routed AUROC; ties -> smallest "
                           "ACTIVE threshold (routes >=1 OOF genome to "
                           "embedding, i.e. t < max(OOF novelty))"),
            "default_fallback": ("if the smallest argmax threshold is inactive "
                                 "(presence OOF-optimal, no active tie): t = 0, "
                                 "the pre-registered default 'any detected gene "
                                 "novelty -> embedding'. Generalizes the "
                                 "all-zero-OOF-novelty case; without it the "
                                 "~0.2% fold-unseen-family train genomes "
                                 "(novel_family_frac 0.2-0.33) pin t above the "
                                 "family test-novelty bulk and the router never "
                                 "fires on the rescue split (found in the local "
                                 "logreg pipeline smoke; frozen before the "
                                 "final win4070 run). embedding-better OOF -> "
                                 "t = -1 (all-embedding)"),
        },
        "soft_router": {
            "rule": "w = 1 - exp(-K * max(novelty - t, 0)); score = (1-w)*p + w*e",
            "K": SOFT_K,
            "t": "same OOF-learned threshold as the hard router (cell x model x seed)",
        },
        "oof": {
            "cv": "StratifiedGroupKFold",
            "n_splits_max": OOF_N_SPLITS,
            "fold_seed": OOF_FOLD_SEED,
            "groups": "split contract group_key (genome_id; cluster_id on genome_clonal)",
        },
        "embedding_nn": {"cap": EMB_NN_CAP, "sampling": "deterministic linspace stride",
                         "role": "diagnostic only, never the gate scalar"},
        "models": list(MODEL_CHOICES),
        "seeds": list(args.seeds) if hasattr(args, "seeds") else list(DEFAULT_SEEDS),
        "n_boot": N_BOOT,
        "criteria": {
            "criterion_1": ("family rescue keep: of in-run evaluable cells with "
                            "embedding_vs_presence delta CI_lo>0 (expected 10/24), "
                            "count cells with route_vs_presence delta CI_lo>0; "
                            "ROUTE_FAILED counts as lost; pass >=3/10, full marks "
                            "10/10; family regressions (delta CI_hi<0) reported as "
                            "context, not part of the pass line"),
            "criterion_2": ("random/time no-drop (task definition): zero "
                            "route_vs_presence delta CI_hi<0 on random 17 "
                            "G1-PASS cells and all time evaluable cells; "
                            "ROUTE_FAILED cells are disclosed separately as a "
                            "coverage gap (fail-closed: never counted as a "
                            "regression, never counted as evidence of "
                            "no-drop)"),
        },
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--era-splits-dir", type=Path, default=DEFAULT_ERA_SPLITS_DIR)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--g1", type=Path, default=DEFAULT_G1)
    ap.add_argument("--gate-kmer", type=Path, default=DEFAULT_GATE_KMER)
    ap.add_argument("--gate-family", type=Path, default=DEFAULT_GATE_FAMILY)
    ap.add_argument("--gate-time", type=Path, default=DEFAULT_GATE_TIME)
    ap.add_argument("--gate-era", type=Path, default=DEFAULT_GATE_ERA)
    ap.add_argument("--fusion-v2", type=Path, default=DEFAULT_FUSION_V2)
    ap.add_argument("--stacking-v2", type=Path, default=DEFAULT_STACKING_V2)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--splits", default=",".join(ALL_SPLITS))
    ap.add_argument("--drugs")
    ap.add_argument("--models", default=",".join(MODEL_CHOICES))
    ap.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--gate-tol", type=float, default=GATE_TOL)
    ap.add_argument("--no-resume", action="store_true",
                    help="ignore per-split checkpoints and recompute everything")
    ap.add_argument("--self-check", action="store_true",
                    help="run pure-logic self-checks and exit")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()
    if args.n_boot != N_BOOT:
        raise SystemExit(f"n_boot must stay {N_BOOT} (pre-registered contract)")
    seeds = tuple(int(s) for s in args.seeds.split(","))
    if seeds != DEFAULT_SEEDS:
        raise SystemExit(f"seeds must stay {DEFAULT_SEEDS} (pre-registered contract)")
    args.seeds = seeds

    t0 = time.time()
    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
    mrd = load_script("amr_rescue_decomp", REPO / "experiments/rescue_decomposition.py")
    bind_key_to_family(mrd.key_to_family)
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    args.label_sha = label_sha
    models = tuple(args.models.split(","))
    splits = tuple(args.splits.split(","))
    if set(models) - set(MODEL_CHOICES):
        raise SystemExit("unknown model")
    if set(splits) - set(ALL_SPLITS):
        raise SystemExit("unknown split")
    if not args.features.is_file():
        raise SystemExit(f"feature cache not found: {args.features}")

    def split_path(name: str) -> Path:
        if name in ERA_SPLITS:
            return args.era_splits_dir / (name + ".npz")
        return args.splits_dir / (name + ".npz")

    # fail-closed: verify every requested split before any training
    for name in splits:
        m16.verified_split(split_path(name), labels, label_sha)

    lookup, feat_prov = m20.load_feature_lookup(args.features)
    cached_label_sha = feat_prov.get("labels_sha256")
    if cached_label_sha != label_sha:
        raise SystemExit(
            f"stale feature cache: labels_sha256 {cached_label_sha!r} != current {label_sha!r}")

    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    family_columns: dict[str, str] = {}
    for r in inventory.to_dict("records"):
        if str(r.get("feature_eligible", "")).lower() != "true":
            continue
        fam = str(r.get("family", "")).strip()
        if fam:
            family_columns[r["call_kind"] + ":" + r["gene_symbol"]] = fam
    drugs = args.drugs.split(",") if args.drugs else sorted(labels.drug.unique())

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    rows: list[dict] = []
    th_all: list[dict] = []
    feat_all: list[pd.DataFrame] = []
    for split in splits:
        ck_rows = out_dir / CHECKPOINT_NAME.format(split=split)
        if ck_rows.is_file() and not args.no_resume:
            part = pd.read_csv(ck_rows)
            rows.extend(part.to_dict("records"))
            ck_th = out_dir / TH_CHECKPOINT_NAME.format(split=split)
            if ck_th.is_file():
                th_all.extend(pd.read_csv(ck_th).to_dict("records"))
            ck_ft = out_dir / FEAT_CHECKPOINT_NAME.format(split=split)
            if ck_ft.is_file():
                # genome_id must stay str (e.g. "562.23470" -> 562.2347 as float)
                feat_all.append(pd.read_csv(ck_ft, dtype={"genome_id": str}))
            print(f"[gated-routing] split={split} resumed from checkpoint "
                  f"({len(part)} rows)", flush=True)
            continue
        sp, contract = m16.verified_split(split_path(split), labels, label_sha)
        sp = dict(sp)
        sp["split_name"] = split
        split_rows: list[dict] = []
        split_th: list[dict] = []
        split_feats: list[pd.DataFrame] = []
        for species in sorted(labels.species.unique()):
            for drug in drugs:
                r, th, ft = cell_rows(
                    m16, m20, labels, sp, contract, species, drug, records,
                    lookup, family_columns, mrd, models, seeds, label_sha,
                    dump_features=True)
                split_rows.extend(r)
                split_th.extend(th)
                split_feats.extend(ft)
        rows.extend(split_rows)
        th_all.extend(split_th)
        feat_all.extend(split_feats)
        pd.DataFrame(split_rows).to_csv(ck_rows, index=False, compression="gzip")
        if split_th:
            pd.DataFrame(split_th).to_csv(
                out_dir / TH_CHECKPOINT_NAME.format(split=split), index=False,
                compression="gzip")
        if split_feats:
            pd.concat(split_feats, ignore_index=True).to_csv(
                out_dir / FEAT_CHECKPOINT_NAME.format(split=split), index=False,
                compression="gzip")
        print(f"[gated-routing] split={split} done at {time.time() - t0:.0f}s "
              f"({len(split_rows)} rows, {len(split_th)} thresholds)", flush=True)

    frame = pd.DataFrame(rows)

    # quality gates (fail-closed)
    gate: dict[str, list[dict]] = {}
    gate["presence_kmer_random_clonal"] = presence_gate_kmer(
        frame, args.gate_kmer, args.gate_tol)
    for split, ref, tag in (("family", args.gate_family, "family"),
                            ("time", args.gate_time, "time"),
                            ("family_era_matched", args.gate_era, "era")):
        if split not in splits:
            continue
        checks = presence_embedding_gate_paired(frame, ref, split, args.gate_tol)
        gate[f"presence_{tag}"] = [c for c in checks if c.get("feature_set") == "presence"]
        gate[f"embedding_{tag}"] = [c for c in checks if c.get("feature_set") == "embedding"]
    failed = {k: [c for c in v if not c.get("pass", False)]
              for k, v in gate.items()}
    failed = {k: v for k, v in failed.items() if v}
    args.gate_all_pass = not failed
    if failed:
        raise SystemExit(f"reproduction gates FAILED: {json.dumps(failed, default=str)[:2000]}")

    metrics_cols = [
        "split", "species", "drug", "n_train", "n_test", "n_train_R", "n_test_R",
        "n_test_S", "bootstrap_unit", "n_test_groups", "labels_sha256",
        "test_frac_novel_family_any", "test_novel_family_frac_median",
        "test_frac_oov_any",
        "model", "feature_set", "auroc",
        *[f"auroc_seed{s}" for s in seeds],
        "auroc_presence", "auroc_embedding", "auroc_route_hard", "auroc_route_soft",
        "n_missing_embedding", "n_oof_splits", "route_error", "status",
    ]
    frame.reindex(columns=metrics_cols).to_csv(out_dir / "routing_metrics.csv", index=False)

    paired_cols = [
        "split", "species", "drug", "n_train", "n_test", "n_train_R", "n_test_R",
        "n_test_S", "bootstrap_unit", "n_test_groups", "labels_sha256",
        "test_frac_novel_family_any", "test_novel_family_frac_median",
        "test_frac_oov_any",
        "model", "status", "route_error",
        "auroc_presence", "auroc_embedding", "auroc_route_hard", "auroc_route_soft",
        *[f"delta_{tag}_{suffix}"
          for _a, _b, tag in DELTA_COMPARISONS
          for suffix in ("point", "ci_lo", "ci_hi")],
    ]
    paired = frame[frame.feature_set.eq("route_hard")][paired_cols].copy()
    paired.to_csv(out_dir / "paired_delta.csv", index=False)

    if th_all:
        th_frame = pd.DataFrame(th_all)
        th_cols = ["split", "species", "drug", "model", "seed", "n_oof_splits",
                   "t", "t_source", "oof_auroc_best", "oof_auroc_presence",
                   "oof_auroc_embedding",
                   "oof_auroc_route_hard", "oof_auroc_route_soft",
                   "oof_novelty_min", "oof_novelty_max", "oof_novelty_mean",
                   "oof_frac_novelty_gt_0", "n_grid", "n_argmax", "status"]
        th_frame.reindex(columns=th_cols).to_csv(
            out_dir / "routing_thresholds.csv", index=False, float_format="%.6f")

    if feat_all:
        feat_frame = pd.concat(feat_all, ignore_index=True)
        feat_frame.to_csv(out_dir / "novelty_test_features.csv.gz", index=False,
                          compression="gzip", float_format="%.6f")

    a_paired = pd.read_csv(args.fusion_v2) if args.fusion_v2.is_file() else None
    a2_paired = pd.read_csv(args.stacking_v2) if args.stacking_v2.is_file() else None
    g1_set = g1_pass_set(args.g1)
    a_path = a_path_criteria(a_paired, g1_set)
    a2_path = a2_path_criteria(a2_paired, g1_set)

    (out_dir / "routing_definition.json").write_text(
        json.dumps(routing_definition_json(args), indent=2) + "\n")

    write_summary(paired, g1_set, out_dir / "gated_routing_summary.md",
                  args, a_path, a2_path)

    provenance = {
        "labels_sha256": label_sha,
        "labels": str(args.labels),
        "splits_dir": str(args.splits_dir),
        "era_splits_dir": str(args.era_splits_dir),
        "splits_npz_sha256": {s: sha256_file(split_path(s)) for s in splits},
        "inventory": str(args.inventory),
        "inventory_sha256": sha256_file(args.inventory),
        "features": str(args.features),
        "features_sha256": sha256_file(args.features),
        "features_cache_sha256": feat_prov.get("sha256", ""),
        "features_dim": feat_prov.get("dim"),
        "arms": list(ARMS),
        "models": args.models,
        "seeds": ",".join(str(s) for s in seeds),
        "n_boot": N_BOOT,
        "gate_scalar": GATE_SCALAR,
        "soft_k": SOFT_K,
        "emb_nn_cap": EMB_NN_CAP,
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
        "a2_path_citation": a2_path,
        "host": platform.node(),
        "python": platform.python_version(),
        "elapsed_s": round(time.time() - t0, 1),
        "script": str(Path(__file__).resolve()),
        "script_sha256": sha256_file(Path(__file__).resolve()),
        "rescue_decomposition_sha256": sha256_file(
            REPO / "experiments/rescue_decomposition.py"),
    }
    (out_dir / "gated_routing_provenance.json").write_text(
        json.dumps(provenance, indent=2) + "\n")

    products = ["routing_metrics.csv", "paired_delta.csv", "routing_thresholds.csv",
                "novelty_test_features.csv.gz", "gated_routing_summary.md",
                "routing_definition.json", "gated_routing_provenance.json"]
    for name in products:
        p = out_dir / name
        (out_dir / (name + ".sha256")).write_text(f"{sha256_file(p)}  {name}\n")

    # drop per-split checkpoints only after full success
    for split in splits:
        for tpl in (CHECKPOINT_NAME, TH_CHECKPOINT_NAME, FEAT_CHECKPOINT_NAME):
            ck = out_dir / tpl.format(split=split)
            if ck.is_file():
                ck.unlink()

    n_ok = int((frame.status == "OK").sum())
    n_fail_route = int((frame.status == "ROUTE_FAILED").sum())
    print(f"[gated-routing] {len(frame)} rows ({n_ok} OK, {n_fail_route} ROUTE_FAILED) "
          f"-> {out_dir}; elapsed {time.time() - t0:.0f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
