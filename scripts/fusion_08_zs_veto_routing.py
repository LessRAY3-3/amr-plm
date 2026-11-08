#!/usr/bin/env python3
"""Task-A4.1: three-way routing + zs veto on the secondary gate.

A4 kept criterion 2 (random/time no-drop) but its secondary gate opened the
zs arm on cells where zs is harmful at test time. Worst case:
pip-tazo/logreg routed 0.724 vs pure embedding 0.959 (family) — OOF showed
embedding worse than presence (canon Δ = -0.214) so thr_delta admitted zs,
yet test emb+zs = 0.539 dragged the route down. D2 (zs_rescue_v2) profile:
zs (indep_esmc-600m) helps only 4/14 edge cells and significantly hurts
cefotaxime/ceftriaxone logreg — blind concat is unsafe.

FROZEN PLAN (written before any A4.1 execution; not tuned post-hoc):

A4.1-zs veto on the secondary gate (new; A4-1/A4-2/A4-3 otherwise unchanged)
  OOF evidence gate, evaluated per cell x model x seed on train-side OOF only:
      zs_ok = AUROC(oof_ez) > AUROC(oof_e)
  If zs_ok is False (zs arm not strictly better than pure embedding on OOF),
  VETO zs for the whole cell: embedding branch always selects pure embedding
  (use_zs = all False); secondary thresholds are not learned
  (secondary_source = "veto_oof_zs"; n_zs_oof = 0). Non-finite AUROCs
  (single-class OOF) fail-closed to veto.
  Rationale (from A4 routing_thresholds/paired_delta + D2 profile only;
  no A4.1 numbers consulted): A4 pip-tazo/logreg opened thr_delta on a
  negative canon Δ and routed zs despite OOF embedding being weak; requiring
  the zs arm itself to beat pure embedding on OOF blocks that class of error.
  "Not better" includes ties (strict > to keep zs).
  Profile conditions unchanged when zs_ok: D2 features mean_n_mut,
  presence_margin, canon Δ(emb) via (canon_delta_oof <= thr_delta) AND
  (n_mut_g <= thr_mut) AND (presence_margin_g >= thr_pm), thresholds learned
  on OOF with the A4 grid/tie-break, D2 defaults (0.85, 0.35, 0.0).
  DEFAULT_NO_OOF (no OOF at all) cannot verify zs_ok -> fail-closed no-zs
  (same as A4: non-finite canon already forced use_zs=False).

A4-2 margin gate on the all-embedding sentinel (unchanged from A4)
  After A3 threshold learning, if the selected t == -1 (all-embedding) but
  OOF embedding AUROC - OOF presence AUROC < MARGIN_OOF_LEAD, t = -1 is
  ineligible: re-select the smallest ACTIVE argmax among the remaining grid,
  else the pre-registered default t = 0 (same fallback semantics as A3).
  MARGIN_OOF_LEAD = 0.02.

A4-1 three-way route {presence, embedding, embedding+zs} (unchanged)
  zs arm = [embedding | zs genome stats] with zs stats (zs_max, zs_mean,
  n_alleles, n_oov) from results/zs_rescue_v2/scores/allele_score_
  indep_esmc-600m.csv (D2 best scheme; sha sidecar verified, fail-closed).
  Primary gate unchanged: novelty > t -> not-presence else presence.

A4-3 ROUTE_FAILED rescue (unchanged)
  On single-class OOF fold train with both classes present in full y_tr:
  retry with n_splits=2. On full-y_tr single-class: fall back to t=0 +
  no-zs secondary, status DEFAULT_NO_OOF (fail-closed).

Protocol otherwise mirrors fusion_07/A4 (logreg/rf/xgb, seeds 42/43/44,
StratifiedGroupKFold OOF folds=5 fold-seed=42, grouped paired bootstrap
B=10,000 seed 42, unit = contract group_key; five splits incl. era-matched).
Quality gates identical to A4.

Primary readout on this host is logreg/xgb; rf rows are non-canonical until
re-run on win4070 (cross-machine RF drift contract) — marked
pending_canonical_win4070 in the summary.

Criteria (same definitions as A4/A3):
  1. family rescue keep — of in-run cells with embedding_vs_presence CI_lo>0,
     count route_vs_presence CI_lo>0; pass >=3/10 (A3 hard baseline), ideal
     10/10; ROUTE_FAILED/DEFAULT_NO_OOF count as lost (fail-closed).
  2. random/time no-drop — zero route_vs_presence CI_hi<0 on random 17 G1
     PASS cells and all time evaluable cells; coverage gaps disclosed.
  Focus cells (task): pip-tazo/logreg route back toward pure embedding
  (~0.959); ampicillin/xgb and pip-tazo/rf route_vs_presence CI.

Outputs (results/gated_routing_v3/):
  routing_definition.json, paired_delta.csv, routing_thresholds.csv,
  novelty_test_features.csv.gz, gated_routing_v3_summary.md (+ .sha256,
  provenance). Five-column A / A2 / A3 / A4 / A4.1 comparison in summary;
  A4 numbers recomputed in-run from results/gated_routing_v2 (not modified).

Pure-logic helpers are exercised by tests/test_gated_routing_v3.py via the
``--self-check`` subprocess (test_gated_routing_v2.py precedent;
test_ci_hygiene whitelist untouched).

Usage (repo root): .venv/bin/python scripts/fusion_08_zs_veto_routing.py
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
DEFAULT_A3_PAIRED = REPO / "results/gated_routing/paired_delta.csv"
DEFAULT_A4_PAIRED = REPO / "results/gated_routing_v2/paired_delta.csv"
DEFAULT_ZS_SCORES = REPO / "results/zs_rescue_v2/scores/allele_score_indep_esmc-600m.csv"
DEFAULT_OUT_DIR = REPO / "results/gated_routing_v3"

FROZEN_SPLITS = ("random", "genome_clonal", "family", "time")
ERA_SPLITS = ("family_era_matched",)
ALL_SPLITS = FROZEN_SPLITS + ERA_SPLITS
# criteria-first evaluation order (checkpoints are per-split)
SPLIT_ORDER = ("family", "random", "time", "genome_clonal", "family_era_matched")
MODEL_CHOICES = ("logreg", "rf", "xgb")
DEFAULT_SEEDS = (42, 43, 44)
N_BOOT = 10_000
GATE_TOL = 1e-3
OOF_N_SPLITS = 5
OOF_FOLD_SEED = 42
GATE_SCALAR = "novel_family_frac"
EMB_NN_CAP = 2048
ZS_STATS = ("zs_max", "zs_mean", "n_alleles", "n_oov")

# --- frozen A4/A4.1 constants (see module docstring; do not retune post-hoc) ---
MARGIN_OOF_LEAD = 0.02
THR_MUT_DEFAULT = 0.85
THR_PM_DEFAULT = 0.35
THR_DELTA_DEFAULT = 0.0
THR_MUT_GRID = (0.5, 0.7, 0.8, 0.85, 0.9, 0.95, 1.0, float("inf"))
THR_PM_GRID = (0.0, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5)
THR_DELTA_GRID = (float("inf"), -0.3, -0.2, -0.1, 0.0, 0.05)
# A4.1: keep zs only if OOF zs arm strictly beats pure embedding (ties veto).
ZS_VETO_EPS = 0.0

CHECKPOINT_NAME = "checkpoint_{split}_rows.csv.gz"
TH_CHECKPOINT_NAME = "checkpoint_{split}_thresholds.csv.gz"
FEAT_CHECKPOINT_NAME = "checkpoint_{split}_novelty.csv.gz"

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

ARMS = ("presence", "embedding", "embedding_zs", "route")
ROUTE_ARM = "route"
DELTA_COMPARISONS = (
    ("embedding", "presence", "embedding_vs_presence"),
    ("embedding_zs", "presence", "embedding_zs_vs_presence"),
    ("route", "presence", "route_vs_presence"),
    ("route", "embedding", "route_vs_embedding"),
    ("route", "embedding_zs", "route_vs_embedding_zs"),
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


def margin_gate_t(t: float, oof_lead: float, margin: float = MARGIN_OOF_LEAD) -> tuple[float, str]:
    """A4-2: t=-1 is ineligible unless OOF embedding leads presence by >= margin.

    Returns (t, gate_action) where gate_action is 'kept' or 'blocked_minus1'.
    Non--1 thresholds pass through unchanged (margin only guards the
    all-embedding sentinel).
    """
    if t == -1.0 and oof_lead < margin:
        return t, "blocked_minus1"
    return t, "kept"


def reselect_after_margin_blocked(grid: np.ndarray, aucs: np.ndarray, nov: np.ndarray,
                                  blocked_minus1: bool) -> tuple[float, str]:
    """Smallest ACTIVE argmax excluding the blocked -1 sentinel; else t=0.

    Mirrors A3 tie-break (smallest active) on the reduced argmax set. Active
    means the threshold routes at least one OOF genome off-presence (t < max
    novelty). When the reduced argmax is empty or fully inactive, fall back to
    the pre-registered default t = 0.
    """
    if not blocked_minus1:
        raise ValueError("reselect called without a blocked -1")
    best = float(np.max(aucs))
    argmax = grid[aucs == best]
    argmax = argmax[argmax != -1.0]
    nov_max = float(np.max(nov))
    if len(argmax) == 0:
        return 0.0, "margin_default_zero"
    t_smallest = float(np.min(argmax))
    if t_smallest < nov_max:
        return t_smallest, "margin_argmax_smallest"
    return 0.0, "margin_default_zero"


def learn_threshold_with_margin(y_tr, oof_p, oof_e, nov, auroc_fn,
                                margin: float = MARGIN_OOF_LEAD) -> tuple[float, dict]:
    """A3 learn_threshold + A4-2 margin gate on the t=-1 sentinel.

    Falls back to fusion_06 for grid construction and base learning, then
    applies the margin. When -1 is blocked, re-selects among non--1 argmax
    values with the same active/default rules.
    """
    f06 = _fusion06()
    grid = f06.threshold_grid(nov)
    aucs = np.array([auroc_fn(y_tr, np.where(nov > t, oof_e, oof_p)) for t in grid])
    if not np.all(np.isfinite(aucs)):
        raise RouteOOFError("non-finite OOF AUROC on threshold grid")
    best = float(aucs.max())
    argmax = grid[aucs == best]
    nov_max = float(np.max(nov))
    t_smallest = float(argmax.min())
    oof_lead = float(auroc_fn(y_tr, oof_e) - auroc_fn(y_tr, oof_p))
    if t_smallest < nov_max:
        t0, source0 = t_smallest, "argmax_smallest"
    else:
        t0, source0 = 0.0, "default_zero"
    t, action = margin_gate_t(t0, oof_lead, margin)
    if action == "blocked_minus1":
        t, source0 = reselect_after_margin_blocked(grid, aucs, nov, True)
    stats = {
        "t": float(t),
        "t_source": source0,
        "margin_action": action,
        "oof_lead_e_minus_p": oof_lead,
        "margin": float(margin),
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
    return float(t), stats


_F06 = None


def _fusion06():
    global _F06
    if _F06 is None:
        _F06 = load_script("amr_fusion06", REPO / "scripts" / "fusion_06_gated_routing.py")
    return _F06


def zs_oof_evidence_ok(oof_e, oof_ez, y_tr, auroc_fn) -> tuple[bool, float, float]:
    """A4.1-zs veto: keep zs only if OOF zs arm strictly beats pure embedding.

    Returns (zs_ok, auroc_e, auroc_ez). Non-finite AUROCs (single-class OOF)
    fail-closed to veto. Ties (lead <= ZS_VETO_EPS) veto zs.
    """
    a_e = float(auroc_fn(y_tr, oof_e))
    a_ez = float(auroc_fn(y_tr, oof_ez))
    if not (np.isfinite(a_e) and np.isfinite(a_ez)):
        return False, a_e, a_ez
    return bool((a_ez - a_e) > ZS_VETO_EPS), a_e, a_ez


def secondary_use_zs(n_mut: np.ndarray, presence_margin: np.ndarray,
                     canon_delta_oof: float, thr_mut: float, thr_pm: float,
                     thr_delta: float, zs_ok: bool = True) -> np.ndarray:
    """Boolean mask: which genomes take the zs arm on the embedding branch.

    A4.1: zs_ok=False (OOF zs arm not better than pure embedding) vetoes the
    whole cell — return all False before any profile condition. NaN n_mut
    (no scored allele) never routes to zs. Cell-level canon_delta gates the
    whole cell (train-side OOF statistic only).
    """
    n_mut = np.asarray(n_mut, dtype=float)
    presence_margin = np.asarray(presence_margin, dtype=float)
    if not zs_ok:
        return np.zeros(len(n_mut), dtype=bool)
    if not np.isfinite(canon_delta_oof) or canon_delta_oof > thr_delta:
        return np.zeros(len(n_mut), dtype=bool)
    mask = (n_mut <= thr_mut) & (presence_margin >= thr_pm) & np.isfinite(n_mut)
    return mask.astype(bool)


def route_three_way(p_p: np.ndarray, p_ez: np.ndarray, p_e: np.ndarray,
                    nov: np.ndarray, t: float, use_zs: np.ndarray) -> np.ndarray:
    """presence if nov <= t; else embedding+zs where use_zs else embedding."""
    nov = np.asarray(nov, dtype=float)
    on_embed = nov > t
    out = np.asarray(p_p, dtype=float).copy()
    out[on_embed & ~use_zs] = np.asarray(p_e, dtype=float)[on_embed & ~use_zs]
    out[on_embed & use_zs] = np.asarray(p_ez, dtype=float)[on_embed & use_zs]
    return out


def learn_secondary(oof_p, oof_e, oof_ez, y_tr, nov, t, n_mut, auroc_fn,
                    thr_mut_grid=THR_MUT_GRID, thr_pm_grid=THR_PM_GRID,
                    thr_delta_grid=THR_DELTA_GRID) -> dict:
    """A4.1: OOF zs-evidence veto, then learn (thr_mut, thr_pm, thr_delta).

    Veto first: if AUROC(oof_ez) <= AUROC(oof_e) (or non-finite), zs is
    forbidden for the cell — secondary_source='veto_oof_zs', n_zs_oof=0,
    thresholds left at D2 defaults (unused). Otherwise identical to A4 grid
    learning; ties -> fewest zs routes, then D2 default, then largest thr_mut.
    """
    nov = np.asarray(nov, dtype=float)
    on_embed = nov > t
    pm = np.abs(np.asarray(oof_p, dtype=float) - 0.5)
    n_mut = np.asarray(n_mut, dtype=float)
    canon = float(auroc_fn(y_tr, oof_e) - auroc_fn(y_tr, oof_p))
    zs_ok, a_e, a_ez = zs_oof_evidence_ok(oof_e, oof_ez, y_tr, auroc_fn)
    defaults = {
        "thr_mut": THR_MUT_DEFAULT, "thr_pm": THR_PM_DEFAULT,
        "thr_delta": THR_DELTA_DEFAULT,
    }
    if not zs_ok:
        return {
            **defaults, "canon_delta_oof": canon,
            "secondary_source": "veto_oof_zs",
            "oof_auroc_route": float(auroc_fn(
                y_tr, np.where(nov > t, oof_e, oof_p))),
            "n_zs_oof": 0, "n_grid_secondary": 0,
            "zs_vetoed": True,
            "oof_auroc_embedding": a_e, "oof_auroc_embedding_zs": a_ez,
            "oof_lead_zs_minus_e": a_ez - a_e,
        }
    if not np.any(on_embed):
        return {
            **defaults, "canon_delta_oof": canon,
            "secondary_source": "default_no_embed_branch",
            "oof_auroc_route": float(auroc_fn(
                y_tr, np.where(nov > t, oof_e, oof_p))),
            "n_zs_oof": 0, "n_grid_secondary": 0,
            "zs_vetoed": False,
            "oof_auroc_embedding": a_e, "oof_auroc_embedding_zs": a_ez,
            "oof_lead_zs_minus_e": a_ez - a_e,
        }
    n_zs_by: dict[tuple[float, float, float], int] = {}
    aucs: dict[tuple[float, float, float], float] = {}
    for thr_mut in thr_mut_grid:
        for thr_pm in thr_pm_grid:
            for thr_delta in thr_delta_grid:
                use = secondary_use_zs(n_mut, pm, canon, thr_mut, thr_pm, thr_delta)
                use = use & on_embed
                routed = route_three_way(oof_p, oof_ez, oof_e, nov, t, use)
                aucs[(thr_mut, thr_pm, thr_delta)] = float(auroc_fn(y_tr, routed))
                n_zs_by[(thr_mut, thr_pm, thr_delta)] = int(use.sum())
    if not all(np.isfinite(v) for v in aucs.values()):
        raise RouteOOFError("non-finite OOF AUROC in secondary grid")
    best = max(aucs.values())
    winners = [k for k, v in aucs.items() if v == best]
    # ties: fewest zs-routed OOF genomes, then closest to D2 default on
    # (thr_mut, thr_pm, thr_delta) order, then largest thr_mut
    d2 = (THR_MUT_DEFAULT, THR_PM_DEFAULT, THR_DELTA_DEFAULT)

    def _dist(k):
        tm, tp, td = k
        tm_f = 1e9 if not np.isfinite(tm) else tm
        d2m = 1e9 if not np.isfinite(d2[0]) else d2[0]
        return (abs(tm_f - d2m), abs(tp - d2[1]), abs(td - d2[2]))

    winners.sort(key=lambda k: (n_zs_by[k], _dist(k), - (k[0] if np.isfinite(k[0]) else 1e9)))
    thr_mut, thr_pm, thr_delta = winners[0]
    use_best = secondary_use_zs(n_mut, pm, canon, thr_mut, thr_pm, thr_delta,
                                zs_ok=True) & on_embed
    return {
        "thr_mut": float(thr_mut) if np.isfinite(thr_mut) else float("inf"),
        "thr_pm": float(thr_pm),
        "thr_delta": float(thr_delta),
        "canon_delta_oof": canon,
        "secondary_source": "oof_grid",
        "oof_auroc_route": aucs[(thr_mut, thr_pm, thr_delta)],
        "n_zs_oof": int(use_best.sum()),
        "n_grid_secondary": len(aucs),
        "zs_vetoed": False,
        "oof_auroc_embedding": a_e, "oof_auroc_embedding_zs": a_ez,
        "oof_lead_zs_minus_e": a_ez - a_e,
    }


def genome_n_mut_map(scores: pd.DataFrame) -> dict[str, float]:
    """allele -> n_mut from the zs score table (finite required)."""
    if not np.isfinite(scores["n_mut"].astype(float)).all():
        raise SystemExit("zs score table has non-finite n_mut — fail closed")
    return dict(zip(scores["allele"].astype(str), scores["n_mut"].astype(float)))


def mean_n_mut_for_alleles(alleles: list[str], n_mut_map: dict[str, float]) -> float:
    """Mean n_mut over scored carried alleles; NaN when none scored."""
    vals = [n_mut_map[a] for a in alleles if a in n_mut_map]
    if not vals:
        return float("nan")
    return float(np.mean(vals))


def self_check() -> int:
    """Pure-logic assertions on synthetic inputs; no artifact is read."""
    # --- A4-2 margin gate ---
    t, action = margin_gate_t(-1.0, 0.0188, 0.02)
    assert t == -1.0 and action == "blocked_minus1", (t, action)
    t, action = margin_gate_t(-1.0, 0.02, 0.02)
    assert action == "kept", (t, action)
    t, action = margin_gate_t(0.0, -0.2, 0.02)
    assert t == 0.0 and action == "kept", (t, action)

    def auroc_simple(y, s):
        y = np.asarray(y)
        s = np.asarray(s)
        pos, neg = s[y == 1], s[y == 0]
        if len(pos) == 0 or len(neg) == 0:
            return float("nan")
        return float((pos[:, None] > neg[None, :]).mean()
                     + 0.5 * (pos[:, None] == neg[None, :]).mean())

    y = np.array([0, 0, 1, 1])
    # presence imperfect, embedding clearly better (lead > 0.02)
    oof_p = np.array([0.1, 0.6, 0.4, 0.9])   # one ranking error -> AUROC 0.75
    oof_e = np.array([0.1, 0.2, 0.8, 0.9])   # perfect -> AUROC 1.0
    nov0 = np.zeros(4)
    t, stats = learn_threshold_with_margin(y, oof_p, oof_e, nov0, auroc_simple, 0.02)
    assert stats["margin_action"] == "kept", (t, stats)
    assert stats["oof_lead_e_minus_p"] >= 0.02, stats
    # zero lead (e ranks same as p): -1 ineligible -> default_zero
    t2, st2 = learn_threshold_with_margin(y, oof_p, oof_p.copy(), nov0,
                                          auroc_simple, 0.02)
    assert st2["margin_action"] == "blocked_minus1" and t2 == 0.0, (t2, st2)
    assert margin_gate_t(-1.0, 0.0188, 0.02)[1] == "blocked_minus1"
    assert margin_gate_t(-1.0, 0.05, 0.02)[1] == "kept"
    assert margin_gate_t(0.0, -0.2, 0.02) == (0.0, "kept")
    # reselect with a non--1 active argmax available
    grid = np.array([-1.0, 0.0, 0.05, 2.0])
    aucs = np.array([0.9, 0.9, 0.85, 0.7])  # -1 and 0.0 tie at best; -1 blocked
    nov = np.array([0.0, 0.0, 0.1, 0.2])
    t3, src3 = reselect_after_margin_blocked(grid, aucs, nov, True)
    assert t3 == 0.0 and src3 == "margin_argmax_smallest", (t3, src3)

    # --- secondary use_zs ---
    n_mut = np.array([0.7, 0.9, np.nan, 0.8])
    pm = np.array([0.4, 0.4, 0.4, 0.3])
    use = secondary_use_zs(n_mut, pm, canon_delta_oof=-0.1,
                           thr_mut=0.85, thr_pm=0.35, thr_delta=0.0)
    assert use.tolist() == [True, False, False, False], use
    use2 = secondary_use_zs(n_mut, pm, 0.05, 0.85, 0.35, 0.0)
    assert not use2.any(), use2  # cell-level delta gate closed
    use3 = secondary_use_zs(n_mut, pm, -0.1, 0.85, 0.35, float("inf"))
    assert use3.tolist() == [True, False, False, False], use3

    # --- three-way route ---
    p_p = np.array([0.1, 0.2, 0.9, 0.8])
    p_e = np.array([0.3, 0.4, 0.5, 0.6])
    p_ez = np.array([0.35, 0.45, 0.55, 0.65])
    nov = np.array([0.0, 0.1, 0.0, 1.0])
    use = np.array([False, True, False, True])
    out = route_three_way(p_p, p_ez, p_e, nov, t=0.05, use_zs=use)
    assert out[0] == p_p[0], out          # nov <= t -> presence
    assert out[1] == p_ez[1], out         # embed branch + use_zs
    assert out[2] == p_p[2], out          # nov <= t
    assert out[3] == p_ez[3], out         # embed branch + use_zs

    # --- A4.1 zs OOF-evidence veto ---
    # zs arm not better than pure embedding -> veto (including ties)
    ok1, ae1, aez1 = zs_oof_evidence_ok(oof_e, oof_e, y, auroc_simple)
    assert not ok1 and ae1 == aez1, (ok1, ae1, aez1)
    # zs strictly better than a imperfect embedding -> keep
    oof_e_weak = np.array([0.1, 0.6, 0.4, 0.9])   # same ranking as presence -> 0.75
    oof_ez_better = np.array([0.05, 0.15, 0.85, 0.95])  # perfect -> 1.0
    ok2, ae2, aez2 = zs_oof_evidence_ok(oof_e_weak, oof_ez_better, y, auroc_simple)
    assert ok2 and aez2 > ae2, (ok2, ae2, aez2)
    # non-finite (single-class) fail-closed veto
    ok3, _, _ = zs_oof_evidence_ok(np.array([0.1, 0.2]), np.array([0.3, 0.4]),
                                   np.array([1, 1]), auroc_simple)
    assert not ok3, ok3
    # secondary_use_zs honors zs_ok=False regardless of profile
    use_v = secondary_use_zs(n_mut, pm, -0.1, 0.85, 0.35, 0.0, zs_ok=False)
    assert not use_v.any(), use_v

    # --- secondary learning: zs helps on synthetic OOF -> picks zs grid point
    rng = np.random.default_rng(0)
    n = 200
    y_s = rng.integers(0, 2, size=n)
    nov_s = (rng.random(n) > 0.5).astype(float) * 0.2
    n_mut_s = rng.uniform(0.5, 1.0, size=n)
    pm_s = rng.uniform(0.0, 0.5, size=n)
    base = rng.random(n)
    oof_p_s = np.where(y_s == 1, base + 0.1, base)
    oof_e_s = oof_p_s.copy()
    # zs arm perfect when n_mut low and pm high; force clear OOF ez > e
    good = (n_mut_s <= 0.85) & (pm_s >= 0.35)
    oof_ez_s = np.where(good, y_s * 0.9 + 0.05, oof_e_s - 0.01 * (1 - y_s))
    # ensure AUROC(ez) > AUROC(e) for the veto gate
    assert auroc_simple(y_s, oof_ez_s) > auroc_simple(y_s, oof_e_s)
    sec = learn_secondary(oof_p_s, oof_e_s, oof_ez_s, y_s, nov_s, t=0.05,
                          n_mut=n_mut_s, auroc_fn=auroc_simple)
    assert sec["secondary_source"] == "oof_grid", sec
    assert not sec.get("zs_vetoed", False), sec
    assert sec["n_zs_oof"] > 0, sec
    assert sec["thr_delta"] <= 0.05, sec
    # no embedding branch -> default fallback (zs_ok still computed)
    sec2 = learn_secondary(oof_p_s, oof_e_s, oof_ez_s, y_s, np.zeros(n), t=0.0,
                           n_mut=n_mut_s, auroc_fn=auroc_simple)
    assert sec2["secondary_source"] == "default_no_embed_branch", sec2
    # OOF zs not better than embedding -> veto, no zs routes
    sec3 = learn_secondary(oof_p_s, oof_e_s, oof_e_s.copy(), y_s, nov_s, t=0.05,
                           n_mut=n_mut_s, auroc_fn=auroc_simple)
    assert sec3["secondary_source"] == "veto_oof_zs", sec3
    assert sec3["zs_vetoed"] and sec3["n_zs_oof"] == 0, sec3
    use3 = secondary_use_zs(n_mut_s, pm_s, sec3["canon_delta_oof"],
                            sec3["thr_mut"], sec3["thr_pm"], sec3["thr_delta"],
                            zs_ok=not sec3["zs_vetoed"])
    assert not use3.any(), use3

    # --- n_mut helpers ---
    nm = genome_n_mut_map(pd.DataFrame({"allele": ["A", "B"], "n_mut": [1, 3]}))
    assert mean_n_mut_for_alleles(["A", "B", "Z"], nm) == 2.0
    assert np.isnan(mean_n_mut_for_alleles(["Z"], nm))

    print("SELF-CHECK OK")
    return 0


# ---------------------------------------------------------------------------
# OOF machinery (delegates novelty to fusion_06; adds zs arm + secondary)
# ---------------------------------------------------------------------------


def oof_base_scores(m16, model: str, X, y_tr, groups, seeds, n_splits):
    f06 = _fusion06()
    return f06.oof_base_scores(m16, model, X, y_tr, groups, seeds, n_splits)


def oof_fold_count(groups, y_tr) -> int:
    f06 = _fusion06()
    return f06.oof_fold_count(groups, y_tr)


def oof_novelty_scores(y_tr, groups, tr_genomes, records, family_columns, mrd, n_splits):
    f06 = _fusion06()
    return f06.oof_novelty_scores(
        y_tr, groups, tr_genomes, records, family_columns, mrd, n_splits)


def build_zs_lookup(scores_path: Path, labels, sp, inventory, records) -> dict[str, list[float]]:
    """Per-genome zs stats from the indep_esmc-600m table (zs_07 semantics)."""
    f06 = _fusion06()
    del f06  # sidecar check lives in zs_07; reimplemented to avoid hard dep
    side = scores_path.with_suffix(".csv.sha256")
    if scores_path.name.endswith(".csv"):
        side = Path(str(scores_path) + ".sha256")
    if not side.is_file():
        raise SystemExit(f"missing sha256 sidecar: {side}")
    want = side.read_text().split()[0]
    got = sha256_file(scores_path)
    if want != got:
        raise SystemExit(f"sha256 mismatch for {scores_path.name}: {got} != {want}")
    scores = pd.read_csv(scores_path, dtype={"allele": str})
    dllr_map = dict(zip(scores.allele.astype(str), scores.dllr.astype(float)))

    split_genomes = set(
        labels.iloc[np.concatenate([sp["train_idx"], sp["test_idx"]])].genome_id)
    train_genomes = set(labels.iloc[sp["train_idx"]].genome_id)
    vocab = {key for g in train_genomes for key in records.get(g, {})}

    zs07 = load_script("amr_zs07", REPO / "scripts" / "zs_07_rescue_family_eval.py")
    bla = inventory[
        inventory.call_kind.eq("bla_protein")
        & inventory.feature_eligible.str.lower().eq("true")
    ].copy()
    bla["allele"] = bla.gene_symbol.map(zs07.allele_id)
    bla = bla.dropna(subset=["allele"])
    carried = bla[bla.genome_id.isin(split_genomes)].groupby("genome_id").agg(
        symbols=("gene_symbol", lambda s: sorted(set(s))),
        alleles=("allele", lambda s: sorted(set(s))),
    )
    lookup: dict[str, list[float]] = {}
    for genome in sorted(split_genomes):
        rec = carried.loc[genome] if genome in carried.index else None
        symbols = rec["symbols"] if rec is not None else []
        alleles = rec["alleles"] if rec is not None else []
        scored = [dllr_map[a] for a in alleles if a in dllr_map]
        n_oov = sum(1 for sym in symbols if f"bla_protein:{sym}" not in vocab)
        lookup[genome] = [
            float(max(scored)) if scored else 0.0,
            float(sum(scored) / len(scored)) if scored else 0.0,
            float(len(scored)),
            float(n_oov),
        ]
    return lookup


def build_n_mut_lookup(scores_path: Path, labels, sp, inventory) -> dict[str, float]:
    """Per-genome mean n_mut over scored carried alleles (NaN if none)."""
    scores = pd.read_csv(scores_path, dtype={"allele": str})
    n_mut_map = genome_n_mut_map(scores)
    split_genomes = set(
        labels.iloc[np.concatenate([sp["train_idx"], sp["test_idx"]])].genome_id)
    zs07 = load_script("amr_zs07", REPO / "scripts" / "zs_07_rescue_family_eval.py")
    bla = inventory[
        inventory.call_kind.eq("bla_protein")
        & inventory.feature_eligible.str.lower().eq("true")
    ].copy()
    bla["allele"] = bla.gene_symbol.map(zs07.allele_id)
    bla = bla.dropna(subset=["allele"])
    carried = bla[bla.genome_id.isin(split_genomes)].groupby("genome_id").allele.apply(
        lambda s: sorted(set(s))).to_dict()
    return {g: mean_n_mut_for_alleles(carried.get(g, []), n_mut_map)
            for g in split_genomes}


def build_matrix(parts: dict, keys: tuple[str, ...]):
    from scipy import sparse

    if len(keys) == 1:
        return parts[keys[0]]
    return sparse.hstack([sparse.csr_matrix(parts[k]) for k in keys], format="csr")


# ---------------------------------------------------------------------------
# Cell evaluation
# ---------------------------------------------------------------------------


def cell_rows(m16, m20, labels, sp, contract, species, drug, records, lookup,
              family_columns, mrd, models, seeds, label_sha, zs_lookup,
              n_mut_lookup) -> tuple[list[dict], list[dict], list[pd.DataFrame]]:
    from sklearn.feature_extraction import DictVectorizer

    f06 = _fusion06()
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
    vectorizer = DictVectorizer(sparse=True)
    x_p_tr = vectorizer.fit_transform([records.get(g, {}) for g in tr_genomes])
    x_p_te = vectorizer.transform([records.get(g, {}) for g in te_genomes])
    if x_p_tr.shape[1] == 0:
        raise ValueError(f"no presence training features in cell {species}/{drug}")
    x_e_tr, miss_tr = m20.feature_matrix(lookup, tr_genomes)
    x_e_te, miss_te = m20.feature_matrix(lookup, te_genomes)
    z_tr = np.array([zs_lookup.get(g, [0.0] * 4) for g in tr_genomes], dtype=np.float64)
    z_te = np.array([zs_lookup.get(g, [0.0] * 4) for g in te_genomes], dtype=np.float64)
    x_ez_tr = build_matrix({"e": x_e_tr, "z": z_tr}, ("e", "z"))
    x_ez_te = build_matrix({"e": x_e_te, "z": z_te}, ("e", "z"))
    groups_tr = sp["group_ids"][tr]
    groups_te = sp["group_ids"][te]
    test_two_class = len(set(y_te)) == 2
    n_splits = oof_fold_count(groups_tr, y_tr)

    vocab = set(vectorizer.vocabulary_)
    train_families = {mrd.key_to_family(k, family_columns) for k in vocab}
    feat_te = f06.test_novelty_features(
        te_genomes, records, family_columns, mrd, vocab, train_families,
        x_e_tr, x_e_te)
    feat_te.insert(0, "split", summary["split"])
    feat_te.insert(1, "species", species)
    feat_te.insert(2, "drug", drug)
    feat_te.insert(3, "y", y_te)
    nov_te = feat_te[GATE_SCALAR].to_numpy(dtype=float)
    n_mut_te = np.array([n_mut_lookup.get(g, float("nan")) for g in te_genomes],
                        dtype=float)
    n_mut_tr = np.array([n_mut_lookup.get(g, float("nan")) for g in tr_genomes],
                        dtype=float)
    summary["test_frac_novel_family_any"] = float(np.mean(nov_te > 0))
    summary["test_novel_family_frac_median"] = float(np.median(nov_te))
    summary["test_frac_oov_any"] = float((feat_te["frac_oov"] > 0).mean())

    scores_by: dict[tuple[str, str], list[np.ndarray]] = {}
    for model in models:
        for fs_name, X_tr, X_te in (
                ("presence", x_p_tr, x_p_te),
                ("embedding", x_e_tr, x_e_te),
                ("embedding_zs", x_ez_tr, x_ez_te)):
            scores_by[(model, fs_name)] = m16._seed_scores(model, X_tr, y_tr, X_te, seeds)

    route_status: dict[str, str | None] = {m: None for m in models}
    route_error: dict[str, str] = {}
    route_scores_by: dict[tuple[str, str], list[np.ndarray]] = {}
    used_n_splits_by: dict[str, int] = {}
    th_rows: list[dict] = []

    def _auroc(y, s):
        return m16.metric_fn("auroc", y, s)

    def _default_no_oof_route(model: str, why: str) -> None:
        """A4-3: structural OOF failure -> t=0 + D2 defaults (fail-closed)."""
        route_status[model] = "DEFAULT_NO_OOF"
        route_error[model] = why
        t_def = 0.0
        sec = {
            "thr_mut": THR_MUT_DEFAULT, "thr_pm": THR_PM_DEFAULT,
            "thr_delta": THR_DELTA_DEFAULT,
            "canon_delta_oof": float("nan"),
            "secondary_source": "d2_default_no_oof",
            "oof_auroc_route": float("nan"), "n_zs_oof": 0,
            "n_grid_secondary": 0,
            "zs_vetoed": True,
            "oof_auroc_embedding": float("nan"),
            "oof_auroc_embedding_zs": float("nan"),
            "oof_lead_zs_minus_e": float("nan"),
        }
        stats = {
            "t": t_def, "t_source": "default_zero_no_oof",
            "margin_action": "n/a", "oof_lead_e_minus_p": float("nan"),
            "margin": MARGIN_OOF_LEAD, "oof_auroc_best": float("nan"),
            "oof_auroc_presence": float("nan"),
            "oof_auroc_embedding": float("nan"),
            "oof_novelty_min": float("nan"), "oof_novelty_max": float("nan"),
            "oof_novelty_mean": float("nan"),
            "oof_frac_novelty_gt_0": float("nan"),
            "n_grid": 0, "n_argmax": 0,
        }
        p_means = {fs: np.mean(np.stack(scores_by[(model, fs)]), axis=0)
                   for fs in ("presence", "embedding", "embedding_zs")}
        pm_te = np.abs(p_means["presence"] - 0.5)
        use = secondary_use_zs(n_mut_te, pm_te, float("nan"),
                               sec["thr_mut"], sec["thr_pm"], sec["thr_delta"],
                               zs_ok=False)
        route_scores_by[(model, "route")] = [
            route_three_way(p, p_ez, p_e, nov_te, t_def, use)
            for p, p_e, p_ez in zip(
                scores_by[(model, "presence")],
                scores_by[(model, "embedding")],
                scores_by[(model, "embedding_zs")])]
        used_n_splits_by[model] = 0
        for seed in seeds:
            th_rows.append({
                **summary, "model": model, "seed": seed, "n_oof_splits": 0,
                **stats, **{f"sec_{k}": v for k, v in sec.items()},
                "status": "DEFAULT_NO_OOF",
            })

    for model in models:
        model_n_splits = n_splits
        try:
            oof_p = oof_base_scores(m16, model, x_p_tr, y_tr, groups_tr, seeds, model_n_splits)
            oof_e = oof_base_scores(m16, model, x_e_tr, y_tr, groups_tr, seeds, model_n_splits)
            oof_ez = oof_base_scores(m16, model, x_ez_tr, y_tr, groups_tr, seeds, model_n_splits)
            nov_oof = oof_novelty_scores(
                y_tr, groups_tr, tr_genomes, records, family_columns, mrd, model_n_splits)
        except (RouteOOFError, _fusion06().RouteOOFError) as exc:
            msg = str(exc)
            if "single-class OOF fold train" in msg and len(set(y_tr)) == 2 and model_n_splits > 2:
                try:
                    model_n_splits = 2
                    oof_p = oof_base_scores(m16, model, x_p_tr, y_tr, groups_tr, seeds, 2)
                    oof_e = oof_base_scores(m16, model, x_e_tr, y_tr, groups_tr, seeds, 2)
                    oof_ez = oof_base_scores(m16, model, x_ez_tr, y_tr, groups_tr, seeds, 2)
                    nov_oof = oof_novelty_scores(
                        y_tr, groups_tr, tr_genomes, records, family_columns, mrd, 2)
                except (RouteOOFError, _fusion06().RouteOOFError) as exc2:
                    _default_no_oof_route(model, f"{msg} | retry2: {exc2}")
                    continue
            else:
                _default_no_oof_route(model, msg)
                continue
        route_scores_by[(model, "route")] = []
        ok = True
        used_n_splits_by[model] = model_n_splits
        for i, seed in enumerate(seeds):
            p_p = scores_by[(model, "presence")][i]
            p_e = scores_by[(model, "embedding")][i]
            p_ez = scores_by[(model, "embedding_zs")][i]
            try:
                t, stats = learn_threshold_with_margin(
                    y_tr, oof_p[seed], oof_e[seed], nov_oof, _auroc, MARGIN_OOF_LEAD)
                sec = learn_secondary(
                    oof_p[seed], oof_e[seed], oof_ez[seed], y_tr, nov_oof, t,
                    n_mut_tr, _auroc)
                pm_oof = np.abs(oof_p[seed] - 0.5)
                zs_ok = not bool(sec.get("zs_vetoed", False))
                use_oof = secondary_use_zs(
                    n_mut_tr, pm_oof, sec["canon_delta_oof"],
                    sec["thr_mut"], sec["thr_pm"], sec["thr_delta"],
                    zs_ok=zs_ok)
                oof_route = route_three_way(
                    oof_p[seed], oof_ez[seed], oof_e[seed], nov_oof, t, use_oof)
                stats["oof_auroc_route"] = float(_auroc(y_tr, oof_route))
            except RouteOOFError as exc:
                route_status[model] = "ROUTE_FAILED"
                route_error[model] = str(exc)
                ok = False
                break
            # test-time secondary: cell-level canon from OOF; per-genome pm from
            # in-run presence scores (no test labels); A4.1 veto is cell-level
            pm_te_seed = np.abs(p_p - 0.5)
            use_te = secondary_use_zs(
                n_mut_te, pm_te_seed, sec["canon_delta_oof"],
                sec["thr_mut"], sec["thr_pm"], sec["thr_delta"],
                zs_ok=zs_ok)
            route_scores_by[(model, "route")].append(
                route_three_way(p_p, p_ez, p_e, nov_te, t, use_te))
            th_rows.append({
                **summary, "model": model, "seed": seed,
                "n_oof_splits": used_n_splits_by.get(model, 0),
                **stats,
                **{f"sec_{k}": (v if not isinstance(v, float) or np.isfinite(v)
                                or k in ("thr_mut",) else v)
                   for k, v in sec.items()},
                "status": "OK",
            })
        if not ok:
            route_scores_by.pop((model, "route"), None)
            th_rows = [r for r in th_rows
                       if not (r["model"] == model and r["split"] == summary["split"]
                               and r["species"] == species and r["drug"] == drug)]

    arm_scores: dict[tuple[str, str], list[np.ndarray]] = dict(scores_by)
    for model in models:
        if (model, "route") in route_scores_by:
            arm_scores[(model, "route")] = route_scores_by[(model, "route")]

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
        route_fail = route_status.get(model) in ("ROUTE_FAILED", "DEFAULT_NO_OOF")
        route_default = route_status.get(model) == "DEFAULT_NO_OOF"
        for fs in ARMS:
            per_seed = [float(m16.metric_fn("auroc", y_te, s))
                        for s in arm_scores.get((model, fs), [])]
            if per_seed and len(per_seed) != len(seeds):
                raise ValueError(f"per-seed AUROCs ({len(per_seed)}) != seeds {seeds}")
            if fs == "route" and route_status.get(model) == "ROUTE_FAILED":
                status = "ROUTE_FAILED"
            elif fs == "route" and route_default:
                status = "DEFAULT_NO_OOF"
            elif fs == "route" and not per_seed:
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
                "auroc_embedding_zs": arm_auroc[(model, "embedding_zs")],
                "auroc_route": arm_auroc[(model, "route")],
                "n_missing_embedding": int(miss_tr + miss_te),
                "n_oof_splits": used_n_splits_by.get(model, 0) if not route_fail else 0,
                "route_error": route_error.get(model, ""),
                "status": status,
                **{f"delta_{tag}_{suffix}": deltas[(model, tag)][i]
                   for _a, _b, tag in DELTA_COMPARISONS
                   for i, suffix in enumerate(("point", "ci_lo", "ci_hi"))},
            })
    return rows, th_rows, [feat_te]


# ---------------------------------------------------------------------------
# Gates (reuse fusion_06)
# ---------------------------------------------------------------------------


def g1_pass_set(g1_path: Path) -> set[tuple[str, str]]:
    return _fusion06().g1_pass_set(g1_path)


def presence_gate_kmer(frame, ref_path, tol):
    return _fusion06().presence_gate_kmer(frame, ref_path, tol)


def presence_embedding_gate_paired(frame, ref_path, split, tol):
    return _fusion06().presence_embedding_gate_paired(frame, ref_path, split, tol)


def a_path_criteria(paired, g1):
    return _fusion06().a_path_criteria(paired, g1)


def a2_path_criteria(paired, g1):
    return _fusion06().a2_path_criteria(paired, g1)


# ---------------------------------------------------------------------------
# Summary (A4.1 vs A4 / A3 / A2 / A)
# ---------------------------------------------------------------------------


def write_summary(paired: pd.DataFrame, a3_paired: pd.DataFrame | None,
                  a4_paired: pd.DataFrame | None,
                  g1: set[tuple[str, str]], out_md: Path, args,
                  a_path: dict, a2_path: dict) -> None:
    crit = paired[paired.status.isin(("OK", "ROUTE_FAILED", "DEFAULT_NO_OOF"))]

    def cells_for(split: str, restrict_g1: bool = False) -> pd.DataFrame:
        sub = crit[crit.split.eq(split)]
        if restrict_g1 and len(sub):
            mask = sub.apply(lambda r: (r.species, r.drug) in g1, axis=1)
            sub = sub[mask]
        return sub

    lines = [
        "# A4.1 zs 否决器主表：presence / embedding / embedding+zs + OOF zs-veto（四折 + era-matched）",
        "",
        f"- 切分：frozen audit_v3 四折 + `family_era_matched`（labels sha "
        f"`{args.label_sha[:16]}…`）；模型：logreg / rf / xgb；seeds {args.seeds}；"
        f"OOF = StratifiedGroupKFold（folds={OOF_N_SPLITS}，组 = 合同 group_key，"
        f"fold seed={OOF_FOLD_SEED}）；门控标量 = novel_family_frac；"
        f"**A4-1 zs 否决（本表新增，预注册 docstring 冻结）**：cell×model×seed 上 "
        f"若 AUROC(oof_ez) ≤ AUROC(oof_e)（或非有限）则整格否决 zs "
        f"（secondary_source=veto_oof_zs，n_zs_oof=0）；通过后仍走 D2 画像三条件 "
        f"canon_delta_oof ≤ thr_delta 且 n_mut ≤ thr_mut 且 presence_margin ≥ thr_pm"
        f"（indep_esmc-600m），阈值 OOF 网格学得，D2 默认 "
        f"({THR_MUT_DEFAULT}, {THR_PM_DEFAULT}, {THR_DELTA_DEFAULT})；"
        f"**A4-2 margin**：t=-1 需 OOF 领先 Δ_AUROC ≥ {MARGIN_OOF_LEAD}；"
        f"grouped paired bootstrap B={args.n_boot}（seed 42）。",
        "- zs 方案：indep_esmc-600m（D2 最优，4/14 补活）；分数表 sha 验签 fail-closed。",
        f"- 执行机：{platform.node()}（m4 本地）；"
        f"**rf 读数标 pending_canonical_win4070（非 canonical）**；logreg/xgb 为主读数。",
        f"- 质量闸：{'全部通过 (±%.0e)' % GATE_TOL if args.gate_all_pass else '存在不一致——见 provenance'}；"
        "五个切分 verified_split + 嵌入缓存 labels_sha 验签通过。",
        "",
        "## 四臂对比（AUROC 3-seed mean-of-scores；ΔCI 为 in-run paired bootstrap）",
        "",
        "| 评测组 | 格数 | presence 中位 | embedding 中位 | emb+zs 中位 | route 中位 | "
        "Δ(route−presence) 中位 | route 显著胜 | route 显著负 |",
        "|---|---|---|---|---|---|---|---|---|",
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
    for name, split, restrict in group_specs:
        sub = cells_for(split, restrict)
        n = len(sub)
        if n == 0:
            lines.append(f"| {name} | 0 | — | — | — | — | — | — | — |")
            continue
        dr = sub.delta_route_vs_presence_point
        lines.append(
            f"| {name} | {n} | {float(sub.auroc_presence.median()):.3f} "
            f"| {float(sub.auroc_embedding.median()):.3f} "
            f"| {float(sub.auroc_embedding_zs.median()):.3f} "
            f"| {float(sub.auroc_route.median()):.3f} "
            f"| {float(dr.median()):+.3f} | "
            f"{int((sub.delta_route_vs_presence_ci_lo > 0).sum())} | "
            f"{int((sub.delta_route_vs_presence_ci_hi < 0).sum())} |")

    # ---------------------------------------------------------- criterion 1
    fam = crit[crit.split.eq("family")]
    rescue = fam[fam.delta_embedding_vs_presence_ci_lo > 0]
    rescue_cells = set(zip(rescue.species, rescue.drug, rescue.model))
    held = {(r.species, r.drug, r.model)
            for _, r in rescue.iterrows()
            if r.status == "OK"
            and pd.notna(r.delta_route_vs_presence_ci_lo)
            and r.delta_route_vs_presence_ci_lo > 0}
    fam_losses = fam[fam.delta_route_vs_presence_ci_hi < 0]
    c1_total = len(rescue_cells)
    c1_pass = len(held) >= 3 and c1_total > 0
    c1_full = c1_total == 10 and len(held) == c1_total

    lines += [
        "",
        "## 判据 1：family 救援保持（24 格）",
        "",
        f"- 定义：R = embedding 对 presence 显著翻盘格（in-run ΔCI_lo>0，计数 "
        f"**{c1_total}/24**）。判据线：R 内路由保持 **≥3/10 及格（A3 hard 基线）、"
        f"10/10 满分**；ROUTE_FAILED / DEFAULT_NO_OOF 按丢失计（fail-closed）；"
        f"family 内路由对 presence 显著回退作为上下文。",
        f"- R 内保持：**{len(held)}/{c1_total}**；显著回退 {len(fam_losses)} 格；"
        f"family ROUTE_FAILED {int((fam.status == 'ROUTE_FAILED').sum())} / "
        f"DEFAULT_NO_OOF {int((fam.status == 'DEFAULT_NO_OOF').sum())}。",
        f"- **判据 1 结论：{'及格' if c1_pass else '不及格'}"
        f"{'（满分）' if c1_full else ''}**",
        "",
    ]
    if rescue_cells:
        lines.append("R 格明细（species / drug / model：presence / embedding / emb+zs / route，route ΔCI）：")
        for s, d_, m in sorted(rescue_cells):
            row = fam[(fam.species == s) & (fam.drug == d_) & (fam.model == m)].iloc[0]
            mark = "保持" if (s, d_, m) in held else "丢失"
            lines.append(
                f"- {s} / {d_} / {m}: {row.auroc_presence:.3f} / {row.auroc_embedding:.3f}"
                f" / {row.auroc_embedding_zs:.3f} / {row.auroc_route:.3f}；"
                f"route Δ={row.delta_route_vs_presence_point:+.3f} "
                f"[{row.delta_route_vs_presence_ci_lo:+.3f}, "
                f"{row.delta_route_vs_presence_ci_hi:+.3f}] — {mark}"
                + (f"；status={row.status}" if row.status != "OK" else ""))

    # ---------------------------------------------------------- criterion 2
    rand17 = cells_for("random", True)
    time_c = cells_for("time", False)
    rand_loss = rand17[rand17.delta_route_vs_presence_ci_hi < 0]
    time_loss = time_c[time_c.delta_route_vs_presence_ci_hi < 0]
    rand_fail = int(rand17.status.isin(("ROUTE_FAILED", "DEFAULT_NO_OOF")).sum())
    time_fail = int(time_c.status.isin(("ROUTE_FAILED", "DEFAULT_NO_OOF")).sum())
    c2_pass = (len(rand_loss) == 0 and len(time_loss) == 0
               and len(rand17) > 0 and len(time_c) > 0)
    c2_cover = rand_fail == 0 and time_fail == 0
    cover_txt = ("是" if c2_cover else
                 f"否（random {rand_fail} / time {time_fail} 格不可评，见遗留）")
    lines += [
        "",
        "## 判据 2：random / time 不掉于 presence（random 17 G1 PASS 格 + time 可评格）",
        "",
        "- 定义（任务口径）：不掉点 ⇔ 路由对 presence 显著回退格数（ΔCI_hi<0）= 0；"
        "ROUTE_FAILED / DEFAULT_NO_OOF 单独披露为覆盖缺口，fail-closed：既不计入回退，"
        "也不作为无回退的正面证据。",
        f"- random 17 格（{len(rand17)} 模型格）：route 显著回退 **{len(rand_loss)}**，"
        f"覆盖缺口 {rand_fail}，点估计负 "
        f"{int((rand17.delta_route_vs_presence_point < 0).sum())}/{len(rand17)}，"
        f"Δ 中位 {float(rand17.delta_route_vs_presence_point.median()):+.3f}。",
        f"- time 可评格（{len(time_c)} 格）：route 显著回退 **{len(time_loss)}**，"
        f"覆盖缺口 {time_fail}，点估计负 "
        f"{int((time_c.delta_route_vs_presence_point < 0).sum())}/{len(time_c)}，"
        f"Δ 中位 {float(time_c.delta_route_vs_presence_point.median()):+.3f}。",
        f"- **判据 2 结论：{'成立' if c2_pass else '不成立'}**；"
        f"覆盖完整性（缺口=0）：{cover_txt}",
    ]
    if len(rand_loss):
        lines.append("- random 显著回退明细：")
        for _, r in rand_loss.iterrows():
            lines.append(
                f"  - {r.species} / {r.drug} / {r.model}: route "
                f"{r.auroc_route:.3f} vs presence {r.auroc_presence:.3f}，"
                f"Δ={r.delta_route_vs_presence_point:+.3f} "
                f"[{r.delta_route_vs_presence_ci_lo:+.3f}, "
                f"{r.delta_route_vs_presence_ci_hi:+.3f}]")
    if len(time_loss):
        lines.append("- time 显著回退明细：")
        for _, r in time_loss.iterrows():
            lines.append(
                f"  - {r.species} / {r.drug} / {r.model}: route "
                f"{r.auroc_route:.3f} vs presence {r.auroc_presence:.3f}，"
                f"Δ={r.delta_route_vs_presence_point:+.3f} "
                f"[{r.delta_route_vs_presence_ci_lo:+.3f}, "
                f"{r.delta_route_vs_presence_ci_hi:+.3f}]")

    # ------------------------------------------------- A4.1 vs A4/A3/A2/A
    def _a3_crit(a3: pd.DataFrame) -> dict:
        a3c = a3[a3.status.isin(("OK", "ROUTE_FAILED"))]
        a3fam = a3c[a3c.split.eq("family")]
        a3rescue = a3fam[a3fam.delta_embedding_vs_presence_ci_lo > 0]
        a3held = int((a3rescue.delta_route_hard_vs_presence_ci_lo > 0).sum())
        a3rand17 = a3c[a3c.split.eq("random")]
        a3rand17 = a3rand17[a3rand17.apply(
            lambda r: (r.species, r.drug) in g1, axis=1)]
        a3time = a3c[a3c.split.eq("time")]
        return {
            "held": a3held, "total": len(a3rescue),
            "fam_loss": int((a3fam.delta_route_hard_vs_presence_ci_hi < 0).sum()),
            "rand_loss": int((a3rand17.delta_route_hard_vs_presence_ci_hi < 0).sum()),
            "time_loss": int((a3time.delta_route_hard_vs_presence_ci_hi < 0).sum()),
        }

    def _route_crit(rp: pd.DataFrame) -> dict:
        """Criteria from a paired table with delta_route_vs_presence_* (A4/A4.1)."""
        rc = rp[rp.status.isin(("OK", "ROUTE_FAILED", "DEFAULT_NO_OOF"))]
        rfam = rc[rc.split.eq("family")]
        rrescue = rfam[rfam.delta_embedding_vs_presence_ci_lo > 0]
        rheld = int(((rrescue.status == "OK")
                     & (rrescue.delta_route_vs_presence_ci_lo > 0)).sum())
        rrand = rc[rc.split.eq("random")]
        rrand = rrand[rrand.apply(lambda r: (r.species, r.drug) in g1, axis=1)]
        rtime = rc[rc.split.eq("time")]
        return {
            "held": rheld, "total": len(rrescue),
            "fam_loss": int((rfam.delta_route_vs_presence_ci_hi < 0).sum()),
            "rand_loss": int((rrand.delta_route_vs_presence_ci_hi < 0).sum()),
            "time_loss": int((rtime.delta_route_vs_presence_ci_hi < 0).sum()),
        }

    a4c = _route_crit(a4_paired) if a4_paired is not None else None
    a3c = _a3_crit(a3_paired) if a3_paired is not None else None

    def _cell(v, key, fmt="{}"):
        if v is None:
            return "—"
        if key == "held":
            return f"{v['held']}/{v['total']}"
        return str(v[key])

    lines += [
        "",
        "## 五列对照：A / A2 / A3 / A4 / **A4.1**（两判据同表）",
        "",
        "| 判据指标 | A 路 concat | A2 路 stacking_lr | A3 hard | A4 route | **A4.1 zs-veto（本表）** |",
        "|---|---|---|---|---|---|",
        f"| family 救援保持（判据1） | {a_path['family_rescue_held_concat']}"
        f"/{a_path['family_rescue_total']} | {a2_path['family_rescue_held_stack_lr']}"
        f"/{a2_path['family_rescue_total']} | "
        + _cell(a3c, "held")
        + " | " + _cell(a4c, "held")
        + f" | **{len(held)}/{c1_total}** |",
        f"| family 显著回退格 | {a_path['family_regression_concat']} | "
        f"{a2_path['family_regression_stack_lr']} | "
        + _cell(a3c, "fam_loss")
        + " | " + _cell(a4c, "fam_loss")
        + f" | **{len(fam_losses)}** |",
        f"| random（17 G1 格）显著回退格（判据2） | {a_path['random_regression_concat_g1']} | "
        f"{a2_path['random_regression_stack_lr_g1']} | "
        + _cell(a3c, "rand_loss")
        + " | " + _cell(a4c, "rand_loss")
        + f" | **{len(rand_loss)}** |",
        f"| time 显著回退格（判据2） | {a_path['time_regression_concat']} | "
        f"{a2_path['time_regression_stack_lr']} | "
        + _cell(a3c, "time_loss")
        + " | " + _cell(a4c, "time_loss")
        + f" | **{len(time_loss)}** |",
        "",
        f"- A 路来源：{a_path['source']}；A2 路来源：{a2_path['source']}；"
        "A3 来源：results/gated_routing/paired_delta.csv；"
        "A4 来源：results/gated_routing_v2/paired_delta.csv"
        "（均 in-run 引用重算，不改既有数字）。",
    ]

    # ------------------------------------------------- focus cells (task)
    focus = [
        ("Escherichia coli", "piperacillin/tazobactam", "logreg"),
        ("Escherichia coli", "ampicillin", "xgb"),
        ("Escherichia coli", "piperacillin/tazobactam", "rf"),
    ]
    lines += [
        "",
        "## 任务焦点格（family；A4 → A4.1）",
        "",
        "| species / drug / model | A4 presence / emb / emb+zs / route | A4 route ΔCI | "
        "A4.1 presence / emb / emb+zs / route | A4.1 route ΔCI | 判据1 |",
        "|---|---|---|---|---|---|",
    ]
    for sp_, dr_, mo_ in focus:
        def _pick(df):
            if df is None:
                return None
            m = df[(df.split == "family") & (df.species == sp_)
                   & (df.drug == dr_) & (df.model == mo_)]
            m = m[m.status.isin(("OK", "ROUTE_FAILED", "DEFAULT_NO_OOF"))]
            return m.iloc[0] if len(m) else None
        r4, r41 = _pick(a4_paired), _pick(paired)
        if r4 is None or r41 is None:
            lines.append(f"| {sp_} / {dr_} / {mo_} | — | — | — | — | — |")
            continue
        hold41 = (r41.status == "OK" and pd.notna(r41.delta_route_vs_presence_ci_lo)
                  and r41.delta_route_vs_presence_ci_lo > 0)
        hold4 = (r4.status == "OK" and pd.notna(r4.delta_route_vs_presence_ci_lo)
                 and r4.delta_route_vs_presence_ci_lo > 0)
        mark = (f"{'保持' if hold4 else '丢失'}→"
                f"{'保持' if hold41 else '丢失'}")
        lines.append(
            f"| {sp_} / {dr_} / {mo_} | "
            f"{r4.auroc_presence:.3f} / {r4.auroc_embedding:.3f} / "
            f"{r4.auroc_embedding_zs:.3f} / {r4.auroc_route:.3f} | "
            f"{r4.delta_route_vs_presence_point:+.3f} "
            f"[{r4.delta_route_vs_presence_ci_lo:+.3f}, {r4.delta_route_vs_presence_ci_hi:+.3f}] | "
            f"{r41.auroc_presence:.3f} / {r41.auroc_embedding:.3f} / "
            f"{r41.auroc_embedding_zs:.3f} / {r41.auroc_route:.3f} | "
            f"{r41.delta_route_vs_presence_point:+.3f} "
            f"[{r41.delta_route_vs_presence_ci_lo:+.3f}, {r41.delta_route_vs_presence_ci_hi:+.3f}] | "
            f"{mark} |")
    lines.append(
        "- 判据1 对焦点格 = route_vs_presence CI_lo>0（救援保持）；"
        "rf 行标 pending_canonical_win4070。")

    # ---------------------------------------------------------- era-matched
    era = crit[crit.split.eq("family_era_matched")]
    era_rescue = era[era.delta_embedding_vs_presence_ci_lo > 0]
    era_held = int(((era_rescue.status == "OK")
                    & (era_rescue.delta_route_vs_presence_ci_lo > 0)).sum())
    lines += [
        "",
        "## era-matched 读数（family_era_matched，受控家族新颖性）",
        "",
        f"- 可评格：{len(era)}；embedding 显著翻盘格：{len(era_rescue)}；"
        f"route 保住 **{era_held}/{len(era_rescue)}**；route 对 presence 显著回退 "
        f"{int((era.delta_route_vs_presence_ci_hi < 0).sum())} 格。",
    ]

    # ------------------------------------------------------ diagnostics
    n_fail = int(paired.status.eq("ROUTE_FAILED").sum())
    n_def = int(paired.status.eq("DEFAULT_NO_OOF").sum())
    n_blocked = 0
    n_veto = 0
    n_oof_grid = 0
    if (out_md.parent / "routing_thresholds.csv").is_file():
        try:
            th = pd.read_csv(out_md.parent / "routing_thresholds.csv")
            n_blocked = int((th.get("margin_action") == "blocked_minus1").sum())
            if "sec_secondary_source" in th.columns:
                n_veto = int((th.sec_secondary_source == "veto_oof_zs").sum())
                n_oof_grid = int((th.sec_secondary_source == "oof_grid").sum())
        except Exception:
            pass
    lines += [
        "",
        "## 异常与口径备注",
        "",
        f"- ROUTE_FAILED：{n_fail}；DEFAULT_NO_OOF（A4-3 结构性单类 train 回退）：{n_def}；"
        f"margin 拦截 t=-1 次数（seed 级）：{n_blocked}；"
        f"**A4.1 zs 否决（veto_oof_zs）seed 级次数：{n_veto}**"
        f"（oof_grid 放行 {n_oof_grid}）。明细见 paired_delta.csv / "
        "routing_thresholds.csv。",
        "- 二级条件与 margin 全部只看 OOF/训练侧；zs 否决只看 OOF zs-arm vs "
        "纯嵌入 AUROC（无测试标签）；测试侧 presence_margin 用 in-run presence 分数。"
        "emb_cos_dist_* 仅诊断（承 A3）。",
        "- genome_clonal bootstrap 单位为 cluster_id，其余为 genome_id（承 A3）。",
        f"- 评测机：{platform.node()}；**rf 标 pending_canonical_win4070**；"
        "A/A2/A3/A4 为引用数字，不改。未做 git commit；experiments/LOG.md 未写。",
        "",
    ]
    out_md.write_text("\n".join(lines) + "\n")


def routing_definition_json(args) -> dict:
    return {
        "schema_version": 3,
        "task": "A4.1 three-way routing + zs veto on secondary gate",
        "gate_scalar": GATE_SCALAR,
        "primary_router": {
            "rule": "presence iff novelty <= t else embedding-branch",
            "t_learning": "A3 fusion_06 contract + A4-2 margin on t=-1",
        },
        "margin_gate": {
            "MARGIN_OOF_LEAD": MARGIN_OOF_LEAD,
            "applies_to": "t=-1 all-embedding sentinel only",
            "blocked_action": ("exclude -1 from argmax; smallest remaining "
                               "active argmax else default t=0"),
            "frozen_before_run": True,
            "justification": ("A3 random regression OOF leads 0.018798 / "
                              "0.008749; 0.005 would not block; 0.02 blocks both"),
        },
        "zs_veto": {
            "rule": ("zs_ok = AUROC(oof_ez) > AUROC(oof_e); if not zs_ok "
                     "(incl. ties / non-finite) veto zs for the whole cell"),
            "ZS_VETO_EPS": ZS_VETO_EPS,
            "when_vetoed": ("secondary_source='veto_oof_zs'; use_zs all False; "
                            "thresholds not learned (D2 defaults recorded)"),
            "fail_closed": "non-finite OOF AUROC -> veto",
            "frozen_before_run": True,
            "justification": ("A4 pip-tazo/logreg opened thr_delta on negative "
                              "canon Δ and routed zs while OOF embedding was "
                              "weak; D2 shows zs hurts cefotaxime/ceftriaxone "
                              "logreg; require zs arm to beat pure embedding "
                              "on OOF before any zs routing"),
        },
        "secondary_router": {
            "zs_scheme": "indep_esmc-600m",
            "zs_stats": list(ZS_STATS),
            "rule": ("use_zs(g) = zs_ok AND canon_delta_oof <= thr_delta AND "
                     "n_mut_g <= thr_mut AND presence_margin_g >= thr_pm"),
            "n_mut_g": "mean n_mut of scored carried alleles; NaN never zs",
            "presence_margin_g": ("|p-0.5|; OOF presence scores on train side, "
                                  "in-run presence scores on test side"),
            "canon_delta_oof": "AUROC(oof_e)-AUROC(oof_p); cell-level train-side",
            "thresholds_learned": "per cell x model x seed on OOF grid (if zs_ok)",
            "thr_mut_grid": list(THR_MUT_GRID),
            "thr_pm_grid": list(THR_PM_GRID),
            "thr_delta_grid": list(THR_DELTA_GRID),
            "d2_preregistered_defaults": {
                "thr_mut": THR_MUT_DEFAULT, "thr_pm": THR_PM_DEFAULT,
                "thr_delta": THR_DELTA_DEFAULT,
            },
            "tie_break": ("fewest zs-routed OOF genomes, then distance to D2 "
                          "default, then largest thr_mut"),
        },
        "a4_3_default_no_oof": {
            "when": "full train single-class (no OOF possible)",
            "action": "t=0 + no-zs secondary; status DEFAULT_NO_OOF",
            "criteria": ("fail-closed: lost for rescue-hold; never counted as "
                         "OOF-verified; included in regression counting"),
        },
        "oof": {
            "cv": "StratifiedGroupKFold",
            "n_splits_max": OOF_N_SPLITS,
            "fold_seed": OOF_FOLD_SEED,
            "retry": "n_splits=2 on single-class fold train when full y_tr has both classes",
        },
        "models": list(MODEL_CHOICES),
        "seeds": list(args.seeds) if hasattr(args, "seeds") else list(DEFAULT_SEEDS),
        "n_boot": N_BOOT,
        "canonical_machine": "win4070 (rf); this run primary=logreg/xgb",
        "criteria": {
            "criterion_1": "family rescue keep >=3/10 pass, 10/10 full (A3 baseline)",
            "criterion_2": "zero significant route-vs-presence regressions on random 17 G1 + time",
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
    ap.add_argument("--a3-paired", type=Path, default=DEFAULT_A3_PAIRED)
    ap.add_argument("--a4-paired", type=Path, default=DEFAULT_A4_PAIRED)
    ap.add_argument("--zs-scores", type=Path, default=DEFAULT_ZS_SCORES)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--splits", default=",".join(SPLIT_ORDER))
    ap.add_argument("--drugs")
    ap.add_argument("--models", default=",".join(MODEL_CHOICES))
    ap.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--gate-tol", type=float, default=GATE_TOL)
    ap.add_argument("--no-resume", action="store_true")
    ap.add_argument("--self-check", action="store_true")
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
    m16 = load_script("amr_16_kmer", REPO / "scripts" / "16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
    mrd = load_script("amr_rescue_decomp", REPO / "experiments/rescue_decomposition.py")
    _fusion06().bind_key_to_family(mrd.key_to_family)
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
    if not args.zs_scores.is_file():
        raise SystemExit(f"zs scores not found: {args.zs_scores}")

    def split_path(name: str) -> Path:
        if name in ERA_SPLITS:
            return args.era_splits_dir / (name + ".npz")
        return args.splits_dir / (name + ".npz")

    for name in splits:
        m16.verified_split(split_path(name), labels, label_sha)

    lookup, feat_prov = m20.load_feature_lookup(args.features)
    if feat_prov.get("labels_sha256") != label_sha:
        raise SystemExit("stale feature cache labels_sha256")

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
                feat_all.append(pd.read_csv(ck_ft, dtype={"genome_id": str}))
            print(f"[a4] split={split} resumed ({len(part)} rows)", flush=True)
            continue
        sp, contract = m16.verified_split(split_path(split), labels, label_sha)
        sp = dict(sp)
        sp["split_name"] = split
        zs_lookup = build_zs_lookup(args.zs_scores, labels, sp, inventory, records)
        n_mut_lookup = build_n_mut_lookup(args.zs_scores, labels, sp, inventory)
        split_rows: list[dict] = []
        split_th: list[dict] = []
        split_feats: list[pd.DataFrame] = []
        for species in sorted(labels.species.unique()):
            for drug in drugs:
                r, th, ft = cell_rows(
                    m16, m20, labels, sp, contract, species, drug, records,
                    lookup, family_columns, mrd, models, seeds, label_sha,
                    zs_lookup, n_mut_lookup)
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
        print(f"[a4] split={split} done at {time.time() - t0:.0f}s "
              f"({len(split_rows)} rows, {len(split_th)} thresholds)", flush=True)

    frame = pd.DataFrame(rows)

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
        "auroc_presence", "auroc_embedding", "auroc_embedding_zs", "auroc_route",
        "n_missing_embedding", "n_oof_splits", "route_error", "status",
    ]
    frame.reindex(columns=metrics_cols).to_csv(out_dir / "routing_metrics.csv", index=False)

    paired_cols = [
        "split", "species", "drug", "n_train", "n_test", "n_train_R", "n_test_R",
        "n_test_S", "bootstrap_unit", "n_test_groups", "labels_sha256",
        "test_frac_novel_family_any", "test_novel_family_frac_median",
        "test_frac_oov_any",
        "model", "status", "route_error",
        "auroc_presence", "auroc_embedding", "auroc_embedding_zs", "auroc_route",
        *[f"delta_{tag}_{suffix}"
          for _a, _b, tag in DELTA_COMPARISONS
          for suffix in ("point", "ci_lo", "ci_hi")],
    ]
    paired = frame[frame.feature_set.eq("route")][paired_cols].copy()
    paired.to_csv(out_dir / "paired_delta.csv", index=False)

    if th_all:
        th_frame = pd.DataFrame(th_all)
        th_frame.to_csv(out_dir / "routing_thresholds.csv", index=False,
                        float_format="%.6f")

    if feat_all:
        feat_frame = pd.concat(feat_all, ignore_index=True)
        feat_frame.to_csv(out_dir / "novelty_test_features.csv.gz", index=False,
                          compression="gzip", float_format="%.6f")

    a_paired = pd.read_csv(args.fusion_v2) if args.fusion_v2.is_file() else None
    a2_paired = pd.read_csv(args.stacking_v2) if args.stacking_v2.is_file() else None
    a3_paired = pd.read_csv(args.a3_paired) if args.a3_paired.is_file() else None
    a4_paired = pd.read_csv(args.a4_paired) if args.a4_paired.is_file() else None
    g1_set = g1_pass_set(args.g1)
    a_path = a_path_criteria(a_paired, g1_set)
    a2_path = a2_path_criteria(a2_paired, g1_set)

    (out_dir / "routing_definition.json").write_text(
        json.dumps(routing_definition_json(args), indent=2, default=str) + "\n")

    write_summary(paired, a3_paired, a4_paired, g1_set,
                  out_dir / "gated_routing_v3_summary.md",
                  args, a_path, a2_path)

    provenance = {
        "exact_sequence_audit": dict(m16.EXACT_SEQUENCE_RUNTIME_AUDIT),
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
        "zs_scores": str(args.zs_scores),
        "zs_scores_sha256": sha256_file(args.zs_scores),
        "zs_scheme": "indep_esmc-600m",
        "arms": list(ARMS),
        "models": args.models,
        "seeds": ",".join(str(s) for s in seeds),
        "n_boot": N_BOOT,
        "margin_oof_lead": MARGIN_OOF_LEAD,
        "zs_veto_eps": ZS_VETO_EPS,
        "zs_veto_rule": "AUROC(oof_ez) > AUROC(oof_e) or veto zs cell-wide",
        "d2_defaults": {"thr_mut": THR_MUT_DEFAULT, "thr_pm": THR_PM_DEFAULT,
                        "thr_delta": THR_DELTA_DEFAULT},
        "canonical_machine": "win4070 pending for rf (pending_canonical_win4070)",
        "host": platform.node(),
        "python": platform.python_version(),
        "elapsed_s": round(time.time() - t0, 1),
        "script": str(Path(__file__).resolve()),
        "script_sha256": sha256_file(Path(__file__).resolve()),
        "fusion06_sha256": sha256_file(REPO / "scripts" / "fusion_06_gated_routing.py"),
        "fusion07_sha256": sha256_file(REPO / "scripts" / "fusion_07_three_way_routing.py"),
        "a4_paired": str(args.a4_paired),
        "a4_paired_sha256": sha256_file(args.a4_paired) if args.a4_paired.is_file() else "",
        "gates": gate,
        "gate_tol": args.gate_tol,
        "a_path_citation": a_path,
        "a2_path_citation": a2_path,
    }
    (out_dir / "gated_routing_v3_provenance.json").write_text(
        json.dumps(provenance, indent=2, default=str) + "\n")

    products = ["routing_metrics.csv", "paired_delta.csv", "routing_thresholds.csv",
                "novelty_test_features.csv.gz", "gated_routing_v3_summary.md",
                "routing_definition.json", "gated_routing_v3_provenance.json"]
    for name in products:
        p = out_dir / name
        if p.is_file():
            (out_dir / (name + ".sha256")).write_text(f"{sha256_file(p)}  {name}\n")

    for split in splits:
        for tpl in (CHECKPOINT_NAME, TH_CHECKPOINT_NAME, FEAT_CHECKPOINT_NAME):
            ck = out_dir / tpl.format(split=split)
            if ck.is_file():
                ck.unlink()

    n_ok = int((frame.status == "OK").sum())
    n_fail_route = int((frame.status == "ROUTE_FAILED").sum())
    n_def = int((frame.status == "DEFAULT_NO_OOF").sum())
    print(f"[a4] {len(frame)} rows ({n_ok} OK, {n_fail_route} ROUTE_FAILED, "
          f"{n_def} DEFAULT_NO_OOF) -> {out_dir}; elapsed {time.time() - t0:.0f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
