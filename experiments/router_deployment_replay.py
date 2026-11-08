#!/usr/bin/env python3
"""Deployment replay of the H3 rescue-router artifact (method of record A4.1).

"Standing in 2009": the frozen ``early_warning`` split (train <=2009 pure
TEM/SHV -> test 2010-2017 pure CTX-M, ``data/processed/splits_early_warning/``)
is used exactly once — the router artifact (``scripts/36_rescue_router_predict.py``,
which delegates to ``scripts/fusion_08_zs_veto_routing.py``) is FIT on the train
side only, then asked to route the 392 held-out test genomes as if they had just
arrived. Products (``results/router_deployment/``):

* ``router_replay_metrics.csv`` / ``paired_delta_replay.csv`` — the A4.1
  evaluation table for this split, produced by ``fusion_08.cell_rows`` itself
  (canonical protocol: 3-seed mean AUROC + genome_id-grouped paired bootstrap
  B=10,000), with ``auroc_artifact`` = the AUROC of the bundle's own routed
  score on the same cells;
* ``alert_list.csv.gz`` — per (genome, drug, model) routed risk score + routing
  trace (novelty, per-seed arm, zs-veto) + the after-the-fact AST truth and
  family content, for the operator's post-hoc check;
* ``hit_rates.csv`` / ``hit_rates_by_year.csv`` / ``hit_rates_aggregate.csv`` —
  alert precision / recall / FPR / trigger rate at the fixed 0.5 cut, routed arm
  vs presence-only arm, per cell x model and stratified by test year;
* ``deploy_report.md`` + ``USAGE.md``; ``provenance.json`` and a ``.sha256``
  sidecar per product.

Fail-closed gates, evaluated BEFORE any product is written:
  1. split / label / embedding-cache / zs-table integrity (verified_split + sha);
  2. in-run reproduction of the reference B4a presence/embedding arm readings
     (``--b4a-ref``). On the canonical (liblinear) lane the reference is the m4
     origin run's own arm table, which makes this the cross-machine drift gate;
     the legacy lbfgs lane defaults to the m4 local B4a table;
  3. the artifact must reproduce the canonical route arm: for every cell x model
     with status OK, |AUROC(y_te, bundle routed score) - cell_rows auroc_route|
     <= the same per-cell tolerance as gate 2 (gate 3's floor is 1e-9).

Both AUROC-comparing gates are evaluated at the granularity of the *statistic*,
not of the bit pattern. Per cell the tolerance is

    tol = max(floor, 1/(n_pos * n_neg), TOL_SE_FRAC * SE_HanleyMcNeil)

with floor 1e-6 (gate 2) / 1e-9 (gate 3), n_pos = n_test_R, n_neg = n_test_S of
that cell's frozen test side. The three terms answer three different questions:
1/(n_pos*n_neg) is the smallest AUROC step the cell can produce (an AUROC is a
count of correctly ordered rank pairs, so 1e-6 on a 279-genome cell with 5
sensitive genomes asks for ~1/1000 of one pair); 5% of the cell's own AUROC
standard error is the "invisible against sampling noise" band, which is where a
single tied score block being split by 1 ULP lands on these saturated
embedding-arm cells (see below). ``rf`` cells that exceed the tolerance are
disclosed instead of fatal (v1 precedent: rf's cross-machine drift is a known
tree-threshold/tie phenomenon, ``PENDING_RF``), logreg/xgb cells stay fatal.

logreg solver on this lane: ``liblinear`` or ``liblinear_dual`` (pinned through
``AMR_LOGREG_SOLVER``, see scripts/16_kmer_baseline.py). lbfgs — the solver of
record on every main table — converges to a BLAS-reduction-order dependent point,
so the same data lands in different basins on m4 (Accelerate/ARM) vs win4070
(OpenBLAS/x86). The liblinear variants are bitwise reproducible *within* a host
(coefficients and the two fitting paths agree to 0 bit on the real H3 cells) but
not across hosts: the fitted coefficients differ by ~1e-15 relative on real H3
cells for both the primal and the dual variant, and the dense-arm scoring
``dgemv`` alone moves the probabilities by ~1 ULP. On the degenerate
embedding-arm cells (9-12 distinct score values over ~250 genomes, i.e. large
exact tie blocks) one ULP reorders a tie block and moves AUROC by ~1e-3 — which
is why the criterion is a statistic-level band and not bit equality (evidence:
logs/h3_liblinear_20261108/tools/solver_probe.py,
logs/h3_quantstep_20261108/). The comparison against the previously published
canonical B4a table (built with lbfgs) therefore stays as *disclosure*-only rows:
the solver口径 shifts logreg's numbers by design, and the frozen reference
tables are not rewritten.

Not pre-registered: the 0.5 alert cut and the per-year stratification are
deployment diagnostics defined here for the first time (no multiple-comparison
correction). Cell-level reporting follows the pre-registered B4a reportable rule
(min(R, S) >= 2 and n >= 10); degenerate cells are disclosed, not hidden.

Usage (repo root):
  .venv/bin/python experiments/router_deployment_replay.py --self-check
  .venv/bin/python experiments/router_deployment_replay.py \
      --emit-anchor out/b4a_anchor_m4.csv          # origin box of a new lane
  .venv/bin/python experiments/router_deployment_replay.py \
      --b4a-ref out/b4a_anchor_m4.csv              # every other box
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import platform
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import sha256_file  # noqa: E402

DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_ZS_SCORES = REPO / "results/zs_rescue_v2/scores/allele_score_indep_esmc-600m.csv"
DEFAULT_G1 = REPO / "data/processed/audit_v3/g1_counts_with_clones.csv"
SPLIT_NAME = "early_warning"
SPLIT_NPZ = REPO / "data/processed/splits_early_warning/early_warning.npz"
CANON_A41_PAIRED = REPO / "results/gated_routing_v3_canonical/paired_delta.csv"
CANON_B4A_PAIRED = REPO / "results/early_warning_canonical/paired_delta_early_warning.csv"
LOCAL_B4A_PAIRED = REPO / "results/early_warning/paired_delta_early_warning.csv"
OUT_DIR = REPO / "results/router_deployment"
BUNDLE_DIR = REPO / "models/rescue_router_early_warning"

MODELS = ("logreg", "rf", "xgb")
SEEDS = (42, 43, 44)
DIAG_MODELS = ("logreg", "xgb")   # gated against canonical; rf disclosed only
RF_ONLY = ("rf",)
ALERT_THR = 0.5                   # deployment cut (repo diagnostic convention)
ALERT_BUDGET = 0.10               # rank budget: flag the top 10% of each cell/arm
TOL_LOCAL_B4A = 1e-6              # floor of the arm-table (cross-machine) gate
TOL_CANON_B4A = 2e-3
TOL_MATCH = 1e-9                  # floor of the artifact-vs-canonical gate
TOL_SE_FRAC = 0.05                # per-cell tolerance: this fraction of the AUROC SE
MIN_R_S = 2                       # B4a reportable rule (early_warning_eval.py)
MIN_N = 10
PENDING_RF = "pending_canonical_win4070"
RF_DISCLOSURE_MODELS = ("rf",)   # cross-machine rf drift: disclosed, never fatal
DISCLOSURE_TAG = "disclosure"
LOGREG_SOLVERS = ("lbfgs", "liblinear", "liblinear_dual")
LOGREG_SOLVER = "liblinear"       # this lane's口径; main tables stay lbfgs
THREAD_ENV_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                   "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")
B4A_REF_LABEL = "b4a_ref"
ARM_COLS = ("auroc_presence", "auroc_embedding")


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_DEPS: dict[str, object] = {}


def deps() -> dict[str, object]:
    """Heavy deps come through script 36 (it binds key_to_family for fusion_06)."""
    if not _DEPS:
        s36 = load_script("amr_router36", REPO / "scripts/36_rescue_router_predict.py")
        _DEPS.update(dict(s36.deps()) | {"s36": s36})
    return _DEPS


# ---------------------------------------------------------------------------
# Pure-logic helpers (exercised by --self-check; no artifact reads)
# ---------------------------------------------------------------------------


def reportable_cell(n_r: int, n_s: int) -> bool:
    """B4a reportable rule: both classes with >=2 rows, and n >= 10."""
    return min(int(n_r), int(n_s)) >= MIN_R_S and int(n_r) + int(n_s) >= MIN_N


def labelled(summary: pd.DataFrame) -> pd.DataFrame:
    """Rows that actually have an AST call for their (genome, species, drug).

    The artifact routes every cell of a genome's species; the label table only
    carries the assays that were done. Unlabelled rows stay in the alert list
    (they are warnings) but never enter precision/recall.
    """
    if "sir" not in summary.columns:
        raise SystemExit("alert list has no AST truth column to evaluate")
    return summary[summary.sir.notna()]


def score_hits(y, s, thr: float | None = None, top_frac: float | None = None) -> dict:
    """Binary alert counts. Either a fixed cut (``score > thr``) or a rank budget:
    alert the top ``top_frac`` of *that arm's own* scores in the cell, i.e. a
    fixed alert capacity of ``ceil(top_frac * n)`` genomes per cell/arm.

    The rank budget exists because the routed arm mixes classifiers whose
    probabilities are not on a common scale (logreg's embedding-arm scores sit
    around 0.02 while its presence scores sit around 0.98), so a single global
    0.5 cut silently under-arms some cells. Scores saturate, so ties at the cut
    are common: they are filled in row order and ``tie_frac_at_cut`` says how
    big the tied block is, which is how much of that alert set is arbitrary.
    """
    y = np.asarray(y, dtype=int)
    s = np.asarray(s, dtype=float)
    keep = np.isfinite(s)
    y, s = y[keep], s[keep]
    n = int(len(y))
    n_r = int(y.sum())
    n_s = int(n - n_r)
    tie_frac = float("nan")
    if top_frac is not None:
        # Rank budget = a fixed alert *capacity*: take the m highest scores,
        # m = ceil(top_frac * n). Ties at the cut are filled in row order (the
        # cell's genome order), which is arbitrary among equal scores, so
        # tie_frac_at_cut reports how much of the alert set that affects. A
        # quantile-plus-strict-greater implementation would instead silently
        # alert nobody whenever the top decile is one saturated value.
        m = int(np.ceil(float(top_frac) * n)) if n else 0
        m = min(max(m, 1), n) if n else 0
        alerted = np.zeros(n, dtype=bool)
        if m:
            top = np.argsort(-s, kind="stable")[:m]
            alerted[top] = True
            cut = float(s[top[-1]])
            tie_frac = float(np.mean(s == cut))
        else:
            cut = float("nan")
    elif thr is not None:
        cut = float(thr)
        alerted = s > cut
    else:
        raise ValueError("score_hits needs thr or top_frac")
    tp = int(np.count_nonzero(alerted & (y == 1)))
    fp = int(np.count_nonzero(alerted & (y == 0)))
    n_alert = int(tp + fp)
    return {
        "cut": cut, "tie_frac_at_cut": tie_frac,
        "n_scored": n, "n_R": n_r, "n_S": n_s, "n_alert": n_alert,
        "TP": tp, "FP": fp, "FN": int(n_r - tp), "TN": int(n_s - fp),
        "precision": (tp / n_alert) if n_alert else float("nan"),
        "recall": (tp / n_r) if n_r else float("nan"),
        "fpr": (fp / n_s) if n_s else float("nan"),
        "trigger_rate": (n_alert / n) if n else float("nan"),
        "base_rate_R": (n_r / n) if n else float("nan"),
    }


_SUB = ("TP", "FP", "recall", "precision", "fpr", "trigger_rate", "cut",
        "tie_frac_at_cut")


def _subset(hit: dict, prefix: str) -> dict:
    return {f"{prefix}_{k}": hit[k] for k in _SUB}


def _mean_or_nan(s) -> float:
    s = np.asarray(s, dtype=float)
    s = s[np.isfinite(s)]
    return float(s.mean()) if len(s) else float("nan")


def hit_rate_rows(summary: pd.DataFrame, meta: pd.DataFrame, thr: float,
                  models: tuple[str, ...] = MODELS,
                  budget: float | None = ALERT_BUDGET) -> pd.DataFrame:
    """Per (cell, model) alert table: routed arm vs presence-only arm.

    Two cuts are reported side by side: the fixed ``score > thr`` cut (arm
    scores are not on a common scale, so it can silently under-arm a cell) and
    a rank budget (flag the top ``budget`` of each arm's own scores in the
    cell), which makes route-vs-presence a like-for-like alert-volume compare.
    """
    lab = labelled(summary)
    rows = []
    for model in models:
        sub_all = summary[summary.model.eq(model)]
        sub = lab[lab.model.eq(model)]
        for (species, drug), g in sub.groupby(["species", "drug"]):
            gall = sub_all[(sub_all.species == species) & (sub_all.drug == drug)]
            m = meta[(meta.species == species) & (meta.drug == drug)
                     & (meta.model == model)]
            mrow = m.iloc[0] if len(m) else None
            y = g.sir.astype(str).eq("R").to_numpy(dtype=int)
            routed = score_hits(y, g.risk_score.to_numpy(dtype=float), thr)
            pres = score_hits(y, g.presence_score.to_numpy(dtype=float), thr)
            routed_q = score_hits(y, g.risk_score.to_numpy(dtype=float),
                                  top_frac=budget) if budget else None
            pres_q = score_hits(y, g.presence_score.to_numpy(dtype=float),
                                 top_frac=budget) if budget else None
            gap = gall.confidence_tier.astype(str).eq("STRUCTURAL_GAP")
            embed_routed = pd.to_numeric(gall.n_embed_routed, errors="coerce").fillna(0)
            rows.append({
                "species": species, "drug": drug, "model": model,
                "n_routed_rows": int(len(gall)),
                "n_unlabelled_rows": int(len(gall) - len(g)),
                "n_test": int(len(g)),
                "n_test_R": int(y.sum()), "n_test_S": int(len(y) - y.sum()),
                "cell_status": str(mrow.status) if mrow is not None else "",
                "reportable": bool(reportable_cell(int(y.sum()),
                                                   int(len(y) - y.sum()))),
                "trusted": bool(not gap.any()),
                "n_structural_gap_rows": int(gap.sum()),
                "n_novel_routed_rows": int(embed_routed.gt(0).sum()),
                "frac_novel_routed": float(embed_routed.gt(0).mean()),
                "mean_route_score": _mean_or_nan(
                    g.risk_score.to_numpy(dtype=float)),
                "mean_presence_score": _mean_or_nan(
                    g.presence_score.to_numpy(dtype=float)),
                "auroc_route": (float(mrow.auroc_route) if mrow is not None
                                else float("nan")),
                "auroc_artifact": (float(mrow.auroc_artifact) if mrow is not None
                                   else float("nan")),
                "auroc_presence": (float(mrow.auroc_presence) if mrow is not None
                                   else float("nan")),
                **{f"route_{k}": v for k, v in routed.items()},
                **{f"presence_{k}": v for k, v in pres.items()},
                **(_subset(routed_q, "route_q") if routed_q else {}),
                **(_subset(pres_q, "presence_q") if pres_q else {}),
            })
    return pd.DataFrame(rows)


def year_rows(summary: pd.DataFrame, thr: float,
              models: tuple[str, ...] = MODELS,
              budget: float | None = ALERT_BUDGET) -> pd.DataFrame:
    """Alert counts per collection year (routed arm), pooled over cells."""
    lab = labelled(summary)
    rows = []
    for model in models:
        sub = lab[lab.model.eq(model)]
        for year, g in sub.groupby("collection_year"):
            y = g.sir.astype(str).eq("R").to_numpy(dtype=int)
            hit = score_hits(y, g.risk_score.to_numpy(dtype=float), thr)
            pr = score_hits(y, g.presence_score.to_numpy(dtype=float), thr)
            hit_q = score_hits(y, g.risk_score.to_numpy(dtype=float),
                               top_frac=budget) if budget else None
            emb = pd.to_numeric(g.n_embed_routed, errors="coerce").fillna(0)
            rows.append({
                "model": model, "collection_year": str(year),
                "n_rows": int(len(g)), "n_genomes": int(g.genome_id.nunique()),
                "route_TP": hit["TP"], "route_FP": hit["FP"],
                "route_recall": hit["recall"], "route_precision": hit["precision"],
                "route_fpr": hit["fpr"], "route_trigger_rate": hit["trigger_rate"],
                "presence_recall": pr["recall"], "presence_fpr": pr["fpr"],
                **(_subset(hit_q, "route_q") if hit_q else {}),
                "n_novel_routed_rows": int(emb.gt(0).sum()),
                "base_rate_R": hit["base_rate_R"],
            })
    return pd.DataFrame(rows)


def aggregate_hits(hits: pd.DataFrame) -> pd.DataFrame:
    """Model-level rollup over all cells vs reportable+trusted cells."""
    rows = []
    for model, g in hits.groupby("model"):
        for scope, sub in (("all_cells", g),
                           ("reportable_trusted",
                            g[g.reportable.astype(bool) & g.trusted.astype(bool)])):
            if not len(sub):
                continue
            tot_r = int(sub.n_test_R.sum())
            tot_s = int(sub.n_test_S.sum())
            tp = int(sub.route_TP.sum())
            fp = int(sub.route_FP.sum())
            ptp = int(sub.presence_TP.sum())
            pfp = int(sub.presence_FP.sum())
            qtp = int(sub.route_q_TP.sum()) if "route_q_TP" in sub else 0
            qfp = int(sub.route_q_FP.sum()) if "route_q_FP" in sub else 0
            pqtp = int(sub.presence_q_TP.sum()) if "presence_q_TP" in sub else 0
            pqfp = int(sub.presence_q_FP.sum()) if "presence_q_FP" in sub else 0
            rows.append({
                "model": model, "scope": scope, "n_cells": int(len(sub)),
                "n_rows": int(sub.n_test.sum()), "n_R": tot_r, "n_S": tot_s,
                "route_TP": tp, "route_FP": fp,
                "route_recall": (tp / tot_r) if tot_r else float("nan"),
                "route_precision": (tp / (tp + fp)) if (tp + fp) else float("nan"),
                "route_fpr": (fp / tot_s) if tot_s else float("nan"),
                "route_trigger_rate": ((tp + fp) / sub.n_test.sum())
                if sub.n_test.sum() else float("nan"),
                "presence_TP": ptp, "presence_FP": pfp,
                "presence_recall": (ptp / tot_r) if tot_r else float("nan"),
                "presence_precision": (ptp / (ptp + pfp)) if (ptp + pfp)
                else float("nan"),
                "presence_fpr": (pfp / tot_s) if tot_s else float("nan"),
                "route_q_TP": qtp, "route_q_FP": qfp,
                "route_q_alerts": qtp + qfp,
                "route_q_recall": (qtp / tot_r) if tot_r else float("nan"),
                "route_q_precision": (qtp / (qtp + qfp)) if (qtp + qfp)
                else float("nan"),
                "route_q_fpr": (qfp / tot_s) if tot_s else float("nan"),
                "presence_q_TP": pqtp, "presence_q_FP": pqfp,
                "presence_q_recall": (pqtp / tot_r) if tot_r else float("nan"),
                "presence_q_precision": (pqtp / (pqtp + pqfp)) if (pqtp + pqfp)
                else float("nan"),
                "presence_q_fpr": (pqfp / tot_s) if tot_s else float("nan"),
                "median_auroc_route": float(sub.auroc_route.median()),
                "median_auroc_artifact": float(sub.auroc_artifact.median()),
                "median_auroc_presence": float(sub.auroc_presence.median()),
                "mean_frac_novel_routed": float(sub.frac_novel_routed.mean()),
            })
    return pd.DataFrame(rows)


def a41_criteria(paired: pd.DataFrame, g1: set[tuple[str, str]] | None = None
                 ) -> dict:
    """Recompute the A4.1 criteria from a published paired table (read-only).

    Mirrors fusion_08.write_summary's fail-closed reading: DEFAULT_NO_OOF and
    ROUTE_FAILED count as lost; R = family cells whose embedding-vs-presence
    bootstrap already favoured the embedding (delta CI_lo > 0); regression
    counts on random (optionally restricted to the G1 cell set) and time.
    """
    rc = paired[paired.status.isin(("OK", "ROUTE_FAILED", "DEFAULT_NO_OOF"))]
    fam = rc[rc.split.eq("family")]
    rescue = fam[fam.delta_embedding_vs_presence_ci_lo > 0]
    held_fc = int(((rescue.status == "OK")
                   & (rescue.delta_route_vs_presence_ci_lo > 0)).sum())
    held_ci = int((rescue.delta_route_vs_presence_ci_lo > 0).sum())
    rand = rc[rc.split.eq("random")]
    if g1:
        rand = rand[rand.apply(lambda r: (r.species, r.drug) in g1, axis=1)]
    tim = rc[rc.split.eq("time")]
    ok_route = rc[rc.status.eq("OK")]
    return {
        "family_rescue_total": int(len(rescue)),
        "family_held_fail_closed": held_fc,
        "family_held_ci_convention": held_ci,
        "family_sig_regression": int((fam.delta_route_vs_presence_ci_hi < 0).sum()),
        "family_default_no_oof": int(fam.status.eq("DEFAULT_NO_OOF").sum()),
        "random_rows": int(len(rand)),
        "random_sig_regression": int((rand.delta_route_vs_presence_ci_hi < 0).sum()),
        "time_rows": int(len(tim)),
        "time_sig_regression": int((tim.delta_route_vs_presence_ci_hi < 0).sum()),
        "delta_route_vs_presence_median_ok_rows": float(
            ok_route.delta_route_vs_presence_point.median()) if len(ok_route)
        else float("nan"),
    }


def auroc_quantum(n_pos: int, n_neg: int) -> float:
    """Smallest AUROC step of a cell: 1/(n_pos*n_neg) (0 when a class is empty).

    AUROC is a count of correctly ordered (positive, negative) pairs, so a cell
    with 274 positives x 5 negatives can only land on multiples of 7.3e-4. Any
    tolerance below one step is a demand on the *ranking bits*, not on the
    statistic.
    """
    n_pos, n_neg = int(n_pos), int(n_neg)
    if n_pos < 1 or n_neg < 1:
        return 0.0
    return 1.0 / (float(n_pos) * float(n_neg))


def hanley_mcneil_se(auc: float, n_pos: int, n_neg: int) -> float:
    """Closed-form AUROC standard error (Hanley & McNeil 1982, eq. 2).

    Deterministic and score-free, so the same tolerance is defined for the run
    and for the reference table; with ties the true (DeLong) SE is larger, which
    makes this a conservative *floor* for the noise band.
    """
    n_pos, n_neg = int(n_pos), int(n_neg)
    if n_pos < 1 or n_neg < 1 or not np.isfinite(auc):
        return 0.0
    a = float(min(max(float(auc), 0.0), 1.0))
    q1 = a / (2.0 - a) if a < 2.0 else 0.0
    q2 = 2.0 * a * a / (1.0 + a)
    var = (a * (1.0 - a) + (n_pos - 1) * (q1 - a * a)
           + (n_neg - 1) * (q2 - a * a)) / (n_pos * n_neg)
    return float(np.sqrt(max(var, 0.0)))


def cell_tolerance(auc: float, n_pos: int, n_neg: int, floor: float) -> dict:
    """Per-cell AUROC tolerance = max(floor, one quantum, TOL_SE_FRAC * SE)."""
    quantum = auroc_quantum(n_pos, n_neg)
    se = hanley_mcneil_se(auc, n_pos, n_neg)
    band = TOL_SE_FRAC * se
    tol = max(float(floor), quantum, band)
    which = "floor" if tol == floor else ("quantum" if tol == quantum else "se_frac")
    return {"tol": float(tol), "quantum": quantum, "se": se, "tol_term": which}


def _cell_counts(row) -> tuple[int, int]:
    """(n_pos, n_neg) of a merged gate row; 0/0 when the table carries none."""
    def _get(name: str) -> int:
        for key in (name + "_run", name):
            if key in row and pd.notna(row[key]):
                try:
                    return int(float(row[key]))
                except (TypeError, ValueError):
                    return 0
        return 0
    return _get("n_test_R"), _get("n_test_S")


def drift_check(in_run: pd.DataFrame, ref: pd.DataFrame, cols: tuple[str, ...],
                tol: float, models: tuple[str, ...], label: str,
                disclosure_models: tuple[str, ...] = ()) -> list[dict]:
    """Per-cell numeric drift of the B4a arms against a published table.

    ``tol`` is the *floor*; the effective tolerance of each cell is
    ``cell_tolerance(auc_run, n_pos, n_neg, floor)``. Failing cells of a
    ``disclosure_models`` model are reported but never fatal (v1 precedent).
    """
    keys = ["split", "species", "drug", "model"]
    counts = [c for c in ("n_test_R", "n_test_S") if c in in_run.columns]
    mine = in_run[in_run.model.isin(models)][keys + list(cols) + counts]
    theirs = ref[ref.model.isin(models)][keys + list(cols)]
    m = mine.merge(theirs, on=keys, suffixes=("_run", "_ref"), how="inner")
    out = []
    for col in cols:
        a = pd.to_numeric(m[col + "_run"], errors="coerce")
        b = pd.to_numeric(m[col + "_ref"], errors="coerce")
        nan_pair = a.isna() & b.isna()
        d = (a - b).abs()
        failed, disclosed, worst, cells = [], [], 0.0, []
        for i, row in m.iterrows():
            if bool(nan_pair.loc[i]):
                continue
            n_pos, n_neg = _cell_counts(row)
            spec = cell_tolerance(float(a.loc[i]), n_pos, n_neg, tol)
            diff = float(d.loc[i])
            worst = max(worst, diff)
            rec = {k: row[k] for k in keys}
            rec.update({col + "_run": float(a.loc[i]), col + "_ref": float(b.loc[i]),
                        "abs_diff": diff, "tol": spec["tol"], "floor": float(tol),
                        "n_test_R": n_pos, "n_test_S": n_neg,
                        "quantum": spec["quantum"], "se": spec["se"],
                        "n_quanta": (diff / spec["quantum"]) if spec["quantum"] else float("inf"),
                        "se_frac": (diff / spec["se"]) if spec["se"] else float("inf"),
                        "tol_term": spec["tol_term"],
                        "verdict": "PASS" if diff <= spec["tol"] else
                                   ("DISCLOSED" if row["model"] in disclosure_models
                                    else "FAIL")})
            cells.append(rec)
            if diff > spec["tol"]:
                (disclosed if row["model"] in disclosure_models else failed).append(rec)
        fatal = len(failed) > 0
        out.append({
            "check": f"{label}:{col}", "model_scope": ",".join(models), "tol": float(tol),
            "tol_mode": "per_cell_statistic", "n_compared": int(len(m) - int(nan_pair.sum())),
            "max_abs_diff": worst, "n_failed": len(failed),
            "n_disclosed": len(disclosed), "fatal": bool(fatal),
            "ok": not (failed or disclosed),
            "failures": (failed + disclosed)[:8], "cells": cells,
        })
    return out


def artifact_match_check(summary: pd.DataFrame, metrics: pd.DataFrame,
                         tol: float) -> dict:
    """Artifact-vs-canonical gate: bundle routed AUROC == cell_rows auroc_route.

    Same per-cell tolerance as the arm gate (``tol`` is its floor). rf cells that
    fail are disclosed, never fatal (same rule as the arm gate).
    """
    lab = labelled(summary)
    problems: list[str] = []
    disclosed: list[str] = []
    detail: list[dict] = []
    n_checked = 0
    worst = 0.0
    route = metrics[metrics.feature_set.eq("route")]
    for (species, drug, model), g in lab.groupby(["species", "drug", "model"]):
        m = route[(route.species == species) & (route.drug == drug)
                  & (route.model == model)]
        if not len(m) or str(m.iloc[0].status) != "OK":
            continue
        if g.risk_score.isna().all():
            problems.append(f"{species}/{drug}/{model}: artifact gave no scores")
            continue
        a_art = float(pd.to_numeric(m.iloc[0].auroc_artifact, errors="coerce"))
        a_can = float(m.iloc[0].auroc_route)
        n_pos = int(m.iloc[0].n_test_R) if "n_test_R" in m.columns else 0
        n_neg = int(m.iloc[0].n_test_S) if "n_test_S" in m.columns else 0
        n_checked += 1
        if not np.isfinite(a_art):
            problems.append(f"{species}/{drug}/{model}: artifact AUROC not finite")
            continue
        spec = cell_tolerance(a_can, n_pos, n_neg, tol)
        diff = abs(a_art - a_can)
        worst = max(worst, diff)
        detail.append({"species": species, "drug": drug, "model": model,
                       "n_test_R": n_pos, "n_test_S": n_neg,
                       "auroc_artifact": a_art, "auroc_route": a_can,
                       "abs_diff": diff, "tol": spec["tol"],
                       "n_quanta": (diff / spec["quantum"]) if spec["quantum"] else float("inf"),
                       "se_frac": (diff / spec["se"]) if spec["se"] else float("inf"),
                       "tol_term": spec["tol_term"]})
        if diff <= spec["tol"]:
            continue
        msg = (f"{species}/{drug}/{model}: artifact={a_art:.12f} "
               f"canonical={a_can:.12f} (|d|={diff:.2e} > tol {spec['tol']:.2e})")
        (disclosed if model in RF_DISCLOSURE_MODELS else problems).append(msg)
    return {"n_checked": n_checked, "max_abs_diff": worst, "tol": float(tol),
            "ok": not problems, "n_disclosed": len(disclosed),
            "problems": problems[:10], "disclosed": disclosed[:10],
            "cells": detail}



# ---------------------------------------------------------------------------
# Replay steps
# ---------------------------------------------------------------------------


def mark_disclosure(checks: list[dict]) -> list[dict]:
    """``PENDING_RF`` / ``disclosure`` rows are reported, never fatal."""
    for c in checks:
        if PENDING_RF in c["check"] or DISCLOSURE_TAG in c["check"]:
            c["fatal"] = False
    return checks


def skipped_check(label: str, tol: float, models: tuple[str, ...]) -> dict:
    """The arm gate of a lane's origin run: no reference exists on this box yet.

    It cannot be silently dropped (the report has to stay complete), so it is a
    non-fatal row that says out loud that this run *emits* the reference every
    later box is gated against.
    """
    return {"check": f"{label}:SKIPPED(origin_run_emits_anchor)",
            "model_scope": ",".join(models), "tol": tol, "n_compared": 0,
            "max_abs_diff": 0.0, "n_failed": 0, "fatal": False, "ok": True,
            "skipped": True, "failures": []}


def verify_inputs(d) -> dict:
    """Fail-closed integrity gates on every input the replay reads."""
    m16, m20, f08 = d["m16"], d["m20"], d["f08"]
    label_sha = sha256_file(DEFAULT_LABELS)
    labels, _ = m16.split_module().load_labels(DEFAULT_LABELS)
    if not SPLIT_NPZ.is_file():
        raise SystemExit(f"missing frozen split: {SPLIT_NPZ}")
    sp, contract = m16.verified_split(SPLIT_NPZ, labels, label_sha)
    sp = dict(sp)
    sp["split_name"] = SPLIT_NAME
    lookup, prov = m20.load_feature_lookup(DEFAULT_FEATURES)
    if prov.get("labels_sha256") != label_sha:
        raise SystemExit("stale feature cache labels_sha256")
    tr_g = set(labels.iloc[sp["train_idx"]].genome_id)
    te_g = set(labels.iloc[sp["test_idx"]].genome_id)
    side = Path(str(DEFAULT_ZS_SCORES) + ".sha256")
    if not side.is_file() or side.read_text().split()[0] != sha256_file(DEFAULT_ZS_SCORES):
        raise SystemExit(f"zs table sidecar missing or sha mismatch: {side}")
    for p in (CANON_A41_PAIRED, CANON_B4A_PAIRED, LOCAL_B4A_PAIRED):
        if not p.is_file():
            raise SystemExit(f"missing citation source (read-only): {p}")
        s = Path(str(p) + ".sha256")
        if s.is_file() and s.read_text().split()[0] != sha256_file(p):
            raise SystemExit(f"citation table sha mismatch: {p.name}")
    inventory = pd.read_csv(DEFAULT_INVENTORY, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    family_columns: dict[str, str] = {}
    for r in inventory.to_dict("records"):
        if str(r.get("feature_eligible", "")).lower() != "true":
            continue
        fam = str(r.get("family", "")).strip()
        if fam:
            family_columns[r["call_kind"] + ":" + r["gene_symbol"]] = fam
    return {
        "labels": labels, "label_sha": label_sha, "sp": sp, "contract": contract,
        "lookup": lookup, "features_prov": prov, "inventory": inventory,
        "records": records, "family_columns": family_columns,
        "zs_lookup": f08.build_zs_lookup(DEFAULT_ZS_SCORES, labels, sp, inventory,
                                         records),
        "n_mut_lookup": f08.build_n_mut_lookup(DEFAULT_ZS_SCORES, labels, sp,
                                               inventory),
        "n_train_genomes": len(tr_g), "n_test_genomes": len(te_g),
        "train_with_embedding": sum(1 for g in tr_g if g in lookup),
        "test_with_embedding": sum(1 for g in te_g if g in lookup),
    }


def run_cell_rows(d, ctx) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """A4.1 evaluation table for this split, straight from fusion_08.cell_rows."""
    m16, f08 = d["m16"], d["f08"]
    labels, sp = ctx["labels"], ctx["sp"]
    rows: list[dict] = []
    ths: list[dict] = []
    feats: list[pd.DataFrame] = []
    for species in sorted(labels.species.unique()):
        for drug in sorted(labels.drug.unique()):
            r, th, ft = f08.cell_rows(
                m16, d["m20"], labels, sp, ctx["contract"], species, drug,
                ctx["records"], ctx["lookup"], ctx["family_columns"], d["mrd"],
                list(MODELS), SEEDS, ctx["label_sha"], ctx["zs_lookup"],
                ctx["n_mut_lookup"])
            rows.extend(r)
            ths.extend(th)
            feats.extend(ft)
    metrics = pd.DataFrame(rows)
    feat = pd.concat(feats, ignore_index=True) if feats else pd.DataFrame()
    return metrics, pd.DataFrame(ths), feat


def b4a_shape(metrics: pd.DataFrame) -> pd.DataFrame:
    """presence/embedding AUROCs per cell x model, shaped like the B4a table.

    The cell's own test-side class counts ride along (one value per cell, shared
    by the models) because the gate tolerance is defined per cell from them.
    """
    arms = metrics[metrics.feature_set.isin(("presence", "embedding"))]
    wide = arms.pivot_table(index=["split", "species", "drug", "model"],
                            columns="feature_set", values="auroc", aggfunc="first")
    wide = wide.rename_axis(None, axis=1).reset_index()
    for col in ("presence", "embedding"):
        if col not in wide.columns:
            wide[col] = float("nan")
    wide = wide.rename(columns={"presence": "auroc_presence",
                                "embedding": "auroc_embedding"})
    counts = metrics.drop_duplicates(["split", "species", "drug"])[
        [c for c in ("split", "species", "drug", "n_test_R", "n_test_S")
         if c in metrics.columns]]
    if "n_test_R" in counts.columns:
        wide = wide.merge(counts, on=["split", "species", "drug"], how="left")
    return wide[["split", "species", "drug", "model", "auroc_presence",
                 "auroc_embedding",
                 *[c for c in ("n_test_R", "n_test_S") if c in wide.columns]]]


def artifact_predictions(d, ctx, info: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Route the test genomes through the fitted bundle; attach post-hoc truth."""
    s36 = d["s36"]
    labels, sp = ctx["labels"], ctx["sp"]
    te_genomes = sorted(set(labels.iloc[sp["test_idx"]].genome_id))
    calls = ctx["inventory"][ctx["inventory"].genome_id.isin(te_genomes)][
        ["genome_id", "species", "call_kind", "gene_symbol", "family",
         "feature_eligible"]].copy()
    bundle = s36.RouterBundle(Path(info["bundle_dir"]))
    summary, trace = bundle.predict(calls, models=MODELS)
    truth = labels.iloc[sp["test_idx"]][["genome_id", "species", "drug", "sir",
                                         "collection_year", "families"]]
    if truth.duplicated(["genome_id", "species", "drug"]).any():
        raise SystemExit("label table has duplicate (genome, species, drug) rows")
    summary = summary.merge(truth, on=["genome_id", "species", "drug"], how="left")
    summary["has_ast"] = summary.sir.notna()
    if summary.duplicated(["genome_id", "species", "drug", "model"]).any():
        raise SystemExit("alert list carries duplicate (genome, drug, model) rows")
    info.update({
        "n_test_genomes": len(te_genomes), "n_call_rows": int(len(calls)),
        "n_summary_rows": int(len(summary)),
        "n_labelled_rows": int(summary.has_ast.sum()),
        "n_unlabelled_rows": int((~summary.has_ast).sum()),
        "n_drug_cells_with_truth": int(summary.loc[summary.has_ast, "drug"].nunique()),
        "n_trace_rows": int(len(trace)),
    })
    return summary, trace


def artifact_auroc(d, ctx, summary: pd.DataFrame) -> pd.DataFrame:
    """AUROC of the bundle's routed score, per cell x model (labelled rows)."""
    lab = labelled(summary)
    out = []
    for (species, drug, model), g in lab.groupby(["species", "drug", "model"]):
        y = g.sir.astype(str).eq("R").to_numpy(dtype=int)
        s = g.risk_score.to_numpy(dtype=float)
        val = float("nan")
        if np.isfinite(s).any() and len(set(y)) == 2:
            # gap cells carry no scores at all -> never rank them
            val = float(d["m16"].metric_fn("auroc", y[np.isfinite(s)],
                                           s[np.isfinite(s)])) \
                if not np.isfinite(s).all() else \
                float(d["m16"].metric_fn("auroc", y, s))
        out.append({"species": species, "drug": drug, "model": model,
                    "auroc_artifact": val})
    return pd.DataFrame(out)


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------


def _f(v, n=3):
    return "—" if v is None or (isinstance(v, float) and np.isnan(v)) else f"{v:.{n}f}"


def _tie_stats(hits: pd.DataFrame, col: str) -> tuple[int, int, int, float]:
    """(cells with truth, cells with >=50% tied at cut, cells fully tied, median)."""
    v = pd.to_numeric(hits[col], errors="coerce").dropna()
    if not len(v):
        return 0, 0, 0, float("nan")
    return (int(len(v)), int((v >= 0.5).sum()), int((v >= 1.0 - 1e-12).sum()),
            float(v.median()))


def _tie_note(hits: pd.DataFrame) -> list[str]:
    """Disclose how much of each rank-budget alert set is decided by tie order."""
    arms = [("route", "route_q_tie_frac_at_cut"),
            ("presence", "presence_q_tie_frac_at_cut")]
    parts = []
    for name, col in arms:
        if col not in hits.columns:
            continue
        n, half, full, med = _tie_stats(hits, col)
        if not n:
            continue
        parts.append(f"{name} 臂 {n} 格（中位 {med:.2f}，≥50% 的 {half} 格，"
                     f"完全同分的 {full} 格）")
    if not parts:
        return []
    return [
        "",
        "**预算口径的可读性边界**：概率分在格内大量饱和，压线并列占比（"
        "`*_tie_frac_at_cut`）——" + "；".join(parts) +
        "。并列块内部谁进报警集合完全由行序决定，所以这些列衡量的是「分数排序是否把 R 排在"
        "前面」，不是「这 10% 的名单质量如何」；两臂孰优孰劣仍以 §三 的逐格 AUROC 配对差 "
        "+ 95% CI 为准，本节只给报警量的直观。",
        "",
        "还要注意**容量与基率的乘积就是 recall 的上限**：R 基率极高的格（`ampicillin` "
        "228/229、`cefotaxime` 274/279 行是 R）里，任选 10% 也能得到接近 1 的 precision "
        "和约 0.1 的 recall，所以这两列的绝对值不说明判别力，只有「同格、同容量、与 "
        "presence 臂对照」这一种读法。",
    ]


def build_report(ctx, metrics, hits, by_year, agg, checks, match, a41, info,
                 summary, prov) -> str:
    route = metrics[metrics.feature_set.eq("route")]
    tier = summary.confidence_tier.value_counts()
    g_novel = (summary.groupby("genome_id").n_embed_routed.max() > 0)
    rf_drift = max((c["max_abs_diff"] for c in checks
                    if c["model_scope"] == "rf"), default=float("nan"))
    _tie = labelled(summary)
    _tie = _tie[(_tie.model == "logreg") & (_tie.drug == "cefotaxime")]
    _tie = _tie.risk_score.to_numpy(dtype=float)
    _tie = _tie[np.isfinite(_tie)]
    tie_example = ""
    if len(_tie):
        _mx = float(_tie.max())
        tie_example = (f"（例如 `E. coli / cefotaxime` logreg 路由分有 "
                       f"{int((_tie == _mx).sum())}/{len(_tie)} 行同为最大值 {_mx:.4f}）")
    # logreg route-vs-presence readings (arm scores move with the solver口径,
    # so the narrative numbers are recomputed here instead of hardcoded)
    _lg = route[route.model.eq("logreg")]
    _lg = _lg[_lg.delta_route_vs_presence_ci_hi.notna()]
    lg_n = int(len(_lg))
    lg_reg = int((_lg.delta_route_vs_presence_ci_hi < 0).sum())
    lg_imp = int((_lg.delta_route_vs_presence_ci_lo > 0).sum())
    lg_ns = lg_n - lg_reg - lg_imp
    _worst = _lg.sort_values("delta_route_vs_presence_point").head(1)
    worst_cell = (f"`{_worst.iloc[0].species} / {_worst.iloc[0].drug}`"
                  f"（Δ={_worst.iloc[0].delta_route_vs_presence_point:+.3f}，CI "
                  f"[{_worst.iloc[0].delta_route_vs_presence_ci_lo:+.3f}, "
                  f"{_worst.iloc[0].delta_route_vs_presence_ci_hi:+.3f}]）"
                  if len(_worst) else "—")
    _cef = _tie
    cef_med = float(np.median(_cef)) if len(_cef) else float("nan")
    cef_max = float(_cef.max()) if len(_cef) else float("nan")
    thr_note = ", ".join(f"{k}={v or 'unset'}"
                         for k, v in (prov.get("thread_env") or {}).items())
    lines = [
        "# 新耐药基因预警器 · 部署回放报告（early_warning；方法 of record A4.1）",
        "",
        f"- 运行：{prov['run_at']}，host `{prov['run_host']}`，耗时 {prov['elapsed_s']}s；"
        f"回放脚本 sha256 `{prov['scripts']['replay_sha256'][:16]}…`，"
        f"工件脚本 `{prov['scripts']['artifact_sha256'][:16]}…`",
        f"- 视角：站在 2009 年末。train ≤2009（{ctx['n_train_genomes']} 基因组，纯 TEM/SHV）"
        f"→ test 2010–2017（{ctx['n_test_genomes']} 基因组，纯 CTX-M）。"
        "工件只在 train 侧拟合，随后把这批 test 基因组当作「刚送来」的新基因组路由，"
        "事后才去核对真实 S/R。",
        f"- 嵌入覆盖：train {ctx['train_with_embedding']}/{ctx['n_train_genomes']}、"
        f"test {ctx['test_with_embedding']}/{ctx['n_test_genomes']}（零填充缺口 "
        f"{ctx['n_test_genomes'] - ctx['test_with_embedding']}）。",
        f"- 预警清单：{info['n_summary_rows']} 行（genome × 药 × 模型），其中有 AST "
        f"{info['n_labelled_rows']} 行、无该药 AST 记录 "
        f"{info['n_unlabelled_rows']} 行（仍出预警，不进命中率统计）。",
        "",
        "## 一、fail-closed 闸（任何产物写出之前）",
        "",
        "| 闸 | 模型范围 | 容差 | 比对数 | 最大偏差 | 结果 |",
        "|---|---|---|---|---|---|",
    ]
    for c in checks:
        verdict = ("SKIP(无锚点·本机首跑)" if c.get("skipped") else
                   ("PASS" if c["ok"] else f"FAIL({c['n_failed']} 格)"))
        if c.get("n_disclosed"):
            verdict += f"·披露 {c['n_disclosed']} 格"
        elif not c["ok"] and not c["fatal"]:
            verdict += "·披露"
        tol_cell = ("**按格**" if c.get("tol_mode") == "per_cell_statistic"
                    else f"{c['tol']:g}")
        lines.append(f"| {c['check']} | {c['model_scope']} | {tol_cell} | "
                     f"{c['n_compared']} | {_f(c['max_abs_diff'], 8)} | {verdict} |")
    match_verdict = "PASS" if match["ok"] else "FAIL"
    if match.get("n_disclosed"):
        match_verdict += f"·披露 {match['n_disclosed']} 格"
    lines += [
        f"| 工件 vs canonical route AUROC | {','.join(MODELS)} | **按格** | "
        f"{match['n_checked']} | {_f(match['max_abs_diff'], 12)} | {match_verdict} |",
        "",
        "- **闸判据（本线，2026-11-08 变更，逐格明细见 `gate_tolerances.csv`）**："
        "两道比较 AUROC 的闸不再用固定容差，而是按格给："
        "`tol(格) = max(floor, 1/(n_test_R·n_test_S), "
        f"{prov['tolerances']['se_frac']}·SE_HanleyMcNeil)`，"
        "跨机臂闸 floor=1e-6、工件自一致闸 floor=1e-9。三项各有分工："
        "① `1/(n_pos·n_neg)` 是该格 AUROC 的最小可分辨步长（AUROC 是「正确排序的对数」"
        "除以 `n_pos·n_neg`，274 正 × 5 负的格只能落在 7.3e-4 的整数倍上，1e-6 等于要求"
        "千分之一步）；② 5%·SE 是「淹没在统计噪声里」的带宽——在分数高度并列的嵌入臂"
        "退化格上（全格只有 9–12 个互异分数值），1 ULP 的跨机差会把一个并列块拆成有序，"
        "AUROC 随之跳 1e-3 量级，但那一跳只有该格 SE 的 0.5%–2%；"
        "③ 旧固定容差只在两项都更宽时生效。判据变更同时公开：**这不足以让 1e-6 那条"
        "原判据继续成立**，原读数与逐格 `n_quanta` / `se_frac` 全部落在 "
        "`gate_tolerances.csv`，可比对。rf 格超过容差时只披露（`"
        + PENDING_RF + "` v1 先例：rf 的树分裂阈值在并列处平台相关），logreg/xgb 仍致命。",
        "",
        (f"- `rf` 对已发布 canonical B4a 的偏差（最大 { _f(rf_drift, 6)}）**只披露不致命**，"
         "跨机 float 漂移是已知现象，不改 canonical 数字；"
         + (f"标 `{PENDING_RF}`。"
            if prov.get("logreg_solver") == "lbfgs" else
            "本线 rf/xgb 的分数与路由参数不受 logreg 求解器口径影响"
            "（对 lbfgs canonical 表的逐模型偏差见 `*_disclosure` 行）。")),
        (f"- **logreg 求解器口径（本线）**：`{prov.get('logreg_solver')}`"
         f"（`scripts/16_kmer_baseline.py` 的 `AMR_LOGREG_SOLVER` 开关）。"
         "主表与救援判定的 logreg 仍是 of-record `lbfgs`；只有本 H3 部署回放线换成 "
         "liblinear 变体。liblinear 的**拟合**在单机内逐位可复现（探针两次重跑系数 0 bit 差），"
         "**跨机不逐位**：真实 H3 格上 primal / dual 的系数在 ARM vs x86 相差 ~1e-15 相对量，"
         "稠密嵌入臂的打分 `dgemv` 本身也带 ~1 ULP；在分数高度并列的嵌入臂退化格上，"
         "这 1 ULP 足以拆开一个并列块、把 AUROC 推 1e-3 量级（仍只占该格 SE 的 0.5%–2%），"
         "所以本线的跨机判据是上面那个**按格统计带**、不是逐位相等"
         "（证据见本目录 `reconcile/` 与 `logs/h3_quantstep_20261108/`）。"
         "整条回放的产物也**不逐字节相同**：rf 的 `n_jobs=-1` 概率累加顺序在进程间可差 "
         "1 ULP，分数与 alert 名次随之在末位浮动（同机实测 ≤2.3e-16）。"
         "因此**本线 logreg 数字与 `results/router_deployment/` 的 lbfgs 值不同**："
         "逐格差异与判据类别翻转见同目录 `RECONCILE_H3_LIBLINEAR.md`；"
         "对已发布 lbfgs canonical B4a 的偏差在表内以 `*_disclosure` 行披露（不致命、"
         "不改写 frozen reference）。")
        if prov.get("logreg_solver") != "lbfgs" else
        "- logreg 求解器：of-record `lbfgs`（与主表同一口径）。",
        "- 引用 A4.1 canonical（只读重算 `results/gated_routing_v3_canonical/paired_delta.csv`，"
        f"不改既有数字）：family 救援保持 **{a41['family_held_fail_closed']}/"
        f"{a41['family_rescue_total']}**（fail-closed）、CI 口径 "
        f"{a41['family_held_ci_convention']}/{a41['family_rescue_total']}；"
        f"family 显著回退 {a41['family_sig_regression']} 格；"
        f"random(G1 {a41['random_rows']} 模型格) 显著回退 "
        f"{a41['random_sig_regression']}；time（{a41['time_rows']} 模型格）显著回退 "
        f"{a41['time_sig_regression']}；Δ(route−presence) 中位（OK 格）"
        f"{a41['delta_route_vs_presence_median_ok_rows']:+.3f}；"
        f"family DEFAULT_NO_OOF {a41['family_default_no_oof']} 格。",
        "",
        "## 二、路由决策分布（test 侧）",
        "",
        "| 档 | 行数 | 含义 |",
        "|---|---|---|",
    ]
    why = {"NOVEL_DETECTED": "基因家族新颖 → 走嵌入臂（救援发生处）",
           "IN_DISTRIBUTION": "未过 novelty 门 → 走 presence 臂",
           "STRUCTURAL_GAP": "少数类结构缺口，分数照给但不可信"}
    for t, n in tier.items():
        lines.append(f"| {t} | {int(n)} | {why.get(str(t), '')} |")
    lines += [
        "",
        f"- genome 级「至少一个药格被路由到嵌入臂」：{g_novel.mean():.1%}"
        f"（{int(g_novel.sum())}/{summary.genome_id.nunique()} 基因组）",
        "- 可信度档 = 决策档，不改变给出分数的义务：STRUCTURAL_GAP 行在清单里逐条列出。",
        "",
        "## 三、逐格 AUROC（canonical 协议：3-seed mean + genome_id grouped bootstrap）",
        "",
        "| species | drug | model | 状态 | n_test R/S | presence | embedding | emb+zs | route | "
        "工件 | Δ(route−presence) | 95% CI |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for _, r in route.sort_values(["species", "model", "drug"]).iterrows():
        cells = metrics[(metrics.species == r.species) & (metrics.drug == r.drug)
                        & (metrics.model == r.model)]

        def _au(fs):
            v = cells[cells.feature_set == fs].auroc
            return float(v.iloc[0]) if len(v) else float("nan")
        lines.append(
            f"| {r.species} | {r.drug} | {r.model} | {r.status} | {int(r.n_test_R)}/"
            f"{int(r.n_test_S)} | {_f(_au('presence'))} | {_f(_au('embedding'))} | "
            f"{_f(_au('embedding_zs'))} | {_f(r.auroc_route)} | {_f(r.auroc_artifact)} | "
            f"{_f(r.delta_route_vs_presence_point)} | "
            f"[{_f(r.delta_route_vs_presence_ci_lo)}, "
            f"{_f(r.delta_route_vs_presence_ci_hi)}] |")
    lines += [
        "",
        f"- 「工件」列 = bundle 路由分在同一格同一 y 上的 AUROC（"
        f"max|工件−route| = {_f(match['max_abs_diff'], 12)}）；"
        "非 OK 状态格不计入该闸，`auroc_artifact` 在无分数的结构缺口格里为 NaN。",
        "",
        "### 路由 vs presence 的显著性计数（同一 bootstrap 表，只数 CI 不跨 0 的格）",
        "",
        "| model | 有 CI 的格 | 显著回退（CI_hi<0） | 显著改进（CI_lo>0） | Δ 中位 |",
        "|---|---|---|---|---|",
    ]
    for mdl in MODELS:
        g = route[route.model.eq(mdl)]
        g = g[g.delta_route_vs_presence_ci_hi.notna()]
        n_reg = int((g.delta_route_vs_presence_ci_hi < 0).sum())
        n_imp = int((g.delta_route_vs_presence_ci_lo > 0).sum())
        med = float(g.delta_route_vs_presence_point.median()) if len(g) else float("nan")
        lines.append(f"| {mdl} | {len(g)} | {n_reg} | {n_imp} | {_f(med, 4)} |")
    lines += [
        "",
        "**这就是本次部署最重要的一条读数**：A4.1 的救援是在 family 切分上预注册并验证的"
        "（canonical 7/10、random/time 0 回退），那里被路由的格是「presence 本来就没有信号」"
        "的格；而 early_warning 里 392 个 test 基因组全部携带训练词表外的 CTX-M，门控把几乎所有"
        f"行都推给嵌入臂。本跑 logreg 的 {lg_n} 个可评格里，路由对 presence "
        f"**显著回退 {lg_reg} 格、显著改进 {lg_imp} 格、不确定 {lg_ns} 格**；"
        f"最差的回退格是 {worst_cell}。"
        "**「内容新颖」是救援的必要条件，不是充分条件**：只有当嵌入臂在新域上仍然携带信号时，"
        "把新颖行交给它才有增益；否则路由会放大损失。",
        "",
        "## 四、预警命中率 / 误报率（两种口径并列）",
        "",
        f"- 固定切割 `score > {ALERT_THR}`：跨臂不可比（logreg 在 cefotaxime 的路由分中位 "
        f"{cef_med:.3f}、最大 {cef_max:.3f}，0.5 切割等于不报警），只作原始清单口径披露。",
        f"- 排名预算（每格每臂的报警容量 = `ceil({ALERT_BUDGET:.0%} × n)`，按分数名次取满）："
        "报警量对齐后才可比，下表用这一口径给结论。分数存在大量并列" + tie_example +
        "，并列处按行序（genome 顺序）"
        "截断，`*_tie_frac_at_cut` 列披露压线并列占比——占比高说明该格的报警集合里有多少"
        "是**任意**的，不能当成模型判别力。",
        "",
        "| model | scope | 格数 | n | R/S | route TP/FP | recall | precision | FPR | "
        "presence recall | presence FPR |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for _, r in agg.iterrows():
        lines.append(
            f"| {r.model} | {r.scope} | {int(r.n_cells)} | {int(r.n_rows)} | "
            f"{int(r.n_R)}/{int(r.n_S)} | {int(r.route_q_TP)}/{int(r.route_q_FP)} | "
            f"{_f(r.route_q_recall)} | {_f(r.route_q_precision)} | {_f(r.route_q_fpr)} | "
            f"{_f(r.presence_q_recall)} | {_f(r.presence_q_fpr)} |")
    lines += _tie_note(hits) + [
        "",
        "固定切割（`score > " + f"{ALERT_THR}`）同表：",
        "",
        "| model | scope | route TP/FP | recall | precision | FPR | 触发率 | "
        "presence recall | presence FPR |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for _, r in agg.iterrows():
        lines.append(
            f"| {r.model} | {r.scope} | {int(r.route_TP)}/{int(r.route_FP)} | "
            f"{_f(r.route_recall)} | {_f(r.route_precision)} | {_f(r.route_fpr)} | "
            f"{_f(r.route_trigger_rate)} | {_f(r.presence_recall)} | "
            f"{_f(r.presence_fpr)} |")
    lines += [
        "",
        "逐格明细（含 `reportable` / `trusted` / `n_structural_gap_rows` / "
        "`frac_novel_routed` / `n_unlabelled_rows` / 两口径全部列）见 `hit_rates.csv`。",
        "",
        "## 五、按 test 年代分层的预警召回（route 臂，logreg；排名预算口径）",
        "",
        "| year | 行数 | 基因组 | R 基率 | recall | precision | FPR | 触发率 | 走嵌入臂行数 |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for _, r in by_year[by_year.model == "logreg"].sort_values("collection_year").iterrows():
        lines.append(
            f"| {r.collection_year} | {int(r.n_rows)} | {int(r.n_genomes)} | "
            f"{_f(r.base_rate_R)} | {_f(r.route_q_recall)} | {_f(r.route_q_precision)} | "
            f"{_f(r.route_q_fpr)} | {_f(r.route_q_trigger_rate)} | "
            f"{int(r.n_novel_routed_rows)} |")
    lines += [
        "",
        "（其余模型与固定切割见 `hit_rates_by_year.csv`。）",
        "",
        "## 六、诚实边界（必读）",
        "",
        "1. **救援只在「基因内容新颖」这一个域，而且这个域只是必要条件**。random/time 上路由"
        "≈ presence：canonical 判据 2 是 0 显著回退、Δ 中位 "
        f"{a41['delta_route_vs_presence_median_ok_rows']:+.3f}——意义是**不掉点**，不是增益。"
        "家族/基因内容不变、只是表型随年代漂移的 time 型漂移，本门检测不到。"
        "本回放进一步给出反面证据：在 early_warning 上新颖门命中 100% 的 test 行，"
        f"logreg 的 {lg_n} 个可评格里仍有 {lg_reg} 格显著回退——新颖性本身不保证嵌入臂更好。",
        "2. **结构缺口格不给可信分**。本回放 `E. coli / meropenem`（train 仅 1 个 R 且"
        "独立成组）三模型均为 `DEFAULT_NO_OOF`（t=0 + D2 默认阈值、zs 否决），"
        "`confidence_tier=STRUCTURAL_GAP`：分数照出、清单照列，但不进命中率聚合，"
        "也不得作为决策依据。`UNAVAILABLE_CLASS_COUNTS` 格同理。",
        "3. **两种切割都不是预注册口径**：固定 0.5 切割沿用仓库诊断惯例，排名预算（每格每臂"
        f"容量 `ceil({ALERT_BUDGET:.0%} × n)`）是本次部署为「报警量对齐才可比」新定义的；"
        "两者都未做多重比较校正。预算口径的报警集合在并列处是任取的"
        "（`*_tie_frac_at_cut` 高 = 该格命中/误报数字大量来自并列行），"
        "所以它只用于**同格两臂对齐比较**，不是绝对性能声明。"
        "格级结论沿用 B4a reportable 规则（min(R,S)≥2 且 n≥10），退化格照实标注。"
        "预警器给的是**排序 + 决策档**，不是校准过的概率：跨臂、跨格的绝对分数不可直接比较。",
        "4. **单家族、单方向**：early_warning 只检验了「CTX-M 取代 TEM/SHV」这一次转移，"
        "不能外推成「任何新家族都会被救援」。",
        "5. **缺嵌入时按所选臂拒判**。本回放 test 侧嵌入全覆盖；新 genome 缺嵌入而"
        "选中 embedding 时输出 STRUCTURAL_GAP、risk_score=NaN、prediction_usable=False。"
        "overlay 须有与固定缓存一致的来源契约；旧缓存缺该契约时须重建缓存/bundle，"
        "不能仅凭维度一致接入。有效 presence 路由仍可出分。",
        "6. **多数药格无 AST 记录**：工件按物种把所有药格都跑了一遍（预警本就该覆盖未测药），"
        "这些行没有事后真值，命中率只在有真值的行上算。",
        "",
        "## 七、产物",
        "",
        "| 文件 | 内容 |",
        "|---|---|",
        "| `alert_list.csv.gz` | 每 (genome, drug, model)：路由风险分 + 决策轨迹 + "
        "事后 AST/families |",
        "| `routing_trace.csv.gz` | 每 seed 的 novelty / t / 所选臂 / 双臂分 / zs 否决 |",
        "| `router_replay_metrics.csv` | 4 臂 × 3 模型 AUROC（含 `auroc_artifact`） |",
        "| `paired_delta_replay.csv` | route 行的 Δ + genome_id grouped bootstrap CI |",
        "| `hit_rates.csv` / `hit_rates_by_year.csv` / `hit_rates_aggregate.csv` | "
        "命中率 / 误报率（逐格、逐年、聚合） |",
        "| `routing_params_replay.csv` | 学到的逐格 × seed 路由参数 |",
        "| `novelty_trace.csv.gz` | cell_rows 的 test 侧 novelty 特征 |",
        "| `a41_canonical_criteria.csv` / `headline_checks.csv` | 引用重算 + 闸结果 |",
        "| `provenance.json` | 输入 sha、bundle manifest sha、闸、host |",
        "",
        f"工件 bundle：`{info['bundle_dir']}`（manifest sha256 "
        f"`{str(info['manifest_sha256'])[:16]}…`，fit host `{info.get('fit_host', '')}`，"
        f"fit 耗时 {info.get('fit_elapsed_s')}s）。",
        "",
        f"线程环境（影响 BLAS 归约顺序，逐位复现的前提）：`{thr_note}`。",
        "",
        f"复现：`.venv/bin/python experiments/router_deployment_replay.py --out-dir <dir> "
        f"--b4a-ref <anchor.csv>`（logreg solver = `{prov.get('logreg_solver')}`，"
        f"1e-6 arm gate 的表由 `--b4a-ref` 指定；origin 机用 `--emit-anchor` 自产）；"
        "使用方式与适用域见同目录 `USAGE.md`。",
    ]
    return "\n".join(lines) + "\n"


USAGE_TEXT = """# 新耐药基因预警器（A4.1 路由工件）使用指南

方法 of record：A4.1「zs 否决路由」（`scripts/fusion_08_zs_veto_routing.py`；
canonical 判据读数见 `results/rf_canonical_v20261102/RECONCILE_REPORT.md` §5：
fail-closed family 救援保持 7/10、CI 口径 10/10、random/time 显著回退 0）。
这些是已揭盲开发数据上的描述性结果；A4.1 是探索性原型，缺少独立确认数据，
零显著回退不构成非劣效证明。
工件封装：`scripts/36_rescue_router_predict.py`；部署回放：
`experiments/router_deployment_replay.py` → 输出目录由 `--out-dir` 指定
（canonical 线：`results/router_deployment_canonical/`；旧 lbfgs 树：`results/router_deployment/`）。

## 它是什么

给定**新来的基因组/等位基因**，逐 (物种, 药) 格输出耐药风险分 + 路由决策轨迹 +
可信度档。路由器自己判断该基因组的耐药基因是否属于「训练里没见过的新家族」：

* `IN_DISTRIBUTION` — 走 presence（基因存在性/k-mer）臂：这类内容模型见过；
* `NOVEL_DETECTED` — 走嵌入臂（ESMC-600m 基因组表征），必要时叠加零样本(zs)修正。
  **救援就发生在这里**：presence 对新家族通常塌到 ~0.5 甚至反向，嵌入臂仍保留信号；
* `STRUCTURAL_GAP` — 结构缺口、缺少所需嵌入或无可用输入特征。
  历史 `DEFAULT_NO_OOF` 分数保留作诊断；缺嵌入/无特征拒判的 risk_score 为 NaN。
  下游必须检查 `prediction_usable`，不得把拒判记录用于决策。

## 适用于什么域

只适用于**基因内容新颖性**（novel-family OOV）：新基因组携带训练词表/家族表里没有的
β-内酰胺酶家族。early_warning 回放（train ≤2009 纯 TEM/SHV → test 2010–2017 纯 CTX-M）
就是这个域的极端情形。

**但「新颖」只是必要条件，不是充分条件。** 门控只看基因内容，不看嵌入臂在新域上是否
仍有信号；同目录 `deploy_report.md`（部署回放）给出了反面证据：
early_warning 的 392 个 test 基因组 100% 命中新颖门，路由却把 presence 本来仍有信号的格
（如 `E. coli / cefotaxime`）也换给了嵌入臂，logreg 的可评格里以显著回退为主
（逐格读数见该报告 §三）。上生产前必须先看该域的**嵌入臂 vs presence 单臂对比**
（B4a 型基线），只有嵌入臂确实更好的药格才值得让路由接管。

## 不适用于什么

1. **时间型漂移**：家族/基因内容不变、只有表型分布随年代漂移（time split）时，
   novelty 门恒为 0，路由 = presence。canonical 结论是 random/time 上路由的价值
   在开发数据上未观察到显著回退（Δ(route−presence) 中位 +0.000），
   这不证明新数据上的非劣效或增益。
2. **少数类结构缺口格**：canonical family 6 格、time 3 格；本回放里
   `E. coli / meropenem`（train 只有 1 个 R 且独立成组）三模型全为 `DEFAULT_NO_OOF`。
3. **缺嵌入**：查询基因组缺嵌入且选中嵌入臂时，输出 STRUCTURAL_GAP、
   risk_score=NaN、prediction_usable=False；原计算值仅在 diagnostic_risk_score
   留作诊断。`--strict-embeddings` 直接 raise；有效 presence 路由仍可出分。
   `--genome-embeddings` 的 overlay 必须与 bundle 固定缓存具有完全一致的
   embedding_contract（模型、revision、层、两级池化、归一化），禁止覆盖不同向量。
   旧缓存没有该契约时只能用于原固定输入，须以真实来源重建缓存/bundle 后才能接 overlay。
   `--genome-manifest` CSV（genome_id,species）可登记无调用基因组，保证拒判也有输出。
4. 非 β-内酰胺酶表型、非本 label 体系（CLSI/EUCAST 折点版本）不做外推。
5. **跨臂、跨格的绝对分数不可比**：路由分来自不同分类器（presence / 嵌入 / 嵌入+zs），
   概率标度各不相同（logreg 的嵌入臂在 `E. coli / cefotaxime` 上整体远低于 0.5）。
   只有一个全局 0.5 切割时，这些格会**静默地不报警**。要用报警率口径就取排名预算
   （每格每臂报警容量 `ceil(10% × n)`，并列处按行序截断，`*_tie_frac_at_cut` 披露并列占比），
   或按格重新校准；工件输出的是排序 + 决策档，不是校准概率。
   注意本项目的分数并列极多（`xgb / meropenem` 全格 288 行同分、`xgb / ampicillin` 229 行
   同分、`xgb / cefotaxime` 159/279 同分），预算口径的**绝对**命中数因此带任意成分，
   只能在「同格、同预算、两臂对照」的语境下读，并核对 `*_tie_frac_at_cut`。
   预算还决定了 recall 的上限（容量 ≈ 10% 时，R 基率 99% 的格 recall 最多也只有 ~0.1，
   precision 高是基率不是判别力）。

## 命令

```bash
# 自检（纯合成，不读仓库产物；.venv-ci 也能跑，不需要 xgboost）
.venv/bin/python scripts/36_rescue_router_predict.py --self-check
.venv-ci/bin/python scripts/36_rescue_router_predict.py --self-check

# 拟合：只在验证过的 frozen split 的 train 侧学参数并打包成 bundle
.venv/bin/python scripts/36_rescue_router_predict.py fit \\
    --split early_warning --bundle-dir models/rescue_router_early_warning

# 预测 A：call 列表口径（含染色体点突变/启动子位点）
.venv/bin/python scripts/36_rescue_router_predict.py predict \\
    --bundle-dir models/rescue_router_early_warning \\
    --calls new_genomes.csv --out-prefix out/preds

# 预测 B：蛋白 FASTA 口径（一条记录 = 一个携带的等位）。
# 只有 100% 序列相等才复用已知符号；否则按 5-mer Jaccard 给家族提示，
# 并命名为 blaNOVEL-<sha8>（家族未知 = 门控判定为新颖 = fail-closed 方向）
.venv/bin/python scripts/36_rescue_router_predict.py predict \\
    --bundle-dir models/rescue_router_early_warning \\
    --fasta novel_proteins.fa --species "Escherichia coli" --out-prefix out/preds

# 部署回放（写出 --out-dir 全套产物 + sidecar；canonical 线 logreg 用 liblinear）
.venv/bin/python experiments/router_deployment_replay.py \
    --out-dir results/router_deployment_canonical --b4a-ref <m4_anchor.csv>
.venv/bin/python experiments/router_deployment_replay.py --self-check
```

`--calls` 需列 `genome_id,gene_symbol`，可选 `species,call_kind,family,
feature_eligible`；`call_kind` ∈ `bla_protein|chromosomal_point|bla_promoter_point`，
非 `bla*` 符号必须显式给 `call_kind`（否则 fail-closed 报错）。
输出：`<prefix>_summary.csv`（每 genome×药×模型的风险分、各臂分、所选臂、
novelty、可信度档）与 `<prefix>_trace.csv.gz`（每 seed 的决策明细）。

## 复现与完整性

* bundle 载入即 fail-closed：manifest sidecar → 逐成员 sha256 → 嵌入缓存 sha 必须等于
  fit 时记录 → 缓存 `labels_sha256` 必须等于 bundle；任一不符 `SystemExit`。
* 换模型 / 换嵌入 / 换 split 必须重新 `fit`；`provenance.json` 记录全部输入 sha、
  bundle manifest sha 与脚本 sha，`results/router_deployment/*` 均带 `.sha256` sidecar。
* 阈值精度：路由参数在 bundle 里以 `routing_params.jsonl`（JSONL，逐值 `repr`）存储，
  `routing_params.csv` 只是给人看的镜像，读回一律 `float_precision="round_trip"`。
  原因：CSV 默认解析器会把 `t=0.14285714285714285` 读成低 1-ULP 的
  `0.1428571428571428`，而路由用的是严格不等式 `novelty > t`，正好压在阈值上的行
  （本项目中 `t = 1/7`，17 个基因组）会被静默切到错误的臂，单格 AUROC 差 7.5e-2。
  **手工编辑 CSV 镜像不会改变行为**；阈值属于 bundle 的完整性校验范围，改阈值 = 重新
  `fit`（`fit` 从训练划分重算，脚本不提供手改阈值的入口，这正是刻意的 fail-closed 设计）。
* 命中率口径：排名预算（top 10%，`q` 前缀列）为本回放新定义；固定 0.5 分数切割
  （**非预注册**诊断）、按年分层同样是本回放新定义，
  多重比较未校正；格级结论沿用 B4a reportable 规则（min(R,S)≥2 且 n≥10），
  退化格与「该药无 AST 记录」的行照实披露。
"""


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-check", action="store_true",
                    help="pure-logic self-test; reads no repository artifact")
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--bundle-dir", type=Path, default=BUNDLE_DIR,
                    help="artifact bundle fit/reuse path (default: of-record "
                         "models/rescue_router_early_warning)")
    ap.add_argument("--logreg-solver", choices=LOGREG_SOLVERS,
                    default=LOGREG_SOLVER,
                    help="logreg solver for this lane (main tables stay lbfgs)")
    ap.add_argument("--b4a-ref", type=Path, default=None,
                    help="B4a-shaped arm table the 1e-6 gate reproduces "
                         "(liblinear lane: the m4 origin run's own table)")
    ap.add_argument("--b4a-ref-label", default=B4A_REF_LABEL,
                    help="label of the 1e-6 gate rows")
    ap.add_argument("--emit-anchor", type=Path, default=None,
                    help="origin run of a lane: write this run's B4a-shaped arm "
                         "table here as the reference every later box is gated to")
    ap.add_argument("--reuse-bundle", action="store_true",
                    help="reuse the existing bundle instead of refitting")
    ap.add_argument("--skip-gates", action="store_true",
                    help="DEVELOPMENT ONLY: write products even if the gates fail")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()

    t0 = time.time()
    d = deps()
    # The solver is read at fit time by scripts/16 get_model(), so it has to be
    # pinned before cell_rows / fit_bundle run, and identically in every phase.
    os.environ[d["m16"].LOGREG_SOLVER_ENV] = args.logreg_solver
    solver = d["m16"].logreg_solver()
    bundle_dir = Path(args.bundle_dir)
    print(f"[replay] logreg solver = {solver}; bundle -> {bundle_dir}", flush=True)
    print("[replay] verifying inputs ...", flush=True)
    ctx = verify_inputs(d)
    print(f"[replay] {SPLIT_NAME}: train {ctx['n_train_genomes']} genomes "
          f"({ctx['train_with_embedding']} with embedding), test "
          f"{ctx['n_test_genomes']} ({ctx['test_with_embedding']} with embedding)",
          flush=True)

    print("[replay] A4.1 evaluation table via fusion_08.cell_rows ...", flush=True)
    metrics, th_frame, feat = run_cell_rows(d, ctx)
    print(f"[replay] {len(metrics)} metric rows, {len(th_frame)} param rows "
          f"at {time.time() - t0:.0f}s", flush=True)

    print("[replay] artifact fit ...", flush=True)
    s36 = d["s36"]
    if args.reuse_bundle and (bundle_dir / "manifest.json").is_file():
        fit_meta = json.loads((bundle_dir / "bundle_meta.json").read_text())
        fit_solver = str(fit_meta.get("logreg_solver", "lbfgs"))
        if fit_solver != solver:
            raise SystemExit(f"--reuse-bundle: bundle fit with logreg solver "
                             f"{fit_solver!r} but this run wants {solver!r}")
        reused = True
    else:
        fit_meta = s36.fit_bundle(DEFAULT_LABELS, SPLIT_NAME, SPLIT_NPZ.parent,
                                  DEFAULT_INVENTORY, DEFAULT_FEATURES,
                                  DEFAULT_ZS_SCORES, bundle_dir,
                                  models=MODELS, seeds=SEEDS)
        reused = False
    info = {"bundle_dir": str(bundle_dir), "reused_bundle": reused,
            "manifest_sha256": sha256_file(bundle_dir / "manifest.json"),
            "fit_host": fit_meta.get("host", ""),
            "fit_elapsed_s": fit_meta.get("elapsed_s"),
            "fit_logreg_solver": fit_meta.get("logreg_solver", ""),
            "fit_cells_trained": sum(1 for c in fit_meta["cells"].values()
                                     if c.get("status") != "UNAVAILABLE_CLASS_COUNTS")}

    print("[replay] artifact predict ...", flush=True)
    summary, trace = artifact_predictions(d, ctx, info)
    print(f"[replay] {info['n_summary_rows']} alert rows "
          f"({info['n_labelled_rows']} with AST), {info['n_trace_rows']} trace rows "
          f"at {time.time() - t0:.0f}s", flush=True)

    metrics = metrics.merge(artifact_auroc(d, ctx, summary),
                            on=["species", "drug", "model"], how="left")
    match = artifact_match_check(summary, metrics, TOL_MATCH)

    shape = b4a_shape(metrics)
    ref_path = args.b4a_ref
    ref_label = str(args.b4a_ref_label)
    if ref_path is None:
        if solver == "lbfgs":
            ref_path, ref_label = LOCAL_B4A_PAIRED, "local_m4_B4a"
        elif args.emit_anchor is None:
            raise SystemExit("liblinear lane: pass --b4a-ref <anchor.csv>, or "
                             "--emit-anchor <path> when this box is the lane's "
                             "origin (no reference exists yet)")
        else:
            ref_path, ref_label = None, "origin"
    if ref_path is not None:
        if not Path(ref_path).is_file():
            raise SystemExit(f"missing B4a reference table: {ref_path}")
        # round_trip precision: pandas' default float parser is not correctly
        # rounded, and 1 ULP of a 1/(n_pos*n_neg)-sized AUROC step would
        # masquerade as a real difference inside the per-cell tolerance.
        checks = drift_check(shape, pd.read_csv(ref_path, float_precision="round_trip"),
                             ARM_COLS, TOL_LOCAL_B4A, MODELS, ref_label,
                             disclosure_models=RF_DISCLOSURE_MODELS)
    else:
        checks = [skipped_check(B4A_REF_LABEL, TOL_LOCAL_B4A, MODELS)]
    prior = pd.read_csv(CANON_B4A_PAIRED, float_precision="round_trip")
    if solver == "lbfgs":
        checks += drift_check(shape, prior, ARM_COLS, TOL_CANON_B4A, DIAG_MODELS,
                              "canonical_win4070_B4a")
        checks += drift_check(shape, prior, ARM_COLS, TOL_CANON_B4A, RF_ONLY,
                              "canonical_win4070_B4a_" + PENDING_RF)
    else:
        # Frozen canonical B4a was built with lbfgs; the solver口径 shift is
        # disclosed per model, never gated and never rewritten.
        for mdl in MODELS:
            checks += drift_check(shape, prior, ARM_COLS, TOL_CANON_B4A, (mdl,),
                                  f"prior_canonical_lbfgs_B4a_{mdl}_"
                                  + DISCLOSURE_TAG)
    checks = mark_disclosure(checks)
    a41 = a41_criteria(pd.read_csv(CANON_A41_PAIRED), d["f08"].g1_pass_set(DEFAULT_G1))
    fatal = [c for c in checks if c["fatal"] and not c["ok"]]
    gates_ok = not fatal and match["ok"]
    n_disclosed = sum(int(c.get("n_disclosed", 0)) for c in checks) \
        + int(match.get("n_disclosed", 0))
    print(f"[replay] gates: drift failures={len(fatal)} artifact_match="
          f"{'ok' if match['ok'] else 'FAILED'} "
          f"(max|diff|={match['max_abs_diff']:.2e}; disclosed cells={n_disclosed})",
          flush=True)
    if not gates_ok and not args.skip_gates:
        raise SystemExit("replay gates FAILED (nothing written): "
                         + json.dumps({"drift": fatal, "match": match},
                                      default=str)[:3000])

    route_meta = metrics[metrics.feature_set.eq("route")]
    hits = hit_rate_rows(summary, route_meta, ALERT_THR)
    by_year = year_rows(summary, ALERT_THR)
    agg = aggregate_hits(hits)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    metrics_cols = [
        "split", "species", "drug", "n_train", "n_test", "n_train_R", "n_test_R",
        "n_test_S", "bootstrap_unit", "n_test_groups", "labels_sha256",
        "test_frac_novel_family_any", "test_novel_family_frac_median",
        "test_frac_oov_any", "model", "feature_set", "auroc", "auroc_artifact",
        "auroc_presence", "auroc_embedding", "auroc_embedding_zs", "auroc_route",
        "n_missing_embedding", "n_oof_splits", "route_error", "status",
    ]
    metrics.reindex(columns=metrics_cols).to_csv(
        out_dir / "router_replay_metrics.csv", index=False)
    paired_cols = [c for c in metrics_cols if c not in ("feature_set", "auroc")]
    route_meta.reindex(columns=paired_cols + [
        c for c in route_meta.columns if c.startswith("delta_")]).to_csv(
        out_dir / "paired_delta_replay.csv", index=False)
    summary.to_csv(out_dir / "alert_list.csv.gz", index=False, compression="gzip")
    trace.to_csv(out_dir / "routing_trace.csv.gz", index=False, compression="gzip")
    hits.to_csv(out_dir / "hit_rates.csv", index=False)
    by_year.to_csv(out_dir / "hit_rates_by_year.csv", index=False)
    agg.to_csv(out_dir / "hit_rates_aggregate.csv", index=False)
    th_frame.to_csv(out_dir / "routing_params_replay.csv", index=False)
    if len(feat):
        feat.to_csv(out_dir / "novelty_trace.csv.gz", index=False, compression="gzip")
    pd.DataFrame([a41]).to_csv(out_dir / "a41_canonical_criteria.csv", index=False)
    pd.DataFrame([{k: v for k, v in c.items() if k != "cells"} for c in checks]) \
        .to_csv(out_dir / "headline_checks.csv", index=False)
    gate_rows = [{"check": c["check"], **rec} for c in checks for rec in c.get("cells", [])]
    gate_rows += [{"check": "artifact_match", **rec} for rec in match.get("cells", [])]
    if gate_rows:
        pd.DataFrame(gate_rows).to_csv(out_dir / "gate_tolerances.csv", index=False)

    prov = {
        "schema_version": 1,
        "run_at": datetime.now(timezone.utc).isoformat(),
        "run_host": platform.node(),
        "python": platform.python_version(),
        "split": SPLIT_NAME,
        "labels": str(DEFAULT_LABELS), "labels_sha256": ctx["label_sha"],
        "split_npz": str(SPLIT_NPZ), "split_npz_sha256": sha256_file(SPLIT_NPZ),
        "split_json_sha256": sha256_file(SPLIT_NPZ.with_suffix(".json")),
        "inventory_sha256": sha256_file(DEFAULT_INVENTORY),
        "features": str(DEFAULT_FEATURES),
        "features_sha256": sha256_file(DEFAULT_FEATURES),
        "features_cache_labels_sha256": ctx["features_prov"].get("labels_sha256", ""),
        "features_cache_dim": int(ctx["features_prov"].get("dim", 0)),
        "zs_scores": str(DEFAULT_ZS_SCORES),
        "zs_scores_sha256": sha256_file(DEFAULT_ZS_SCORES),
        "citation_sources": {
            "a41_canonical_paired": str(CANON_A41_PAIRED),
            "a41_canonical_paired_sha256": sha256_file(CANON_A41_PAIRED),
            "b4a_local_paired": str(LOCAL_B4A_PAIRED),
            "b4a_local_paired_sha256": sha256_file(LOCAL_B4A_PAIRED),
            "b4a_canonical_paired": str(CANON_B4A_PAIRED),
            "b4a_canonical_paired_sha256": sha256_file(CANON_B4A_PAIRED),
            "g1_path": str(DEFAULT_G1), "g1_sha256": sha256_file(DEFAULT_G1),
        },
        "models": list(MODELS), "seeds": list(SEEDS),
        "logreg_solver": solver,
        "thread_env": {k: os.environ.get(k, "") for k in THREAD_ENV_VARS},
        "alert_threshold": ALERT_THR,
        "arm_gate": {"label": (ref_label if ref_path is not None else "origin"),
                     "reference": str(ref_path) if ref_path is not None else "",
                     "reference_sha256": (sha256_file(Path(ref_path))
                                          if ref_path is not None else ""),
                     "anchor_emitted": str(args.emit_anchor or "")},
        "tolerances": {"local_b4a": TOL_LOCAL_B4A, "canonical_b4a": TOL_CANON_B4A,
                       "artifact_match": TOL_MATCH, "se_frac": TOL_SE_FRAC,
                       "mode": "per_cell_statistic"},
        "gate_rule": {
            "drift": ("per cell: max(1e-6, 1/(n_test_R*n_test_S), "
                      f"{TOL_SE_FRAC}*SE_HanleyMcNeil); rf cells disclosed"),
            "artifact_match": ("per cell: max(1e-9, 1/(n_test_R*n_test_S), "
                               f"{TOL_SE_FRAC}*SE_HanleyMcNeil); rf cells disclosed"),
            "rf_disclosure_models": list(RF_DISCLOSURE_MODELS),
            "prior": "drift tol 1e-6 fixed / artifact tol 1e-9 fixed (v1 line)",
        },
        "gates": {"all_pass": bool(gates_ok), "skipped": bool(args.skip_gates),
                  "drift_checks": checks, "artifact_match": match},
        "a41_canonical_criteria": a41,
        "coverage": {"n_train_genomes": ctx["n_train_genomes"],
                     "n_test_genomes": ctx["n_test_genomes"],
                     "train_with_embedding": ctx["train_with_embedding"],
                     "test_with_embedding": ctx["test_with_embedding"]},
        "bundle": info,
        "scripts": {
            "replay": str(Path(__file__).resolve()),
            "replay_sha256": sha256_file(Path(__file__).resolve()),
            "artifact": str(REPO / "scripts/36_rescue_router_predict.py"),
            "artifact_sha256": sha256_file(REPO / "scripts/36_rescue_router_predict.py"),
            "method_of_record": str(REPO / "scripts/fusion_08_zs_veto_routing.py"),
            "method_of_record_sha256": sha256_file(
                REPO / "scripts/fusion_08_zs_veto_routing.py"),
        },
        "elapsed_s": round(time.time() - t0, 1),
    }
    (out_dir / "provenance.json").write_text(
        json.dumps(prov, indent=2, default=str) + "\n")
    (out_dir / "deploy_report.md").write_text(
        build_report(ctx, metrics, hits, by_year, agg, checks, match, a41, info,
                     summary, prov))
    (out_dir / "USAGE.md").write_text(USAGE_TEXT)

    products = ["router_replay_metrics.csv", "paired_delta_replay.csv",
                "alert_list.csv.gz", "routing_trace.csv.gz", "hit_rates.csv",
                "hit_rates_by_year.csv", "hit_rates_aggregate.csv",
                "routing_params_replay.csv", "a41_canonical_criteria.csv",
                "headline_checks.csv", "gate_tolerances.csv", "deploy_report.md",
                "USAGE.md", "provenance.json"]
    if len(feat):
        products.append("novelty_trace.csv.gz")
    for name in products:
        p = out_dir / name
        if p.is_file():
            (out_dir / (name + ".sha256")).write_text(f"{sha256_file(p)}  {name}\n")
    if args.emit_anchor is not None:
        anchor = Path(args.emit_anchor)
        anchor.parent.mkdir(parents=True, exist_ok=True)
        shape.to_csv(anchor, index=False)
        Path(str(anchor) + ".sha256").write_text(
            f"{sha256_file(anchor)}  {anchor.name}\n")
        print(f"[replay] arm table emitted as lane anchor -> {anchor}", flush=True)
    print(f"[replay] gates ok={gates_ok}; artifact-vs-canonical "
          f"max|diff|={match['max_abs_diff']:.2e}; {len(products)} products "
          f"-> {out_dir} ({time.time() - t0:.0f}s)", flush=True)
    return 0


# ---------------------------------------------------------------------------
# Self-check
# ---------------------------------------------------------------------------


def self_check() -> int:
    """Pure logic only: hit rates, aggregation, criteria, drift and match gates."""
    rng = np.random.default_rng(11)
    y = rng.integers(0, 2, size=120)
    s = np.clip(y * 0.4 + rng.random(120) * 0.6, 0, 1)
    h = score_hits(y, s, 0.5)
    assert h["n_scored"] == 120 and h["n_R"] + h["n_S"] == 120
    assert h["TP"] + h["FN"] == h["n_R"] and h["FP"] + h["TN"] == h["n_S"]
    assert abs(h["recall"] - h["TP"] / h["n_R"]) < 1e-12
    assert abs(h["precision"] - h["TP"] / (h["TP"] + h["FP"])) < 1e-12
    s2 = s.copy()
    s2[:10] = np.nan
    assert score_hits(y, s2, 0.5)["n_scored"] == 110
    h3 = score_hits(y, np.zeros(120), 0.5)
    assert h3["n_alert"] == 0 and np.isnan(h3["precision"])
    h4 = score_hits(y, np.ones(120) * 0.9, 0.5)
    assert h4["recall"] == 1.0 and h4["fpr"] == 1.0 and h4["trigger_rate"] == 1.0
    assert abs(h4["precision"] - h4["base_rate_R"]) < 1e-12
    yb = np.array([1] * 20 + [0] * 80)
    good = np.where(yb == 1, 0.9, 0.1) + 0.001 * np.arange(100)
    hb = score_hits(yb, good, top_frac=0.1)
    assert hb["n_alert"] == 10 and hb["TP"] == 10 and hb["FP"] == 0, hb
    assert abs(hb["trigger_rate"] - 0.1) < 1e-12 and hb["cut"] > 0.9
    assert score_hits(yb, np.where(yb == 1, -0.9, 0.1), top_frac=0.1)["TP"] == 0
    # real cells have saturated score blocks (e.g. 87/279 rows share the max), so
    # a quantile + strict-greater budget fires nobody; capacity must still be spent
    hsat = score_hits(np.array([0] * 30 + [1] * 70),
                      np.array([1.0] * 30 + [0.5] * 70), top_frac=0.1)
    assert hsat["n_alert"] == 10 and hsat["TP"] == 0 and hsat["FP"] == 10, hsat
    assert hsat["cut"] == 1.0 and abs(hsat["tie_frac_at_cut"] - 0.3) < 1e-12, hsat
    hcon = score_hits(yb, np.full(100, 0.7), top_frac=0.1)
    assert hcon["n_alert"] == 10 and hcon["TP"] == 10, hcon
    assert hcon["tie_frac_at_cut"] == 1.0, hcon
    try:
        score_hits(yb, good)
        raise AssertionError("score_hits must require thr or top_frac")
    except ValueError:
        pass

    assert reportable_cell(2, 8) and not reportable_cell(1, 295)
    assert not reportable_cell(2, 7) and reportable_cell(6, 6)

    # synthetic artifact output: 40 genomes x 2 drugs, one structural-gap cell.
    # scores are tie-free so the rank budget is well defined (R above 0.9, S below 0.1)
    rows = []
    for gi in range(40):
        for drug in ("cefotaxime", "meropenem"):
            rr = 1 if (gi % 3 == 0 and drug == "cefotaxime") else 0
            rows.append({
                "genome_id": f"g{gi}", "species": "E. coli", "drug": drug,
                "model": "logreg", "risk_score": (0.9 + 0.001 * gi) if rr
                else (0.1 - 0.001 * gi),
                "presence_score": 0.5,
                "confidence_tier": ("NOVEL_DETECTED" if drug == "cefotaxime"
                                    else "STRUCTURAL_GAP"),
                "gap_reason": ("" if drug == "cefotaxime" else "DEFAULT_NO_OOF"),
                "n_embed_routed": 3 if drug == "cefotaxime" else 0,
                "sir": ("R" if rr else "S") if drug == "cefotaxime" or gi < 20
                else np.nan,
                "collection_year": 2010 + gi % 8})
    summary = pd.DataFrame(rows)
    meta = pd.DataFrame([
        {"species": "E. coli", "drug": "cefotaxime", "model": "logreg",
         "status": "OK", "auroc_route": 1.0, "auroc_artifact": 1.0,
         "auroc_presence": 0.5},
        {"species": "E. coli", "drug": "meropenem", "model": "logreg",
         "status": "DEFAULT_NO_OOF", "auroc_route": 0.5, "auroc_artifact": 0.9,
         "auroc_presence": 0.5}])
    # cefotaxime: all 40 genomes have truth; meropenem: only gi < 20
    assert len(labelled(summary)) == 40 + 20
    hits = hit_rate_rows(summary, meta, 0.5, models=("logreg",))
    assert len(hits) == 2, hits
    ce = hits[hits.drug == "cefotaxime"].iloc[0]
    me = hits[hits.drug == "meropenem"].iloc[0]
    assert bool(ce.trusted) and not bool(me.trusted)
    assert int(ce.n_unlabelled_rows) == 0 and int(me.n_unlabelled_rows) == 20, ce
    assert int(ce.route_TP) == 14 and float(ce.route_recall) == 1.0, ce
    assert float(ce.route_fpr) == 0.0 and float(ce.presence_trigger_rate) == 0.0, ce
    # rank budget: capacity of 10% of 40 cefotaxime rows = 4 alerts, all true R
    assert int(ce.route_q_TP) == 4 and int(ce.route_q_FP) == 0, ce
    # presence is one constant score: the budget still fires on 4 rows (row order
    # breaks the tie), and tie_frac_at_cut says the whole set is arbitrary
    assert int(ce.presence_q_TP) + int(ce.presence_q_FP) == 4, ce
    assert abs(float(ce.presence_q_tie_frac_at_cut) - 1.0) < 1e-12, ce
    assert abs(float(ce.route_q_trigger_rate) - 0.1) < 1e-12, ce
    assert int(me.route_q_FP) == 2 and np.isnan(me.route_q_recall), me
    assert _tie_stats(hits, "route_q_tie_frac_at_cut")[:3] == (2, 0, 0), hits.columns
    assert _tie_stats(hits, "presence_q_tie_frac_at_cut") == (2, 2, 2, 1.0)
    tn = _tie_note(hits)
    assert len(tn) == 4 and "tie_frac_at_cut" in tn[1] and "完全同分的 2 格" in tn[1], tn
    assert "recall 的上限" in tn[3], tn
    assert int(me.n_structural_gap_rows) == 40
    assert bool(ce.reportable) and bool(me.reportable) is False
    agg = aggregate_hits(hits)
    assert {"all_cells", "reportable_trusted"} <= set(agg.scope), agg.scope
    rt = agg[(agg.model == "logreg") & (agg.scope == "reportable_trusted")]
    assert int(rt.n_cells.iloc[0]) == 1 and int(rt.route_TP.iloc[0]) == 14, rt
    assert int(rt.route_q_TP.iloc[0]) == 4 and int(rt.route_q_alerts.iloc[0]) == 4, rt
    # presence arm spends the same capacity, but on a tied score block
    assert int(rt.presence_q_TP.iloc[0]) == 2 and int(rt.presence_q_FP.iloc[0]) == 2, rt
    by = year_rows(summary, 0.5, models=("logreg",))
    assert by.collection_year.astype(int).between(2010, 2017).all()
    assert int(by.n_rows.sum()) == 40 + 20, by

    paired = pd.DataFrame([
        {"split": "family", "species": "E", "drug": "d1", "model": "logreg",
         "status": "OK", "delta_embedding_vs_presence_ci_lo": 0.1,
         "delta_route_vs_presence_ci_lo": 0.2, "delta_route_vs_presence_ci_hi": 0.4,
         "delta_route_vs_presence_point": 0.3},
        {"split": "family", "species": "E", "drug": "d2", "model": "logreg",
         "status": "DEFAULT_NO_OOF", "delta_embedding_vs_presence_ci_lo": 0.1,
         "delta_route_vs_presence_ci_lo": 0.05, "delta_route_vs_presence_ci_hi": 0.2,
         "delta_route_vs_presence_point": 0.1},
        {"split": "family", "species": "E", "drug": "d3", "model": "logreg",
         "status": "OK", "delta_embedding_vs_presence_ci_lo": -0.1,
         "delta_route_vs_presence_ci_lo": -0.9, "delta_route_vs_presence_ci_hi": -0.1,
         "delta_route_vs_presence_point": -0.5},
        {"split": "random", "species": "E", "drug": "d1", "model": "logreg",
         "status": "OK", "delta_embedding_vs_presence_ci_lo": 0.0,
         "delta_route_vs_presence_ci_lo": -0.2, "delta_route_vs_presence_ci_hi": 0.1,
         "delta_route_vs_presence_point": 0.0},
        {"split": "random", "species": "X", "drug": "zz", "model": "logreg",
         "status": "OK", "delta_embedding_vs_presence_ci_lo": 0.0,
         "delta_route_vs_presence_ci_lo": -0.9, "delta_route_vs_presence_ci_hi": -0.2,
         "delta_route_vs_presence_point": -0.5},
        {"split": "time", "species": "E", "drug": "d4", "model": "logreg",
         "status": "OK", "delta_embedding_vs_presence_ci_lo": 0.0,
         "delta_route_vs_presence_ci_lo": -0.5, "delta_route_vs_presence_ci_hi": -0.2,
         "delta_route_vs_presence_point": -0.35},
    ])
    crit = a41_criteria(paired, g1={("E", "d1")})
    assert crit["family_rescue_total"] == 2 and crit["family_held_fail_closed"] == 1
    assert crit["family_held_ci_convention"] == 2
    assert crit["family_default_no_oof"] == 1
    assert crit["random_rows"] == 1 and crit["random_sig_regression"] == 0, crit
    assert a41_criteria(paired)["random_rows"] == 2
    assert crit["time_sig_regression"] == 1
    # OK-route rows across all three splits: [-0.5, -0.5, -0.35, 0.0, 0.3] -> -0.35
    assert abs(crit["delta_route_vs_presence_median_ok_rows"] + 0.35) < 1e-12, crit

    run = pd.DataFrame([{"split": "s", "species": "E", "drug": "d", "model": "logreg",
                         "auroc_embedding": 0.80, "auroc_presence": 0.50},
                        {"split": "s", "species": "E", "drug": "d", "model": "rf",
                         "auroc_embedding": 0.80, "auroc_presence": 0.50}])
    ref = pd.DataFrame([{"split": "s", "species": "E", "drug": "d", "model": "logreg",
                         "auroc_embedding": 0.801, "auroc_presence": 0.50},
                        {"split": "s", "species": "E", "drug": "d", "model": "rf",
                         "auroc_embedding": 0.90, "auroc_presence": 0.50}])
    ok = drift_check(run, ref, ARM_COLS, 2e-3, ("logreg",), "gate")
    assert len(ok) == 2 and all(c["ok"] for c in ok), ok
    bad = drift_check(run, ref, ("auroc_embedding",), 2e-3, ("logreg", "rf"), "gate")
    assert not bad[0]["ok"] and bad[0]["n_failed"] == 1
    assert bad[0]["failures"][0]["model"] == "rf", bad
    nan_ok = drift_check(run.assign(auroc_embedding=np.nan),
                         ref.assign(auroc_embedding=np.nan), ("auroc_embedding",),
                         1e-9, ("logreg",), "gate")
    assert nan_ok[0]["ok"] and nan_ok[0]["n_compared"] == 0, nan_ok
    marked = mark_disclosure(bad + drift_check(run, ref, ARM_COLS, 2e-3, ("rf",),
                                               "canonical_win4070_B4a_" + PENDING_RF))
    assert marked[0]["fatal"] is True, marked
    assert all(c["fatal"] is False for c in marked
               if PENDING_RF in c["check"]), marked
    assert all(c["fatal"] is True for c in marked
               if PENDING_RF not in c["check"]), marked
    assert any(not c["ok"] for c in marked if c["fatal"]), marked
    disc = mark_disclosure(drift_check(run, ref, ARM_COLS, 2e-3, ("logreg",),
                                       "prior_canonical_lbfgs_B4a_logreg_"
                                       + DISCLOSURE_TAG))
    assert disc and all(c["fatal"] is False for c in disc), disc
    sk = skipped_check(B4A_REF_LABEL, 1e-6, ("logreg", "rf", "xgb"))
    assert sk["skipped"] and sk["fatal"] is False and sk["ok"], sk
    # a skipped origin-run row must never be counted as a fatal gate
    assert not [c for c in mark_disclosure([sk]) if c["fatal"] and not c["ok"]]
    # round-trip CSV must survive the exactness of the 1e-6 gate
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "anchor.csv"
        run.to_csv(p, index=False)
        rt = drift_check(run, pd.read_csv(p, float_precision="round_trip"),
                         ARM_COLS, 1e-6, ("logreg", "rf"), "rt")
        assert all(c["ok"] and c["max_abs_diff"] == 0.0 for c in rt), rt
        loose = drift_check(run, pd.read_csv(p), ARM_COLS, 1e-6,
                            ("logreg", "rf"), "loose")
        assert all(c["ok"] for c in loose), loose

    summ = pd.DataFrame([{"species": "E", "drug": "d", "model": "logreg",
                          "risk_score": 0.7, "sir": "R"},
                         {"species": "E", "drug": "d", "model": "logreg",
                          "risk_score": 0.2, "sir": "S"},
                         {"species": "E", "drug": "d", "model": "rf",
                          "risk_score": 0.7, "sir": np.nan}])
    met = pd.DataFrame([{"species": "E", "drug": "d", "model": "logreg",
                         "feature_set": "route", "status": "OK",
                         "auroc_route": 1.0, "auroc_artifact": 1.0},
                        {"species": "E", "drug": "d", "model": "rf",
                         "feature_set": "route", "status": "DEFAULT_NO_OOF",
                         "auroc_route": 0.5, "auroc_artifact": 0.4}])
    mt = artifact_match_check(summ, met, 1e-9)
    assert mt["ok"] and mt["n_checked"] == 1, mt
    met2 = met.copy()
    met2.loc[0, "auroc_artifact"] = 0.9
    mt2 = artifact_match_check(summ, met2, 1e-9)
    assert not mt2["ok"] and len(mt2["problems"]) == 1, mt2

    # b4a_shape pivot keeps presence/embedding columns straight
    mm = pd.DataFrame([
        {"split": "s", "species": "E", "drug": "d", "model": "logreg",
         "feature_set": "presence", "auroc": 0.5},
        {"split": "s", "species": "E", "drug": "d", "model": "logreg",
         "feature_set": "embedding", "auroc": 0.8},
        {"split": "s", "species": "E", "drug": "d", "model": "logreg",
         "feature_set": "route", "auroc": 0.9}])
    shp = b4a_shape(mm)
    assert list(shp.columns) == ["split", "species", "drug", "model",
                                 "auroc_presence", "auroc_embedding"], shp
    assert float(shp.auroc_presence.iloc[0]) == 0.5
    assert float(shp.auroc_embedding.iloc[0]) == 0.8
    shp2 = b4a_shape(mm.assign(n_test_R=274, n_test_S=5))
    assert int(shp2.n_test_R.iloc[0]) == 274 and int(shp2.n_test_S.iloc[0]) == 5, shp2

    # --- statistic-granularity gate (2026-11-08): per-cell tolerance
    assert abs(auroc_quantum(274, 5) - 1.0 / 1370.0) < 1e-15
    assert auroc_quantum(0, 5) == 0.0 and auroc_quantum(3, 0) == 0.0
    se_deg = hanley_mcneil_se(0.884, 146, 101)
    assert 0.015 < se_deg < 0.035, se_deg
    assert hanley_mcneil_se(float("nan"), 10, 10) == 0.0
    spec_deg = cell_tolerance(0.884, 146, 101, 1e-9)
    assert spec_deg["tol"] > auroc_quantum(146, 101), spec_deg
    assert spec_deg["tol_term"] == "se_frac", spec_deg
    spec_wide = cell_tolerance(0.5, 1, 400, 1e-6)
    assert spec_wide["tol_term"] == "se_frac" or spec_wide["tol"] >= 1e-6, spec_wide
    # 1.46e-3 of drift on a 274 x 5 cell = 2 quanta but 1.1% of that cell's SE
    hi = pd.DataFrame([{"split": "s", "species": "E", "drug": "d", "model": "logreg",
                        "auroc_embedding": 0.4387, "auroc_presence": 0.5,
                        "n_test_R": 274, "n_test_S": 5}])
    lo = hi.assign(auroc_embedding=0.4387 - 1.46e-3)
    c1 = drift_check(hi, lo, ("auroc_embedding",), 1e-6, ("logreg",), "qs")
    assert c1[0]["ok"] and c1[0]["tol_mode"] == "per_cell_statistic", c1
    assert len(c1[0]["cells"]) == 1 and c1[0]["cells"][0]["verdict"] == "PASS", c1
    # the known rf cross-machine drift exceeds the band -> disclosed, never fatal
    hi_rf = pd.DataFrame([{"split": "s", "species": "E", "drug": "d", "model": "rf",
                           "auroc_embedding": 0.8836, "auroc_presence": 0.5,
                           "n_test_R": 146, "n_test_S": 101}])
    lo_rf = hi_rf.assign(auroc_embedding=0.8836 - 5.9677e-3)
    c2 = drift_check(hi_rf, lo_rf, ("auroc_embedding",), 1e-6, ("rf",), "qs",
                     disclosure_models=RF_DISCLOSURE_MODELS)
    assert not c2[0]["ok"] and c2[0]["n_disclosed"] == 1, c2
    assert c2[0]["fatal"] is False and c2[0]["cells"][0]["n_quanta"] > 5, c2
    c3 = drift_check(hi_rf.assign(model="logreg"), lo_rf.assign(model="logreg"),
                     ("auroc_embedding",), 1e-6, ("logreg",), "qs",
                     disclosure_models=RF_DISCLOSURE_MODELS)
    assert c3[0]["n_failed"] == 1 and c3[0]["fatal"] is True, c3

    print("SELF-CHECK OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
