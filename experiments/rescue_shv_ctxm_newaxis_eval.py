#!/usr/bin/env python3
"""B4b.2c: SHV/CTX-M new-axis blind prereg confirmation (lineage-law extrapolation).

Frozen plan: ``results/prereg_confirm/prereg_shv_ctxm_newaxis.md`` — hypotheses,
criteria, exclusions, data surface and the inference design are frozen there;
this script is only the executor. The confirmation run is fail-closed: it aborts
(writing nothing) unless (a) the plan exists and embeds THIS script's current
sha256, (b) the B4-2 headline anchors reproduce, (c) both arms' stored OK-cell
counts reproduce (SHV 9, CTX-M 7), (d) every stored OK cell reproduces its
``delta_auroc`` as ``mean(rescue_contrib)`` within tol 1e-6, (e) the recomputed
pairwise contributions reproduce the stored ``rescue_contrib`` column for logreg,
(f) the stored ``half`` column reproduces ``genome_half`` for every row of both
arms, and (g) both half1 surfaces are non-empty with non-degenerate encodings.

Role of each arm (frozen in the plan, not re-decided here):
  SHV  (family_era_matched_shv)  A = presence_margin  -> primary gate
                                 B = functional one-hot -> primary gate
                                 -> the ONLY arm that decides the extrapolation
                                    level L_FAMILY / L_PARTIAL_* / L_TEM_ONLY
  CTX-M (family_era_matched)     A = presence_margin  -> supporting gate
                                 B = group one-hot     -> descriptive,
                                    downgraded at preregistration because all
                                    47 CTX-M alleles are "extended-spectrum"
                                    (no functional grading to contrast). Never
                                    enters any verdict.

Estimators are reused verbatim from B4-1/B4-2 (``experiments/
rescue_dose_response_eval.py``) and the AMRFinder class parser from B4b.2a
(``experiments/rescue_lineage_catalog.py``); nothing is re-implemented.
Per-genome outcome ``rescue_contrib``; covariates cell-demeaned (cell =
species|drug); cell-stratified bootstrap B=10,000 seed=42; two-sided
SIGNAL/FAIL_NULL calls.

Outputs are new files prefixed ``shv_ctxm_newaxis_`` with sha256 sidecars;
nothing under data/processed or the existing results directories is written.
rf/xgb are not run here (plan 3: canonical logreg only).

Pure-logic helpers are exercised by tests/test_rescue_shv_ctxm_newaxis.py via
``--self-check`` (subprocess; test_ci_hygiene whitelist untouched) and the whole
write path via ``--dry-run`` on a synthetic in-memory face.

Usage (repo root):
  .venv/bin/python experiments/rescue_shv_ctxm_newaxis_eval.py --self-check
  .venv/bin/python experiments/rescue_shv_ctxm_newaxis_eval.py --mode preflight
  .venv/bin/python experiments/rescue_shv_ctxm_newaxis_eval.py --mode confirm
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import sha256_file  # noqa: E402

PREREG_PLAN = REPO / "results/prereg_confirm/prereg_shv_ctxm_newaxis.md"
PER_GENOME = REPO / "results/rescue_dose_response/per_genome_scores.csv"
INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
ALLELE_LABELS = REPO / "data/processed/bla_variant_labels.csv"
ALLELE_FASTA = REPO / "data/processed/allele_seqs.fa"
OUT_DIR = REPO / "results/prereg_confirm"
PREFIX = "shv_ctxm_newaxis_"

PRIMARY_MODEL = "logreg"
N_BOOT = 10_000
BOOT_SEED = 42
REPRO_TOL = 1e-6
CONTRIB_TOL = 1e-9
MIN_CLASS_GENOMES = 10
DEGENERATE_NONZERO_SHARE = 0.05
GROUP_MIN_IDENTITY = 0.50

# frozen arm table (plan 2/3)
ARMS: dict[str, dict] = {
    "shv": {
        "arm": "family_era_matched_shv",
        "family": "SHV",
        "label": "SHV (era-matched)",
        "lineage_axis": "functional",
        "lineage_name": "B_shv_lineage_onehot",
        "gate_role_a": "primary_gate",
        "gate_role_b": "primary_gate",
    },
    "ctxm": {
        "arm": "family_era_matched",
        "family": "CTX-M",
        "label": "CTX-M (era-matched)",
        "lineage_axis": "group",
        "lineage_name": "B_ctxm_group_onehot",
        "gate_role_a": "supporting_gate",
        "gate_role_b": "descriptive_downgraded_at_prereg",
    },
}
ARM_KEYS = ("shv", "ctxm")

# frozen SHV functional encoding (plan 3.2)
FUNCTIONAL_BASELINE = "broad_spectrum"
FUNCTIONAL_DUMMIES = ("IRT", "ESBL", "other", "none")
FUNCTIONAL_PRIORITY = ("IRT", "ESBL", "other", "broad_spectrum")
FUNCTIONAL_CLASSES = ("IRT", "ESBL", "other", "broad_spectrum", "none")

# frozen CTX-M group encoding (plan 3.3)
GROUP_PROTOTYPES = ("CTX-M-1", "CTX-M-2", "CTX-M-8", "CTX-M-9")
GROUP_BASELINE = "CTX-M-1"
GROUP_DUMMIES = ("CTX-M-2", "CTX-M-8", "CTX-M-9", "unassigned", "none")
GROUP_PRIORITY = ("CTX-M-1", "CTX-M-2", "CTX-M-8", "CTX-M-9", "unassigned")
GROUP_CLASSES = ("CTX-M-1", "CTX-M-2", "CTX-M-8", "CTX-M-9", "unassigned", "none")


def axis_spec(arm_key: str) -> dict:
    """Frozen class vocabulary of the arm's lineage axis (plan 3.2 / 3.3)."""
    if ARMS[arm_key]["lineage_axis"] == "functional":
        return {"baseline": FUNCTIONAL_BASELINE, "dummies": FUNCTIONAL_DUMMIES,
                "priority": FUNCTIONAL_PRIORITY, "classes": FUNCTIONAL_CLASSES}
    return {"baseline": GROUP_BASELINE, "dummies": GROUP_DUMMIES,
            "priority": GROUP_PRIORITY, "classes": GROUP_CLASSES}


# ---------------------------------------------------------------------------
# pure-logic helpers (self-check only; no artifact reads)
# ---------------------------------------------------------------------------


def presence_margin(score_presence) -> np.ndarray:
    """Axis A (plan 3.1): |score_presence - 0.5|; NaN passes through as NaN."""
    p = np.asarray(score_presence, dtype=float)
    return np.abs(p - 0.5)


def axis_degeneracy(x, nonzero_share_threshold=DEGENERATE_NONZERO_SHARE) -> dict:
    """Plan 3.1 degeneracy rule: IQR == 0 AND share of non-zero values < 5%."""
    v = np.asarray(x, dtype=float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return {"n": 0, "iqr": float("nan"), "nonzero_share": float("nan"),
                "degenerate": True}
    q25, q75 = np.percentile(v, [25.0, 75.0])
    iqr = float(q75 - q25)
    nz = float(np.mean(v != 0.0))
    return {"n": int(v.size), "iqr": iqr, "nonzero_share": nz,
            "degenerate": bool(iqr == 0.0 and nz < nonzero_share_threshold)}


def onehot_design(classes, categories) -> np.ndarray:
    """0/1 design matrix (n x k) for ``categories``; other classes are 0 rows."""
    cls = np.asarray(classes)
    cols = [(cls == c).astype(float) for c in categories]
    if not cols:
        return np.zeros((len(cls), 0), dtype=float)
    return np.stack(cols, axis=1)


def demean_columns(x, cell_ids) -> np.ndarray:
    """Cell-demean every column of a 2-D design matrix (dose cell_demean per col)."""
    x = np.asarray(x, dtype=float)
    if x.ndim == 1:
        x = x[:, None]
    return np.column_stack([_dose_cell_demean(x[:, j], cell_ids)
                           for j in range(x.shape[1])])


def ols_coef(x_demeaned, y_demeaned) -> np.ndarray:
    """OLS coefficient vector on demeaned design (no intercept: demeaned columns
    are orthogonal to the intercept, so slopes equal the FE estimates)."""
    x = np.asarray(x_demeaned, dtype=float)
    y = np.asarray(y_demeaned, dtype=float)
    if x.size == 0 or y.size == 0:
        return np.full(x.shape[1] if x.ndim == 2 else 0, np.nan)
    coef, *_ = np.linalg.lstsq(x, y, rcond=None)
    return np.asarray(coef, dtype=float)


def class_coef_bootstrap(y, classes, cell_ids, categories,
                         n_boot: int = N_BOOT, seed: int = BOOT_SEED) -> dict:
    """Cell-stratified bootstrap CI for the demeaned one-hot OLS coefficient
    vector (plan 3.2): point estimate + per-contrast 2.5/97.5 percentiles."""
    y = np.asarray(y, dtype=float)
    cls = np.asarray(classes)
    cells = np.asarray(cell_ids)
    mask = np.isfinite(y)
    y, cls, cells = y[mask], cls[mask], cells[mask]
    x = onehot_design(cls, categories)
    xd = demean_columns(x, cells)
    yd = _dose_cell_demean(y, cells)
    k = len(categories)
    if y.size < max(5, k + 1):
        return {"coef": [float("nan")] * k,
                "ci_lo": [float("nan")] * k, "ci_hi": [float("nan")] * k,
                "n_rows": int(y.size), "n_boot_valid": 0,
                "n_cells": int(len(pd.unique(cells)))}
    point = ols_coef(xd, yd)
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        idx = _dose_stratified_indices(cells, rng)
        if idx.size < max(5, k + 1):
            continue
        b = ols_coef(xd[idx], yd[idx])
        if np.all(np.isfinite(b)):
            boots.append(b)
    if boots:
        arr = np.stack(boots, axis=0)
        lo = np.percentile(arr, 2.5, axis=0)
        hi = np.percentile(arr, 97.5, axis=0)
    else:
        lo = np.full(k, np.nan)
        hi = np.full(k, np.nan)
    return {"coef": [float(v) for v in point],
            "ci_lo": [float(v) for v in lo], "ci_hi": [float(v) for v in hi],
            "n_rows": int(y.size), "n_boot_valid": int(len(boots)),
            "n_cells": int(len(pd.unique(cells)))}


def classify_shv(raw_class: str) -> str:
    """Map the B4b.2a ``classify_functional`` output onto the plan 3.2 table.

    IRT / ESBL / broad_spectrum pass through unchanged; every other parsed label
    (AmpC, carbapenemase, MBL, unclassified, other, empty) becomes ``other`` =
    "labeled allele that matches none of the plan's three text rules".
    """
    c = str(raw_class or "")
    if c in ("IRT", "ESBL", "broad_spectrum"):
        return c
    return "other"


def genome_class_priority(classes, priority=FUNCTIONAL_PRIORITY) -> str:
    """Multi-allele rule: first class in ``priority``; 'none' when no labeled
    allele was carried (an entirely unmapped class also falls back to 'other'
    unless the priority list itself names it)."""
    seen = set(classes)
    if not seen:
        return "none"
    for c in priority:
        if c in seen:
            return c
    return "other"


def two_sided_verdict(ci_lo, ci_hi, estimable: bool = True) -> tuple[str, str]:
    """Plan 3.1 / 3.2 two-sided call: SIGNAL (with direction) or FAIL_NULL."""
    if not estimable or not (np.isfinite(ci_lo) and np.isfinite(ci_hi)):
        return "FAIL_NULL_DEGENERATE", "na"
    if ci_lo > 0:
        return "SIGNAL", "positive"
    if ci_hi < 0:
        return "SIGNAL", "negative"
    return "FAIL_NULL", "na"


def joint_class_verdict(rows: list[dict],
                        min_genomes: int = MIN_CLASS_GENOMES) -> dict:
    """Plan 3.2.3-3.2.4 joint call over lineage contrasts.

    ``rows`` = per-class dicts with keys class, n_genomes, ci_lo, ci_hi.
    A class with n_genomes < ``min_genomes`` is ``degenerate_small_n`` and does
    not count toward the "at least one" refutation; if no class is eligible the
    axis is FAIL_NULL_DEGENERATE (empty/degenerate on half1).
    """
    for r in rows:
        r["degenerate_small_n"] = bool(int(r["n_genomes"]) < min_genomes)
    eligible = [r for r in rows if not r["degenerate_small_n"]]
    if not eligible:
        return {"verdict": "FAIL_NULL_DEGENERATE", "direction": "na",
                "driving_classes": [],
                "n_eligible_classes": 0,
                "degenerate_classes": [r["class"] for r in rows
                                       if r["degenerate_small_n"]]}
    hits = [r for r in eligible
            if np.isfinite(r["ci_lo"]) and np.isfinite(r["ci_hi"])
            and (r["ci_lo"] > 0 or r["ci_hi"] < 0)]
    degenerate_ci = [r["class"] for r in eligible
                     if not (np.isfinite(r["ci_lo"]) and np.isfinite(r["ci_hi"]))]
    if hits:
        direction = ("positive"
                     if all(r["ci_lo"] > 0 for r in hits)
                     else "negative" if all(r["ci_hi"] < 0 for r in hits)
                     else "mixed_sign")
        return {"verdict": "SIGNAL", "direction": direction,
                "driving_classes": [r["class"] for r in hits],
                "n_eligible_classes": len(eligible),
                "degenerate_classes": [r["class"] for r in rows
                                       if r["degenerate_small_n"]]}
    verdict = "FAIL_NULL" if len(eligible) > len(degenerate_ci) \
        else "FAIL_NULL_DEGENERATE"
    return {"verdict": verdict, "direction": "na", "driving_classes": [],
            "n_eligible_classes": len(eligible),
            "degenerate_classes": [r["class"] for r in rows
                                   if r["degenerate_small_n"]]}


def b42_n_mut_verdict(ci_lo, ci_hi, estimable: bool = True) -> str:
    """H3 restatement under the ORIGINAL B4-2 criterion (CI_lo>0 -> PASS)."""
    if not estimable or not (np.isfinite(ci_lo) and np.isfinite(ci_hi)):
        return "INCONCLUSIVE"
    if ci_lo > 0:
        return "PASS"
    if ci_hi < 0:
        return "FAIL_OPPOSITE"
    return "FAIL_INCONCLUSIVE"


def arm_verdict(gate_axes: list[dict]) -> dict:
    """Plan 3.4 arm-level call over the arm's GATE axes only.

    ``gate_axes`` = [{"name": ..., "verdict": ...}]; any SIGNAL -> SIGNAL.
    """
    sig = [a["name"] for a in gate_axes if a["verdict"] == "SIGNAL"]
    deg = [a["name"] for a in gate_axes
           if a["verdict"] == "FAIL_NULL_DEGENERATE"]
    null = [a for a in gate_axes
            if a["verdict"] in ("FAIL_NULL", "FAIL_NULL_DEGENERATE")]
    if sig:
        overall = "SIGNAL"
    elif len(deg) == len(gate_axes):
        overall = "FAIL_NULL_DEGENERATE"
    elif len(null) == len(gate_axes):
        overall = "FAIL_NULL"
    else:
        overall = "FAIL_NULL_DEGENERATE"
    return {"arm_verdict": overall,
            "signal_axes": "+".join(sig) if sig else "none",
            "degenerate_axes": ",".join(deg) if deg else "none",
            "n_gate_axes": len(gate_axes)}


def extrapolation_level(a_verdict: str, a_direction: str,
                        b_verdict: str, b_direction: str) -> dict:
    """Plan 3.4 frozen extrapolation ladder (SHV arm only)."""
    a_sig = a_verdict == "SIGNAL"
    b_sig = b_verdict == "SIGNAL"
    b_positive = b_sig and b_direction == "positive"
    if a_sig and b_sig and b_positive:
        level, note = "L_FAMILY", "A+B 均 SIGNAL 且 B 驱动类方向为正"
    elif a_sig and not b_sig:
        level, note = "L_PARTIAL_A", "仅 A（presence 剂量侧）SIGNAL"
    elif b_sig and not a_sig:
        level, note = "L_PARTIAL_B", "仅 B（功能类谱系侧）SIGNAL"
    elif a_sig and b_sig:
        level, note = ("L_UNCLASSIFIED",
                       "A+B 均 SIGNAL 但 B 方向非 positive——冻结表未覆盖，"
                       "按原文照实并列，不擅自改判")
    elif a_verdict == "FAIL_NULL_DEGENERATE" \
            and b_verdict == "FAIL_NULL_DEGENERATE":
        level, note = "L_DEGENERATE", "两条主轴均不可估/退化"
    else:
        level, note = "L_TEM_ONLY", "SHV 两条主轴均 null"
    return {"level": level, "note": note,
            "shv_A_verdict": a_verdict, "shv_A_direction": a_direction,
            "shv_B_verdict": b_verdict, "shv_B_direction": b_direction}


def padded_identity(seq_a: str, seq_b: str) -> float:
    """Plan 3.3 similarity: right-pad both to the max length with '-', then
    identical positions / padded length (gapless, fully deterministic)."""
    a, b = str(seq_a), str(seq_b)
    n = max(len(a), len(b))
    if n == 0:
        return float("nan")
    a = a.ljust(n, "-")
    b = b.ljust(n, "-")
    return sum(1 for x, y in zip(a, b) if x == y) / n


def assign_group(seq: str, protos: dict[str, str],
                 min_identity: float = GROUP_MIN_IDENTITY) -> dict:
    """Plan 3.3: argmax prototype identity; below threshold -> ``unassigned``."""
    sims = {p: padded_identity(seq, protos[p]) for p in protos}
    best = max(sims, key=lambda p: sims[p])
    group = best if sims[best] >= min_identity else "unassigned"
    return {"group": group, "best_prototype": best,
            "best_identity": float(sims[best]),
            "identities": {p: float(v) for p, v in sims.items()}}


def self_check() -> int:
    """Pure-logic tests on synthetic inputs; no artifact reads, no associations."""
    pm = presence_margin([0.5, 0.9, 0.1, np.nan, 0.0])
    assert np.allclose(pm[:3], [0.0, 0.4, 0.4], equal_nan=True), pm
    assert np.isnan(pm[3]) and pm[4] == 0.5

    deg = axis_degeneracy([0.0] * 100 + [0.0, 0.5])
    assert deg["degenerate"], deg
    nd = axis_degeneracy(list(np.linspace(0.0, 0.5, 200)))
    assert not nd["degenerate"] and nd["iqr"] > 0, nd
    assert axis_degeneracy([])["degenerate"]

    assert classify_shv("IRT") == "IRT"
    assert classify_shv("ESBL") == "ESBL"
    assert classify_shv("broad_spectrum") == "broad_spectrum"
    assert classify_shv("AmpC") == "other" and classify_shv("") == "other"
    assert genome_class_priority([], FUNCTIONAL_PRIORITY) == "none"
    assert genome_class_priority(["broad_spectrum", "ESBL"]) == "ESBL"
    assert genome_class_priority(["ESBL", "IRT"]) == "IRT"
    assert genome_class_priority(["broad_spectrum"],
                                 FUNCTIONAL_PRIORITY) == "broad_spectrum"
    # group axis: CTX-M-1 wins over CTX-M-9 by frozen priority
    assert genome_class_priority(["CTX-M-9", "CTX-M-1"],
                                 GROUP_PRIORITY) == "CTX-M-1"
    assert genome_class_priority(["CTX-M-9", "unassigned"],
                                 GROUP_PRIORITY) == "CTX-M-9"

    assert two_sided_verdict(0.01, 0.2) == ("SIGNAL", "positive")
    assert two_sided_verdict(-0.2, -0.01) == ("SIGNAL", "negative")
    assert two_sided_verdict(-0.2, 0.2) == ("FAIL_NULL", "na")
    assert two_sided_verdict(float("nan"), float("nan")) \
        == ("FAIL_NULL_DEGENERATE", "na")

    assert b42_n_mut_verdict(0.01, 0.2) == "PASS"
    assert b42_n_mut_verdict(-0.2, -0.01) == "FAIL_OPPOSITE"
    assert b42_n_mut_verdict(-0.2, 0.2) == "FAIL_INCONCLUSIVE"

    v = arm_verdict([{"name": "A_presence_margin", "verdict": "FAIL_NULL"},
                     {"name": "B_shv_lineage_onehot", "verdict": "SIGNAL"}])
    assert v["arm_verdict"] == "SIGNAL" \
        and v["signal_axes"] == "B_shv_lineage_onehot", v
    v2 = arm_verdict([{"name": "A_presence_margin", "verdict": "SIGNAL"},
                      {"name": "B_shv_lineage_onehot", "verdict": "SIGNAL"}])
    assert v2["signal_axes"] == "A_presence_margin+B_shv_lineage_onehot", v2
    v3 = arm_verdict([{"name": "A_presence_margin", "verdict": "FAIL_NULL"}])
    assert v3["arm_verdict"] == "FAIL_NULL" and v3["n_gate_axes"] == 1, v3
    v4 = arm_verdict([{"name": "A_presence_margin",
                       "verdict": "FAIL_NULL_DEGENERATE"}])
    assert v4["arm_verdict"] == "FAIL_NULL_DEGENERATE", v4
    v5 = arm_verdict([{"name": "A_presence_margin", "verdict": "FAIL_NULL"},
                      {"name": "B_shv_lineage_onehot",
                       "verdict": "FAIL_NULL_DEGENERATE"}])
    assert v5["arm_verdict"] == "FAIL_NULL", v5

    levels = [
        (("SIGNAL", "negative", "SIGNAL", "positive"), "L_FAMILY"),
        (("SIGNAL", "negative", "FAIL_NULL", "na"), "L_PARTIAL_A"),
        (("FAIL_NULL", "na", "SIGNAL", "positive"), "L_PARTIAL_B"),
        (("FAIL_NULL", "na", "FAIL_NULL", "na"), "L_TEM_ONLY"),
        (("FAIL_NULL_DEGENERATE", "na", "FAIL_NULL_DEGENERATE", "na"),
         "L_DEGENERATE"),
        (("SIGNAL", "negative", "SIGNAL", "negative"), "L_UNCLASSIFIED"),
    ]
    for args, want in levels:
        got = extrapolation_level(*args)["level"]
        assert got == want, (args, got, want)

    rows = [{"class": "IRT", "n_genomes": 3, "ci_lo": 0.10, "ci_hi": 0.90},
            {"class": "ESBL", "n_genomes": 40, "ci_lo": 0.02, "ci_hi": 0.30},
            {"class": "other", "n_genomes": 8, "ci_lo": -0.1, "ci_hi": 0.1},
            {"class": "none", "n_genomes": 20, "ci_lo": -0.2, "ci_hi": 0.05}]
    j = joint_class_verdict(rows)
    assert j["verdict"] == "SIGNAL" and j["driving_classes"] == ["ESBL"], j
    assert j["degenerate_classes"] == ["IRT", "other"], j
    j2 = joint_class_verdict([{"class": "IRT", "n_genomes": 2,
                              "ci_lo": 0.5, "ci_hi": 0.9}])
    assert j2["verdict"] == "FAIL_NULL_DEGENERATE", j2
    j3 = joint_class_verdict([{"class": "ESBL", "n_genomes": 40,
                              "ci_lo": -0.1, "ci_hi": 0.1}])
    assert j3["verdict"] == "FAIL_NULL", j3

    # design + demeaned OLS recovers planted class contrasts
    rng = np.random.default_rng(0)
    n = 600
    cells = np.array(["c0", "c1", "c2", "c3", "c4", "c5"])[np.arange(n) % 6]
    cls = rng.choice(np.array(FUNCTIONAL_CLASSES), size=n,
                     p=[0.05, 0.08, 0.05, 0.65, 0.17])
    truth = {"IRT": 0.30, "ESBL": -0.25, "other": 0.05,
             "none": 0.0, FUNCTIONAL_BASELINE: 0.0}
    y = np.array([truth[c] for c in cls]) + rng.normal(0, 0.1, n)
    fit = class_coef_bootstrap(y, cls, cells, FUNCTIONAL_DUMMIES,
                               n_boot=300, seed=1)
    names = list(FUNCTIONAL_DUMMIES)
    got = dict(zip(names, fit["coef"]))
    assert 0.22 < got["IRT"] < 0.38, got
    assert -0.32 < got["ESBL"] < -0.18, got
    assert fit["ci_lo"][names.index("IRT")] > 0, fit
    assert fit["ci_hi"][names.index("ESBL")] < 0, fit
    x_all_zero = demean_columns(onehot_design(np.array(["IRT"] * 4),
                                             FUNCTIONAL_DUMMIES),
                                np.array(["a"] * 4))
    assert np.allclose(x_all_zero, 0.0), x_all_zero
    idx = _dose_stratified_indices(cells, np.random.default_rng(0))
    assert idx.size == n

    # group assignment: exact prototype match and threshold fallback
    protos = {"CTX-M-1": "MKTA", "CTX-M-2": "MKTB",
              "CTX-M-8": "MKTC", "CTX-M-9": "MKTD"}
    assert assign_group("MKTA", protos)["group"] == "CTX-M-1"
    assert assign_group("MKTB", protos)["best_identity"] == 1.0
    assert assign_group("MKTD", protos)["group"] == "CTX-M-9"
    far = assign_group("QQQQ", protos)
    assert far["group"] == "unassigned" and far["best_identity"] == 0.0, far
    assert abs(padded_identity("MKT", "MKTA") - 0.75) < 1e-12
    print("SELF-CHECK OK")
    return 0


# ---------------------------------------------------------------------------
# artifact-side helpers
# ---------------------------------------------------------------------------


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_DOSE = None
_LINEAGE = None


def dose_module():
    """B4-1/B4-2 executors: reuse the frozen primitives, do not re-implement."""
    global _DOSE
    if _DOSE is None:
        _DOSE = load_script("amr_rescue_dose",
                            REPO / "experiments" / "rescue_dose_response_eval.py")
    return _DOSE


def lineage_module():
    """B4b.2a catalog: reuse its AMRFinder ``classify_functional`` verbatim."""
    global _LINEAGE
    if _LINEAGE is None:
        _LINEAGE = load_script("amr_rescue_lineage",
                              REPO / "experiments" / "rescue_lineage_catalog.py")
    return _LINEAGE


def _dose_cell_demean(values, cell_ids):
    return dose_module().cell_demean(np.asarray(values, dtype=float),
                                     np.asarray(cell_ids))


def _dose_stratified_indices(cell_ids, rng):
    return dose_module().stratified_indices(np.asarray(cell_ids), rng)


def load_arm_frame(dose, arm_key: str) -> pd.DataFrame:
    """Stored B4-1 per-genome face restricted to one frozen arm, status OK."""
    for p in (PER_GENOME, INVENTORY, ALLELE_LABELS):
        if not p.is_file():
            raise FileNotFoundError(f"missing read-only input: {p}")
    frame = pd.read_csv(PER_GENOME, dtype={"genome_id": str})
    sub = frame[(frame.arm == ARMS[arm_key]["arm"])
                & (frame.status == "OK")].copy()
    if sub.empty:
        raise SystemExit(f"no stored OK rows for arm {arm_key} — fail-closed")
    sub["cell"] = sub.species.astype(str) + "|" + sub.drug.astype(str)
    sub["half_recomputed"] = sub.genome_id.map(dose.genome_half).astype(int)
    return sub.reset_index(drop=True)


def _inventory_labeled(family: str) -> tuple[pd.DataFrame, set[str], dict]:
    """Inventory rows of one family restricted to labeled alleles + stats."""
    lin = lineage_module()
    inventory = pd.read_csv(INVENTORY, dtype=str, keep_default_na=False)
    inv = inventory[(inventory.call_kind == "bla_protein")
                    & (inventory.feature_eligible.str.lower() == "true")]
    labels = pd.read_csv(ALLELE_LABELS)
    labeled = set(labels.loc[labels.gene_family == family,
                             "allele"].astype(str))
    inv = inv.assign(allele=inv.gene_symbol.map(lin.strip_bla))
    inv = inv[inv.allele.isin(labeled)]
    stats = {"n_labeled_alleles": len(labeled),
             "n_inventory_rows": int(len(inv)),
             "n_alleles_present": int(inv.allele.nunique())}
    return inv, labeled, stats


def load_shv_classes() -> tuple[dict, dict]:
    """genome_id -> frozen SHV functional class (plan 3.2)."""
    inv, labeled, stats = _inventory_labeled("SHV")
    if inv.empty:
        raise SystemExit("no labeled SHV inventory rows — fail-closed")
    names_by_allele: dict[str, set] = {}
    classes_by_allele: dict[str, str] = {}
    per_genome: dict[str, set] = {}
    for r in inv.itertuples():
        names_by_allele.setdefault(r.allele, set()).add(str(r.allele_name))
        if r.allele not in classes_by_allele:
            classes_by_allele[r.allele] = classify_shv(
                lineage_module().classify_functional(r.allele_name))
        per_genome.setdefault(str(r.genome_id), set()).add(
            classes_by_allele[r.allele])
    conflicts = {a: sorted(v) for a, v in sorted(names_by_allele.items())
                 if len(v) > 1}
    if conflicts:
        raise SystemExit(f"SHV allele_name mapping is not unique: {conflicts} "
                         "— fail-closed (lineage encoding would be ambiguous)")
    genome_class = {g: genome_class_priority(sorted(cs), FUNCTIONAL_PRIORITY)
                    for g, cs in per_genome.items()}
    extra = {**stats,
             "n_allele_name_conflicts": len(conflicts),
             "allele_classes": {a: classes_by_allele[a]
                                for a in sorted(classes_by_allele)},
             "n_genomes_with_labeled_shv": len(genome_class),
             "allele_name_class_calls": {
                 c: int((inv.allele_name.map(
                     lineage_module().classify_functional) == c).sum())
                 for c in ("IRT", "ESBL", "broad_spectrum", "other")}}
    return genome_class, extra


def load_fasta(path: Path) -> dict:
    seqs: dict[str, str] = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = ""
        elif name is not None:
            seqs[name] += line.strip()
    return seqs


def load_ctxm_classes(fasta: dict | None = None) -> tuple[dict, dict]:
    """genome_id -> frozen CTX-M group (plan 3.3; descriptive only)."""
    fasta = load_fasta(ALLELE_FASTA) if fasta is None else fasta
    missing_proto = [p for p in GROUP_PROTOTYPES if p not in fasta]
    if missing_proto:
        raise SystemExit(f"CTX-M prototypes missing from {ALLELE_FASTA}: "
                         f"{missing_proto} — fail-closed")
    protos = {p: fasta[p] for p in GROUP_PROTOTYPES}
    inv, labeled, stats = _inventory_labeled("CTX-M")
    if inv.empty:
        raise SystemExit("no labeled CTX-M inventory rows — fail-closed")
    missing_seq = sorted(set(inv.allele) - set(fasta))
    if missing_seq:
        raise SystemExit(f"labeled CTX-M alleles missing sequences: "
                         f"{missing_seq} — fail-closed")
    allele_group: dict[str, str] = {}
    allele_identity: dict[str, float] = {}
    allele_ident_map: dict[str, dict] = {}
    for a in sorted(set(inv.allele)):
        res = assign_group(fasta[a], protos)
        allele_group[a] = res["group"]
        allele_identity[a] = res["best_identity"]
        allele_ident_map[a] = res["identities"]
    per_genome: dict[str, set] = {}
    for r in inv.itertuples():
        per_genome.setdefault(str(r.genome_id), set()).add(
            allele_group[r.allele])
    genome_group = {g: genome_class_priority(sorted(cs), GROUP_PRIORITY)
                    for g, cs in per_genome.items()}
    extra = {**stats,
             "n_genomes_with_labeled_ctxm": len(genome_group),
             "group_min_identity": GROUP_MIN_IDENTITY,
             "allele_groups": {a: allele_group[a] for a in sorted(allele_group)},
             "allele_best_identity": {a: allele_identity[a]
                                      for a in sorted(allele_identity)},
             "allele_identities": {a: allele_ident_map[a]
                                   for a in sorted(allele_ident_map)},
             "unassigned_alleles": sorted(a for a, g in allele_group.items()
                                          if g == "unassigned"),
             "functional_grading": "none (all CTX-M allele_name texts are "
                                   "extended-spectrum; group axis is descriptive "
                                   "by preregistration)"}
    return genome_group, extra


def structural_gates(dose, frames: dict[str, pd.DataFrame],
                     stored: dict[str, pd.DataFrame],
                     class_maps: dict[str, dict]) -> tuple[list[dict], pd.DataFrame]:
    """Fail-closed anchors that must pass before any axis is touched."""
    checks: list[dict] = []

    def record(name, expected, actual, ok, note=""):
        checks.append({"check": name, "expected": expected, "actual": actual,
                       "pass": bool(ok), "note": note})

    # 1. B4-2 headline anchors (family 24/10, era 7/2, shv 9, tem 9, pip-tazo)
    for c in dose.check_headlines(stored):
        record(c["check"], c["expected"], c["actual"], c["pass"],
               "B4-2 headline anchor")

    expected_cells = {"shv": 9, "ctxm": 7}
    for key in ARM_KEYS:
        arm = ARMS[key]["arm"]
        delta = stored[arm]
        ok_delta = delta[(delta.model == PRIMARY_MODEL)
                         & (delta.status == "OK")]
        record(f"{key}_ok_cells_logreg", expected_cells[key],
               int(len(ok_delta)), len(ok_delta) == expected_cells[key],
               "stored delta CSV")
        cells_stored = {str(r.species) + "|" + str(r.drug): float(r.delta_auroc)
                        for r in ok_delta.itertuples()}

        prim = frames[key][frames[key].model == PRIMARY_MODEL]
        n_repro_fail = 0
        worst = 0.0
        for cell, mean_c in prim.groupby("cell").rescue_contrib.mean().items():
            ref = cells_stored.get(cell)
            if ref is None:
                record(f"{key}_cell_in_stored_delta::{cell}", "present", None,
                       False, "stored OK cell missing from per-genome face")
                n_repro_fail += 1
                continue
            diff = abs(float(mean_c) - ref)
            worst = max(worst, diff)
            if diff > REPRO_TOL:
                n_repro_fail += 1
        record(f"{key}_repro_cells", f"{len(cells_stored)} cells tol {REPRO_TOL}",
               f"{len(cells_stored) - n_repro_fail}/{len(cells_stored)} pass; "
               f"max|diff|={worst:.3e}", n_repro_fail == 0,
               "mean(rescue_contrib) == stored delta_auroc per OK cell")

        worst_c = 0.0
        for _cell, sub in prim.groupby("cell"):
            rec = dose.pairwise_delta_contributions(
                sub.y.to_numpy(dtype=int),
                sub.score_embedding.to_numpy(dtype=float),
                sub.score_presence.to_numpy(dtype=float))
            worst_c = max(worst_c, float(np.nanmax(np.abs(
                rec - sub.rescue_contrib.to_numpy(dtype=float)))))
        record(f"{key}_contrib_recompute", f"max|diff| <= {CONTRIB_TOL}",
               f"{worst_c:.3e}", worst_c <= CONTRIB_TOL,
               "pairwise_delta_contributions from stored scores == stored "
               "rescue_contrib")

        frame = frames[key]
        match = bool((frame.half.to_numpy(dtype=int)
                      == frame.half_recomputed.to_numpy(dtype=int)).all())
        record(f"{key}_half_column_consistency", "all rows",
               "exact" if match else "mismatch", match,
               "sha256(genome_id) last byte % 2 (B4-1 formula)")

        h1 = frame[frame.half_recomputed == 1]
        n_missing = int(sum(1 for g in h1.genome_id.unique()
                            if g not in class_maps[key]))
        record(f"{key}_lineage_encoding_nonempty", ">0 labeled genomes",
               f"{len(class_maps[key])} labeled; {n_missing} half1 genomes "
               f"unmapped (-> none)", len(class_maps[key]) > 0,
               "unmapped genomes are class 'none', rows are never dropped")

        h1_prim = h1[h1.model == PRIMARY_MODEL]
        record(f"{key}_half1_rows", ">0", int(len(h1_prim)), len(h1_prim) > 0,
               "confirmation surface (plan 3 / 4.2)")
        pm_nan = int(np.isnan(presence_margin(h1_prim.score_presence)).sum())
        record(f"{key}_score_presence_nan", 0, pm_nan, pm_nan == 0,
               "axis A needs the in-run presence score")

    failed = [c for c in checks if not c["pass"]]
    return checks, pd.DataFrame(failed)


def build_analysis(dose, frame: pd.DataFrame, genome_class: dict, arm_key: str,
                   model: str, half: int, n_boot: int = N_BOOT) -> dict:
    """Run the frozen estimators for one (arm, model, half) slice."""
    spec = axis_spec(arm_key)
    sub = frame[(frame.model == model)
                & (frame.half_recomputed == half)].copy()
    sub["lineage_class"] = [genome_class.get(g, "none") for g in sub.genome_id]
    sub["presence_margin"] = presence_margin(sub.score_presence)
    cells = sub.cell.to_numpy()
    y = sub.rescue_contrib.to_numpy(dtype=float)

    # H1: axis A (two-sided, plan 3.1)
    deg = axis_degeneracy(sub.presence_margin)
    fit_a = dose.slope_bootstrap(sub.presence_margin.to_numpy(dtype=float), y,
                                 cells, n_boot=n_boot, seed=BOOT_SEED)
    verdict_a, direction_a = two_sided_verdict(fit_a["ci_lo"], fit_a["ci_hi"],
                                               estimable=not deg["degenerate"])
    rho_a, p_a = dose.spearman_safe(_dose_cell_demean(sub.presence_margin, cells),
                                    _dose_cell_demean(y, cells))
    bins_a = dose.novelty_bins(sub.presence_margin.to_numpy(dtype=float), y,
                              cells, n_bins=5)
    shape_a = dose.shape_verdict(bins_a, rho_a, p_a)

    # H2 / H2': lineage one-hot (functional for SHV, group for CTX-M)
    fit_b = class_coef_bootstrap(y, sub.lineage_class.to_numpy(), cells,
                                 spec["dummies"], n_boot=n_boot, seed=BOOT_SEED)
    counts = sub.groupby("lineage_class").genome_id.nunique().to_dict()
    rows_count = sub.lineage_class.value_counts().to_dict()
    mean_rc = sub.groupby("lineage_class").rescue_contrib.mean().to_dict()
    share_pos = sub.groupby("lineage_class").rescue_contrib.apply(
        lambda s: float(np.mean(np.asarray(s, dtype=float) > 0))).to_dict()
    class_rows = []
    for i, c in enumerate(spec["dummies"]):
        class_rows.append({
            "class": c, "baseline": spec["baseline"],
            "n_genomes": int(counts.get(c, 0)),
            "n_rows": int(rows_count.get(c, 0)),
            "coef": fit_b["coef"][i], "ci_lo": fit_b["ci_lo"][i],
            "ci_hi": fit_b["ci_hi"][i],
            "class_mean_rescue": float(mean_rc.get(c, np.nan)),
            "class_share_positive_rescue": float(share_pos.get(c, np.nan)),
            "cell_coverage": "see per-cell table",
        })
    joint = joint_class_verdict(class_rows)

    # H3: mean_n_mut under the original B4-2 criterion (descriptive)
    fit_n = dose.slope_bootstrap(sub.mean_n_mut.to_numpy(dtype=float), y, cells,
                                 n_boot=n_boot, seed=BOOT_SEED)
    n_mut = sub.mean_n_mut.to_numpy(dtype=float)
    fin = np.isfinite(n_mut)
    h3 = {
        "slope": fit_n["slope"], "ci_lo": fit_n["ci_lo"], "ci_hi": fit_n["ci_hi"],
        "verdict_b42": b42_n_mut_verdict(fit_n["ci_lo"], fit_n["ci_hi"]),
        "median": float(np.nanmedian(n_mut)) if fin.any() else float("nan"),
        "share_zero": float(np.mean(n_mut[fin] == 0)) if fin.any() else float("nan"),
        "n": fit_n["n"],
    }
    deg_n = axis_degeneracy(n_mut)

    secondary = {}
    for axis in ("mean_seqdist", "mean_oov_frac"):
        f = dose.slope_bootstrap(sub[axis].to_numpy(dtype=float), y, cells,
                                 n_boot=n_boot, seed=BOOT_SEED)
        rho, p = dose.spearman_safe(_dose_cell_demean(sub[axis], cells),
                                    _dose_cell_demean(y, cells))
        secondary[axis] = {"slope": f["slope"], "ci_lo": f["ci_lo"],
                           "ci_hi": f["ci_hi"], "n": f["n"], "rho": rho, "p": p}

    return {
        "slice": {"arm_key": arm_key, "arm": ARMS[arm_key]["arm"],
                  "model": model, "half": int(half),
                  "n_rows": int(len(sub)),
                  "n_genomes": int(sub.genome_id.nunique()),
                  "n_cells": int(len(pd.unique(cells))),
                  "canonical_status": ("canonical" if model == PRIMARY_MODEL
                                       else "pending_canonical_win4070")},
        "A": {**fit_a, "verdict": verdict_a, "direction": direction_a,
              "rho": rho_a, "p": p_a, "shape": shape_a, "degeneracy": deg,
              "bins": bins_a,
              "gate_role": ARMS[arm_key]["gate_role_a"]},
        "B": {"rows": class_rows, "joint": joint,
              "n_boot_valid": fit_b["n_boot_valid"],
              "n_rows": fit_b["n_rows"], "n_cells": fit_b["n_cells"],
              "baseline": spec["baseline"], "dummies": spec["dummies"],
              "gate_role": ARMS[arm_key]["gate_role_b"],
              "axis_name": ARMS[arm_key]["lineage_name"]},
        "H3": {**h3, "degeneracy": deg_n},
        "secondary": secondary,
        "frame": sub,
    }


def per_cell_class_table(analysis: dict) -> pd.DataFrame:
    """Cell x lineage class sample sizes (plan 3.2.5 tiny-class guard)."""
    sub = analysis["frame"]
    return sub.groupby(["cell", "lineage_class"]).rescue_contrib.agg(
        n_rows="size", n_genomes="nunique", mean_rescue="mean",
        share_positive=lambda s: float(np.mean(np.asarray(s, dtype=float) > 0)),
    ).reset_index()


def baseline_stats(analysis: dict) -> dict:
    sub = analysis["frame"]
    base = analysis["B"]["baseline"]
    mask = sub.lineage_class == base
    return {"baseline": base,
            "baseline_n_genomes": int(sub.loc[mask, "genome_id"].nunique()),
            "baseline_n_rows": int(mask.sum()),
            "baseline_mean_rescue": float(
                sub.loc[mask, "rescue_contrib"].mean())
            if mask.any() else float("nan")}


def product_paths(out_dir: Path) -> dict[str, Path]:
    return {
        "fits": out_dir / f"{PREFIX}confirmation_fits.csv",
        "class_effects": out_dir / f"{PREFIX}class_effects.csv",
        "arm_verdict": out_dir / f"{PREFIX}arm_verdict.csv",
        "extrapolation": out_dir / f"{PREFIX}extrapolation.csv",
        "per_genome": out_dir / f"{PREFIX}per_genome.csv",
        "report": out_dir / f"{PREFIX}report.md",
        "deviations": out_dir / f"{PREFIX}deviations.md",
        "provenance": out_dir / f"{PREFIX}provenance.json",
    }


def check_overwrite_safety(paths: dict[str, Path]) -> list[str]:
    """New files only — never touch the B4-2/B4b.2b products or an earlier run."""
    return [str(p.relative_to(REPO)) if p.is_relative_to(REPO) else str(p)
            for p in paths.values() if p.exists()]


def fmt_num(v, digits: int = 4) -> str:
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "nan"
    return f"{float(v):+.{digits}f}"


def build_report(plan_text: str, script_sha: str, plan_sha: str,
                 checks: list[dict], analyses: dict,
                 class_stats: dict, verdicts: dict, extrap: dict,
                 per_cell: dict, date_str: str,
                 n_boot: int = N_BOOT) -> str:
    shv = analyses["shv"]
    ctxm = analyses["ctxm"]
    v_shv = verdicts["shv"]
    v_ctxm = verdicts["ctxm"]
    h1s, h2s = shv["A"], shv["B"]["joint"]
    h1c, h2c = ctxm["A"], ctxm["B"]["joint"]
    lines = [
        f"# B4b.2c SHV/CTX-M 新轴盲态预注册确认（{date_str}，m4air 本地）",
        "",
        "> 计划：`results/prereg_confirm/prereg_shv_ctxm_newaxis.md`"
        "（假设/判据/排除/数据面已冻结；脚本 sha256 在确认前一次性回填，"
        "见计划「修订记录」）。数据面 = SHV / CTX-M 两臂 × `status==OK` × "
        "`model==logreg` × `half==1`（`sha256(genome_id)%2==1`）。"
        "**cell-level 非独立（与 B/B2/B3/B4-1/B4-2 同 OK 格）、genome-level "
        "resample（与 B4-2 同 half1 面、不同轴）**。rf/xgb 未跑"
        "（`canonical=logreg`）。",
        "",
        "## 0. 冻结锚点与 fail-closed 自洽",
        "",
        f"- 计划 sha256：`{plan_sha}`",
        f"- 脚本 sha256（计划内嵌、确认前校验通过）：`{script_sha}`",
        f"- 计划文本含占位符 `PENDING_CODE_SHA256`："
        f"{'是' if 'PENDING_CODE_SHA256' in plan_text else '否（已回填实值）'}",
        "",
        "| check | expected | actual | pass | note |",
        "|---|---|---|---|---|",
    ]
    for c in checks:
        lines.append(f"| {c['check']} | {c['expected']} | {c['actual']} | "
                     f"{'PASS' if c['pass'] else 'FAIL'} | {c['note']} |")
    lines += [
        "",
        "确认面："
        + "；".join(
            f"**{ARMS[k]['label']}** half1 {analyses[k]['slice']['n_rows']} 行 / "
            f"{analyses[k]['slice']['n_genomes']} 基因组 / "
            f"{analyses[k]['slice']['n_cells']} 格" for k in ARM_KEYS)
        + "。复现锚：每臂每个 OK 格的 `mean(rescue_contrib)` 与存储 "
        "`delta_auroc` 一致（tol 1e-6），且由存储分数重算的 pairwise 贡献与"
        "存储 `rescue_contrib` 列一致（tol 1e-9）。",
        "",
        "## 1. 臂级判定（冻结措辞）",
        "",
        "### 1.1 SHV（普适门；`family_era_matched_shv`）",
        "",
        f"- **H1 主轴 A（presence_margin，双侧，primary_gate）**："
        f"**{h1s['verdict']}**，β={fmt_num(h1s['slope'])} "
        f"CI=[{fmt_num(h1s['ci_lo'])},{fmt_num(h1s['ci_hi'])}]，"
        f"方向={h1s['direction']}，n={h1s['n']}（B={n_boot}, seed={BOOT_SEED}），"
        f"Spearman ρ={h1s['rho']:+.3f}（p={h1s['p']:.3g}），形态={h1s['shape']}",
        f"- **H2 主轴 B（功能类谱系 one-hot，基线 `{FUNCTIONAL_BASELINE}`，"
        f"双侧，primary_gate）**：**{h2s['verdict']}**，方向={h2s['direction']}，"
        f"驱动类={h2s['driving_classes'] or '无'}，"
        f"合格类数={h2s['n_eligible_classes']}/4，"
        f"`degenerate_small_n` 类={h2s['degenerate_classes'] or '无'}"
        f"（阈值 n_genomes<{MIN_CLASS_GENOMES}）",
        f"- **H3 次轴（mean_n_mut，B4-2 原判据重述，不进门）**："
        f"{shv['H3']['verdict_b42']}，β={fmt_num(shv['H3']['slope'])} "
        f"CI=[{fmt_num(shv['H3']['ci_lo'])},{fmt_num(shv['H3']['ci_hi'])}]，"
        f"median={fmt_num(shv['H3']['median'])}、零值占比="
        f"{shv['H3']['share_zero']:.1%}、n={shv['H3']['n']}"
        "——旧轴对照，不改写 B4-2 判定",
        f"- **SHV 臂级总判定：{v_shv['arm_verdict']}**"
        f"（信号轴={v_shv['signal_axes']}，退化轴={v_shv['degenerate_axes']}）",
        "",
        "### 1.2 CTX-M（支撑臂；`family_era_matched`，era-matched CTX-M 折）",
        "",
        f"- **H1′ 轴 A（presence_margin，双侧，supporting_gate）**："
        f"**{h1c['verdict']}**，β={fmt_num(h1c['slope'])} "
        f"CI=[{fmt_num(h1c['ci_lo'])},{fmt_num(h1c['ci_hi'])}]，"
        f"方向={h1c['direction']}，n={h1c['n']}，"
        f"Spearman ρ={h1c['rho']:+.3f}（p={h1c['p']:.3g}），形态={h1c['shape']}",
        f"- **H2′ 轴 B′（群结构 one-hot，基线 `{GROUP_BASELINE}`）**："
        f"**{h2c['verdict']}（descriptive，预注册降级，不进 verdict）**，"
        f"方向={h2c['direction']}，类 CI 不含 0 的类={h2c['driving_classes'] or '无'}"
        "——CTX-M 全 ESBL、无功能分级，**不得读成谱系确认**",
        f"- **H3 次轴（mean_n_mut，不进门）**：{ctxm['H3']['verdict_b42']}，"
        f"β={fmt_num(ctxm['H3']['slope'])} "
        f"CI=[{fmt_num(ctxm['H3']['ci_lo'])},{fmt_num(ctxm['H3']['ci_hi'])}]，"
        f"median={fmt_num(ctxm['H3']['median'])}、零值占比="
        f"{ctxm['H3']['share_zero']:.1%}、n={ctxm['H3']['n']}",
        f"- **CTX-M 臂级判定（仅 A 轴进门）：{v_ctxm['arm_verdict']}**"
        f"（信号轴={v_ctxm['signal_axes']}）——只代表 presence 侧，"
        "不代表谱系一侧",
        "",
        "## 2. 外推等级（本计划核心输出，冻结 §3.4）",
        "",
        f"**{extrap['level']}** — {extrap['note']}。",
        "",
        f"- SHV：A={h1s['verdict']}（{h1s['direction']}）、"
        f"B={h2s['verdict']}（{h2s['direction']}）",
        f"- CTX-M（支撑，不进普适门）：A={h1c['verdict']}（{h1c['direction']}）、"
        f"B′={h2c['verdict']}（descriptive）",
        "",
        "### 2.1 SHV 功能类效应与类样本量（plan 3.2.5 强制表）",
        "",
        "| class | n_genomes | n_rows | coef | 95% CI | 不含0 | "
        "degenerate_small_n | 类内 mean rescue | 正贡献占比 |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for r in shv["B"]["rows"]:
        excl = (np.isfinite(r["ci_lo"]) and np.isfinite(r["ci_hi"])
                and (r["ci_lo"] > 0 or r["ci_hi"] < 0))
        lines.append(
            f"| {r['class']} | {r['n_genomes']} | {r['n_rows']} | "
            f"{fmt_num(r['coef'])} | [{fmt_num(r['ci_lo'])},{fmt_num(r['ci_hi'])}] | "
            f"{'是' if excl else '否'} | "
            f"{'是' if r['degenerate_small_n'] else '否'} | "
            f"{fmt_num(r['class_mean_rescue'])} | "
            f"{r['class_share_positive_rescue']:.3f} |")
    bs = class_stats["shv"]
    lines += [
        "",
        f"基线类 `{bs['baseline']}`（被 drop 的参照）："
        f"n_genomes={bs['baseline_n_genomes']}、n_rows={bs['baseline_n_rows']}、"
        f"类内 mean rescue={fmt_num(bs['baseline_mean_rescue'])}；"
        "类优先级 IRT > ESBL > other > broad_spectrum（多等位基因组取最高优先级），"
        "`none` = 无有标签 SHV 等位（含裸家族调用与无 inventory 映射）。",
        "**IRT 预注册降权声明（plan 3.2）**：IRT 在面上仅 25 条调用"
        "（SHV-52 20、SHV-240 3、SHV-49 2），n_genomes < 10 时标 "
        "`degenerate_small_n`、不计入联合否证、不得作驱动类、CI 解读降权。",
        "",
        "### 2.2 SHV 格 × 类样本量（防「一个 n=3 的类被读成主结论」）",
        "",
        "| cell | class | n_rows | n_genomes | mean_rescue | 正贡献占比 |",
        "|---|---|---|---|---|---|",
    ]
    for _, r in per_cell["shv"].iterrows():
        lines.append(f"| {r.cell} | {r.lineage_class} | {int(r.n_rows)} | "
                     f"{int(r.n_genomes)} | {fmt_num(r.mean_rescue)} | "
                     f"{r.share_positive:.3f} |")
    lines += [
        "",
        "### 2.3 CTX-M 群结构效应（descriptive，预注册降级，不进判定）",
        "",
        "| class | n_genomes | n_rows | coef | 95% CI | "
        "degenerate_small_n | 类内 mean rescue | 正贡献占比 |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in ctxm["B"]["rows"]:
        lines.append(
            f"| {r['class']} | {r['n_genomes']} | {r['n_rows']} | "
            f"{fmt_num(r['coef'])} | [{fmt_num(r['ci_lo'])},{fmt_num(r['ci_hi'])}] | "
            f"{'是' if r['degenerate_small_n'] else '否'} | "
            f"{fmt_num(r['class_mean_rescue'])} | "
            f"{r['class_share_positive_rescue']:.3f} |")
    bx = class_stats["ctxm"]
    lines += [
        "",
        f"基线类 `{bx['baseline']}`：n_genomes={bx['baseline_n_genomes']}、"
        f"n_rows={bx['baseline_n_rows']}、"
        f"类内 mean rescue={fmt_num(bx['baseline_mean_rescue'])}。"
        f"群归属规则（plan 3.3）：四原型（CTX-M-1/2/8/9）无空位相似度"
        f"≥{GROUP_MIN_IDENTITY:.2f} 取 argmax，否则 `unassigned`；"
        f"未归群等位={class_stats['ctxm'].get('unassigned_alleles') or '无'}；"
        "多等位优先级 CTX-M-1 > CTX-M-2 > CTX-M-8 > CTX-M-9 > unassigned。",
        "",
        "## 3. H1 形态描述（五分位分箱，不进门）",
        "",
        "### 3.1 SHV",
        "",
        "| bin | pm_lo | pm_hi | n | mean rescue | CI |",
        "|---|---|---|---|---|---|",
    ]
    for _, r in shv["A"]["bins"].iterrows():
        lines.append(f"| {int(r.bin)} | {r.x_lo:.4f} | {r.x_hi:.4f} | "
                     f"{int(r.n)} | {fmt_num(r.y_mean)} | "
                     f"[{fmt_num(r.y_ci_lo)},{fmt_num(r.y_ci_hi)}] |")
    lines += [
        "",
        f"形态判定（B4-1 词表）：`{shv['A']['shape']}`；presence_margin 轴退化"
        f"检查：IQR={shv['A']['degeneracy']['iqr']:.4f}、非零值占比="
        f"{shv['A']['degeneracy']['nonzero_share']:.3f}→"
        f"{'退化' if shv['A']['degeneracy']['degenerate'] else '不退化'}。",
        "",
        "### 3.2 CTX-M",
        "",
        "| bin | pm_lo | pm_hi | n | mean rescue | CI |",
        "|---|---|---|---|---|---|",
    ]
    for _, r in ctxm["A"]["bins"].iterrows():
        lines.append(f"| {int(r.bin)} | {r.x_lo:.4f} | {r.x_hi:.4f} | "
                     f"{int(r.n)} | {fmt_num(r.y_mean)} | "
                     f"[{fmt_num(r.y_ci_lo)},{fmt_num(r.y_ci_hi)}] |")
    lines += [
        "",
        f"形态判定：`{ctxm['A']['shape']}`；presence_margin 轴退化检查："
        f"IQR={ctxm['A']['degeneracy']['iqr']:.4f}、非零值占比="
        f"{ctxm['A']['degeneracy']['nonzero_share']:.3f}→"
        f"{'退化' if ctxm['A']['degeneracy']['degenerate'] else '不退化'}。",
        "",
        "## 4. 次轴（描述性，不改总判定）",
        "",
        "| arm | axis | n | β | 95% CI | Spearman ρ | p |",
        "|---|---|---|---|---|---|---|",
    ]
    for key in ARM_KEYS:
        an = analyses[key]
        for axis, s in an["secondary"].items():
            lines.append(
                f"| {ARMS[key]['label']} | {axis} | {s['n']} | "
                f"{fmt_num(s['slope'])} | [{fmt_num(s['ci_lo'])},"
                f"{fmt_num(s['ci_hi'])}] | {s['rho']:+.3f} | {s['p']:.3g} |")
    lines += ["", "## 5. 解读（计划 §6 冻结措辞）", ""]
    lines += [frozen_reading(extrap, verdicts, analyses, class_stats)]
    if h2s["degenerate_classes"]:
        lines += [
            "",
            f"降权说明：SHV 类 {h2s['degenerate_classes']} 的 CI 解读降权"
            f"（n_genomes < {MIN_CLASS_GENOMES}，`degenerate_small_n`）——"
            "禁止只报显著小类；**IRT 类必按预注册降权声明处理**。",
        ]
    lines += [
        "",
        "多重比较：计划 §3.2.3 明确不做校正（与 B4b/B4-2/B4b.2b 逐轴报告"
        "惯例一致），解读 H2 时须带此声明。",
        "",
        "## 6. 限制",
        "",
        "1. 格内基因组共享同一 train/test 结构，per-genome 观测非独立——推断用"
        "格内去均值 + 格内分层 bootstrap，不作独立样本检验；",
        "2. SHV 确认半与 B4-2 同一批 half1 基因组（同面不同轴）；CTX-M 确认半与"
        "B2/B3 cell-level 面同格——均为 resample 确认，不是新数据面；",
        "3. SHV 谱系类由 AMRFinder `allele_name` 文本解析（B4b.2a 同函数）；"
        "CTX-M 群由四原型无空位相似度归群（descriptive，不进门）；",
        "4. `presence_margin` 只依赖 in-run presence 分数（不含测试标签），"
        "但 presence 分数本身由同一冻结协议拟合；",
        "5. rf/xgb 未跑；判定以 logreg 为准（无 pending 读数需补）；",
        "6. SHV 臂物种结构（K. pneumoniae 主导）与 CTX-M 臂（全 E. coli）不同，"
        "跨家族比较须带此注记；格内去均值只吸收格级差异，不吸收物种级异质性；",
        "7. 本确认不做等位功能→表型因果、不构成跨实验独立复现、不外推为"
        "超家族普适；CTX-M 群结构不得读成谱系确认。",
        "",
        "产物 sha256 sidecar 与 provenance 见 `results/prereg_confirm/`；"
        "未做 git commit；未写 `experiments/LOG.md`（由主任务另行写入）。",
    ]
    return "\n".join(lines) + "\n"


def frozen_reading(extrap: dict, verdicts: dict, analyses: dict,
                   class_stats: dict) -> str:
    """Plan §6 frozen wording, selected by the realized extrapolation level."""
    shv, ctxm = analyses["shv"], analyses["ctxm"]
    h1s, h2s = shv["A"], shv["B"]["joint"]
    h1c, h2c = ctxm["A"], ctxm["B"]["joint"]
    level = extrap["level"]
    if level == "L_FAMILY":
        body = (f"「SHV 臂 half1 上，presence_margin 与功能类谱系 one-hot 双双检出"
                f"非零关系（A 方向 {h1s['direction']} β={fmt_num(h1s['slope'])}；"
                f"B 方向 {h2s['direction']}，驱动类 {h2s['driving_classes']}）——"
                "**cell-level 非独立、genome-level resample**；结合 B4b.2b 的 TEM "
                "结果，谱系律**升级为 bla 家族内普适**（限本文两条轴，"
                "**不**外推为超家族普适、**不**作等位功能→表型因果、"
                "**不**称跨实验独立复现）。」")
    elif level == "L_PARTIAL_A":
        body = (f"「SHV 只复现了 **presence 剂量侧**（A SIGNAL，方向 "
                f"{h1s['direction']} β={fmt_num(h1s['slope'])}；功能类谱系 one-hot "
                f"为 {h2s['verdict']}）——谱系律**部分普适**：presence 剂量侧跨家族，"
                "**谱系侧仍仅 TEM 确认**，不外推。」")
    elif level == "L_PARTIAL_B":
        body = (f"「SHV 只复现了 **功能类谱系侧**（B SIGNAL，方向 "
                f"{h2s['direction']}，驱动类 {h2s['driving_classes']}；"
                f"presence_margin 为 {h1s['verdict']}）——谱系律**部分普适**："
                "谱系侧跨家族，**presence 剂量侧仍仅 TEM 确认**，不外推。」")
    elif level == "L_TEM_ONLY":
        body = ("「SHV 两条新轴均未检出非零关系——**划界为仅 TEM**：不称复现也"
                "不称推翻，TEM 结论保持原样；外推范围收窄到 TEM（CTX-M 谱系轴因"
                "无功能分级不可作确认，故不补位）。」")
    else:
        body = ("「SHV 新轴不可估/退化——照实报告为不可解读，不称复现也不称"
                "划界；降权说明见 `shv_ctxm_newaxis_deviations.md`。」")
    return (body + "\n\n"
            f"CTX-M（第三家族支撑读数，**不进普适门**）：presence 侧 A="
            f"{h1c['verdict']}（方向 {h1c['direction']}，β={fmt_num(h1c['slope'])} "
            f"CI=[{fmt_num(h1c['ci_lo'])},{fmt_num(h1c['ci_hi'])}]）；"
            f"群结构 B′={h2c['verdict']}（**descriptive，预注册降级**，"
            f"类 CI 不含 0 的类 {h2c['driving_classes'] or '无'}）——CTX-M 无功能"
            "分级，不得读成谱系确认。\n")


def build_deviations(plan_text: str, script_sha: str, checks: list[dict],
                     analyses: dict, verdicts: dict, extrap: dict,
                     class_stats: dict, overwrite_conflicts: list[str],
                     date_str: str) -> str:
    """Plan-clause-by-clause deviation table; zero deviations still listed."""
    shv, ctxm = analyses["shv"], analyses["ctxm"]
    h1s, h2s = shv["A"], shv["B"]["joint"]
    h1c, h2c = ctxm["A"], ctxm["B"]["joint"]
    lines = [
        f"# B4b.2c SHV/CTX-M 新轴确认跑 — 偏差清单（对照冻结计划，{date_str}）",
        "",
        "计划文件：`results/prereg_confirm/prereg_shv_ctxm_newaxis.md`"
        "（假设/判据/排除/数据面落盘后未改；唯一改动 = 确认前按修订规则填入"
        "脚本 sha256）。本清单由 `experiments/rescue_shv_ctxm_newaxis_eval.py` "
        "在确认跑完成后自动生成，逐项对照；**哪怕零偏差也列出**。",
        "",
        "| # | 计划条款 | 执行实况 | 偏差 |",
        "|---|---|---|---|",
    ]
    tbl = [
        ("§头 + §5 代码 sha256 占位",
         "确认前把 `PENDING_CODE_SHA256` 替换为当轮脚本实值，并记入「修订记录」",
         f"脚本 sha256 `{script_sha}` 已内嵌于计划文本，确认前校验通过"
         f"（计划文本仍含占位符={'PENDING_CODE_SHA256' in plan_text}）",
         "无（属计划自身允许的修订①；确认跑后计划与脚本零改动）"),
        ("§2/§3 分析单元与数据面",
         "两臂 × `status==OK` × `model==logreg` × `half==1`；结局 "
         "`rescue_contrib`；协变量格内去均值",
         f"SHV {shv['slice']['n_rows']} 行 / {shv['slice']['n_cells']} 格；"
         f"CTX-M {ctxm['slice']['n_rows']} 行 / {ctxm['slice']['n_cells']} 格；"
         "`cell = species|drug` 格内去均值（复用 B4-1 原语）",
         "无"),
        ("§3.1 轴 A 估计与推断",
         "格内去均值 OLS 斜率；分层 bootstrap B=10,000、seed=42；双侧 "
         "SIGNAL/FAIL_NULL；退化规则 IQR=0 且非零占比<5%",
         f"SHV β={fmt_num(h1s['slope'])} "
         f"CI=[{fmt_num(h1s['ci_lo'])},{fmt_num(h1s['ci_hi'])}] → "
         f"{h1s['verdict']}（{h1s['direction']}）；CTX-M β={fmt_num(h1c['slope'])} "
         f"CI=[{fmt_num(h1c['ci_lo'])},{fmt_num(h1c['ci_hi'])}] → "
         f"{h1c['verdict']}（{h1c['direction']}）",
         "无"),
        ("§3.2 轴 B（SHV）编码",
         "`allele_name` 文本 + B4b.2a `classify_functional`；优先级 "
         "IRT>ESBL>other>broad_spectrum；基线 broad_spectrum；`none` = 无有标签"
         " SHV 等位；IRT 小样本预注册降权",
         f"直接 import B4b.2a 解析器；{class_stats['shv'].get('n_alleles_present')}"
         f" 个有标签 SHV 等位在面上、"
         f"{class_stats['shv'].get('n_genomes_with_labeled_shv')} 个基因组有映射；"
         "等位名冲突 0（有冲突即 fail-closed 中止）",
         "无"),
        ("§3.2 轴 B（SHV）判据",
         "one-hot 格内去均值 OLS 系数向量 + 同 bootstrap；任一类 CI 不含 0 → "
         "联合 SIGNAL；n_genomes<10 → `degenerate_small_n` 不计入否证但照实列出",
         f"合格类 {h2s['n_eligible_classes']}/4；驱动类="
         f"{h2s['driving_classes'] or '无'}；degenerate_small_n="
         f"{h2s['degenerate_classes'] or '无'}；判定={h2s['verdict']}",
         "无（`n_genomes` 取 half1 去重基因组数，`n_rows` = 格×基因组行数，"
         "两者同表输出——计划只写 n_genomes，属实现口径说明，非判据改动）"),
        ("§2.3/§3.3 轴 B′（CTX-M 群结构，预注册降级）",
         "原型相似度归群、基线 CTX-M-1、`in_verdict=False`、"
         "`gate_role=descriptive_downgraded_at_prereg`、不得写成确认轴",
         f"原型相似度法（阈值 {GROUP_MIN_IDENTITY:.2f}）；类 CI 不含 0 的类="
         f"{h2c['driving_classes'] or '无'}；`in_verdict=False`；"
         f"驱动类结论一律不给判定句",
         "无"),
        ("§2.4/§3.4 轴 A（CTX-M 支撑门）",
         "同 §3.1 判据、supporting_gate；不进普适门；方向与 SHV 相反须照实写明",
         f"CTX-M A = {h1c['verdict']}（{h1c['direction']}）；SHV A = "
         f"{h1s['verdict']}（{h1s['direction']}）；"
         + ("方向一致，无异质性" if h1c["direction"] == h1s["direction"]
            else "**方向不一致——异质性已照实写在报告 §5**"),
         "无"),
        ("§3.4 外推等级",
         "SHV A+B 决定 L_FAMILY / L_PARTIAL_A / L_PARTIAL_B / L_TEM_ONLY / "
         "L_DEGENERATE；CTX-M 不进普适门",
         f"{extrap['level']}（{extrap['note']}）",
         "无" if extrap["level"] != "L_UNCLASSIFIED"
         else "计划表空档：A+B 均 SIGNAL 但 B 方向非 positive 未被冻结表覆盖，"
              "照实并列、未擅自改判"),
        ("§4 排除规则",
         "只评 status==OK 格；NaN 轴按轴 mask；谱系编码失败归 none/unassigned；"
         "half0 不进 verdict；仅 SHV/CTX-M 两臂",
         "面 = 存储 OK 格；H1/H3/次轴 NaN 在各自 fit 内 mask；half0 未输出"
         "（`--with-half0` 未启用）；未扩臂",
         "无"),
        ("§7 动机注（非判据）",
         "SHV `allele_name` 分级计数：broad 8248、ESBL 1019、IRT 25、无分级文本 "
         "426（全 inventory 行口径）",
         f"判定执行侧的类计数取**有标签等位**行口径：SHV "
         f"{class_stats['shv'].get('allele_name_class_calls')}——差额来自 426 中"
         "含裸家族调用 `blaSHV`（711 行）与未入 `bla_variant_labels` 的行；"
         "**§7 属动机注、不进任何判据**",
         "无（§7 明确写为非判据；计数口径差已在本清单说明）"),
        ("§4.6 不改既有数字",
         "只写 `results/prereg_confirm/shv_ctxm_newaxis_*` 新文件",
         "全部产物为新建文件（B4-2 / B4b.2b 与各输入文件 sha256 未变，见 "
         "provenance）",
         "无" if not overwrite_conflicts else f"偏差：{overwrite_conflicts}"),
        ("§4.7 fail-closed",
         "headline 门 + 两臂 OK 格数（9/7）+ 每格复现锚 + 贡献列重算锚 + "
         "half 列一致 + 计划内嵌当前脚本 sha256 + 两臂 half1 非空",
         f"{sum(1 for c in checks if c['pass'])}/{len(checks)} 检查 PASS",
         "无"),
        ("§4.8 禁止事项",
         "不 git commit/push；不动 test_ci_hygiene；不 ssh 远端；rf/xgb 不跑；"
         "不得把 CTX-M 群结构写成确认轴",
         "未执行任何 git 写操作；未写 LOG.md；测试走 subprocess；本机执行未 ssh；"
         "rf/xgb 未跑；CTX-M 群结构全链标 descriptive",
         "无"),
        ("§5 产物清单",
         "confirmation_fits / class_effects / arm_verdict / extrapolation / "
         "per_genome / report / deviations / provenance（全部前缀 + sidecar）",
         "八件产物全部落盘并带 sidecar（文件名见 provenance.products）",
         "无"),
        ("§6 解读模板",
         "L_* 五套冻结措辞 + degenerate_small_n 降权 + CTX-M 支撑措辞",
         "报告 §5 按实际等级选用对应措辞，方向照实写",
         "无"),
    ]
    for i, (clause, planned, actual, dev) in enumerate(tbl, 1):
        lines.append(f"| {i} | {clause}（{planned}） | {actual} | {dev} |")
    n_dev = sum(1 for *_, d in tbl if not str(d).startswith("无"))
    lines += [
        "",
        "## 判定结果（非偏差，附此备查）",
        "",
        f"- SHV A：**{h1s['verdict']}**（{h1s['direction']}），β="
        f"{fmt_num(h1s['slope'])} CI=[{fmt_num(h1s['ci_lo'])},"
        f"{fmt_num(h1s['ci_hi'])}]",
        f"- SHV B：**{h2s['verdict']}**（{h2s['direction']}；驱动类 "
        f"{h2s['driving_classes'] or '无'}；degenerate_small_n "
        f"{h2s['degenerate_classes'] or '无'}）",
        f"- CTX-M A：**{h1c['verdict']}**（{h1c['direction']}），β="
        f"{fmt_num(h1c['slope'])} CI=[{fmt_num(h1c['ci_lo'])},"
        f"{fmt_num(h1c['ci_hi'])}]",
        f"- CTX-M B′：{h2c['verdict']}（descriptive，不进判定）",
        f"- 外推等级：**{extrap['level']}**",
        "",
        f"偏差计数：{n_dev} 条（{'零偏差' if n_dev == 0 else '见上表'}）。",
        "预注册纪律：判据/排除/数据面在揭盲后零改动；本清单自动生成后未人工改写"
        "判定文本；脚本与计划在确认跑之后不再修改。",
        "",
    ]
    return "\n".join(lines) + "\n"


def provenance_block(extra: dict, script_sha: str, plan_sha: str) -> dict:
    dose = dose_module()
    block = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "script": str(Path(__file__).resolve().relative_to(REPO)),
        "script_sha256": script_sha,
        "prereg_plan": str(PREREG_PLAN.relative_to(REPO)),
        "prereg_plan_sha256": plan_sha,
        "python": sys.version.split()[0],
        "platform": sys.platform,
        "protocol": "B4-1/B4-2 per-genome face (reused primitives); "
                    "SHV + CTX-M arms",
        "outcome": dose.__doc__.splitlines()[0] if dose.__doc__ else "",
        "delta_definition": (
            "per-genome pairwise AUROC flip contribution (B4-1); "
            "mean over cell genomes == cell delta_auroc"),
        "primary_model": PRIMARY_MODEL,
        "rf_xgb": "not run (plan 3: canonical logreg only)",
        "bootstrap": {"B": N_BOOT, "seed": BOOT_SEED,
                      "scheme": "cell-stratified resampling within species|drug"},
        "demeaning": "covariates and outcome cell-demeaned (cell = species|drug)",
        "half_split": "sha256(genome_id) last byte % 2; half1 = confirmation",
        "axes": {
            "A_presence_margin": "|score_presence - 0.5|, two-sided "
                                 "SIGNAL/FAIL_NULL; SHV primary_gate, "
                                 "CTX-M supporting_gate",
            "B_shv_lineage_one_hot": "SHV functional-class one-hot, baseline "
                                     f"{FUNCTIONAL_BASELINE}, priority "
                                     "IRT > ESBL > other > broad_spectrum",
            "B_ctxm_group_one_hot": "CTX-M group one-hot (4 prototypes, gapless "
                                    f"identity >= {GROUP_MIN_IDENTITY}), baseline "
                                    f"{GROUP_BASELINE}, descriptive only "
                                    "(downgraded at preregistration)",
            "H3_mean_n_mut": "B4-2 original axis, descriptive only",
        },
        "min_class_genomes": MIN_CLASS_GENOMES,
        "non_independence": "cell-level non-independent with B/B2/B3/B4-1/B4-2 "
                            "(same OK cells); genome-level resample on the half1 "
                            "face, new axes",
        "inputs": {},
    }
    block.update(extra)
    return block


def input_hashes() -> dict:
    paths = {
        "per_genome_scores": PER_GENOME,
        "gene_inventory": INVENTORY,
        "bla_variant_labels": ALLELE_LABELS,
        "allele_seqs": ALLELE_FASTA,
        "prereg_shv_ctxm_newaxis_plan": PREREG_PLAN,
        "dose_response_eval": REPO / "experiments" / "rescue_dose_response_eval.py",
        "rescue_lineage_catalog": REPO / "experiments" / "rescue_lineage_catalog.py",
    }
    for arm, (_split, csv, _label) in dose_module().ARMS.items():
        paths[f"delta_{arm}"] = csv
    return {k: (sha256_file(p) if p.is_file() else None) for k, p in paths.items()}


def write_sidecars(paths: list[Path]) -> None:
    dose_module().write_sidecars(paths)


def evaluate(dose, frames: dict[str, pd.DataFrame],
             class_maps: dict[str, dict],
             n_boot: int = N_BOOT) -> tuple[dict, dict, dict, dict]:
    """Run the frozen estimators for both arms and roll the frozen verdicts up."""
    analyses: dict[str, dict] = {}
    for key in ARM_KEYS:
        an = build_analysis(dose, frames[key], class_maps[key], key,
                            PRIMARY_MODEL, 1, n_boot=n_boot)
        if an["slice"]["n_rows"] == 0:
            raise SystemExit(f"empty half1 surface for arm {key} — fail-closed")
        analyses[key] = an

    verdicts: dict[str, dict] = {}
    gate_axes: dict[str, list] = {}
    for key in ARM_KEYS:
        an = analyses[key]
        axes = [{"name": "A_presence_margin", "verdict": an["A"]["verdict"]}]
        if ARMS[key]["gate_role_b"] == "primary_gate":
            axes.append({"name": ARMS[key]["lineage_name"],
                         "verdict": an["B"]["joint"]["verdict"]})
        gate_axes[key] = axes
        verdicts[key] = arm_verdict(axes)

    shv = analyses["shv"]
    extrap = extrapolation_level(shv["A"]["verdict"], shv["A"]["direction"],
                                 shv["B"]["joint"]["verdict"],
                                 shv["B"]["joint"]["direction"])
    extrap["shv_arm_verdict"] = verdicts["shv"]["arm_verdict"]
    extrap["ctxm_arm_verdict"] = verdicts["ctxm"]["arm_verdict"]
    extrap["ctxm_A_verdict"] = analyses["ctxm"]["A"]["verdict"]
    extrap["ctxm_A_direction"] = analyses["ctxm"]["A"]["direction"]
    extrap["ctxm_A_beta"] = analyses["ctxm"]["A"]["slope"]
    extrap["ctxm_A_ci_lo"] = analyses["ctxm"]["A"]["ci_lo"]
    extrap["ctxm_A_ci_hi"] = analyses["ctxm"]["A"]["ci_hi"]
    extrap["ctxm_B_descriptive_verdict"] = analyses["ctxm"]["B"]["joint"]["verdict"]
    extrap["sign_flip_vs_shv"] = bool(
        analyses["ctxm"]["A"]["direction"] != "na"
        and analyses["ctxm"]["A"]["direction"] != shv["A"]["direction"])
    extrap["gate_axes"] = {"shv": gate_axes["shv"], "ctxm": gate_axes["ctxm"]}
    class_stats = {k: baseline_stats(analyses[k]) for k in ARM_KEYS}
    per_cell = {k: per_cell_class_table(analyses[k]) for k in ARM_KEYS}
    return analyses, verdicts, extrap, {"class_stats": class_stats,
                                        "per_cell": per_cell}


def write_products(out_dir: Path, analyses: dict, verdicts: dict,
                   extrap: dict, *, plan_text: str,
                   script_sha: str, plan_sha: str, checks: list[dict],
                   class_stats: dict, per_cell: dict, date_str: str,
                   mode: str, lineage_stats: dict, overwrite_conflicts: list[str],
                   n_boot: int,
                   write_sidecar_files: bool = True) -> dict[str, Path]:
    """Write all products (shared by --mode confirm and --dry-run)."""
    paths = product_paths(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    fits_rows = []
    class_rows = []
    for key in ARM_KEYS:
        an = analyses[key]
        in_gate = any(a["name"] == "A_presence_margin"
                      for a in extrap["gate_axes"][key])
        fits_rows.append({
            "arm_key": key, "arm": ARMS[key]["arm"],
            "arm_label": ARMS[key]["label"],
            "hypothesis": "H1", "axis": "presence_margin",
            "model": an["slice"]["model"], "half": f"half{an['slice']['half']}",
            "n_rows": an["A"]["n"], "n_cells": an["slice"]["n_cells"],
            "n_genomes": an["slice"]["n_genomes"],
            "estimate": an["A"]["slope"], "ci_lo": an["A"]["ci_lo"],
            "ci_hi": an["A"]["ci_hi"], "n_boot_valid": an["A"]["n_boot_valid"],
            "spearman_rho": an["A"]["rho"], "spearman_p": an["A"]["p"],
            "shape": an["A"]["shape"],
            "axis_iqr": an["A"]["degeneracy"]["iqr"],
            "axis_nonzero_share": an["A"]["degeneracy"]["nonzero_share"],
            "verdict": an["A"]["verdict"] if in_gate else "secondary_descriptive",
            "direction": an["A"]["direction"] if in_gate else "descriptive",
            "in_verdict": bool(in_gate),
            "gate_role": an["A"]["gate_role"],
            "canonical_status": an["slice"]["canonical_status"],
        })
        for r in an["B"]["rows"]:
            lineage_gate = ARMS[key]["gate_role_b"] == "primary_gate"
            fits_rows.append({
                "arm_key": key, "arm": ARMS[key]["arm"],
                "arm_label": ARMS[key]["label"],
                "hypothesis": "H2", "axis": f"{an['B']['axis_name']}[{r['class']}]",
                "model": an["slice"]["model"], "half": f"half{an['slice']['half']}",
                "n_rows": r["n_rows"], "n_cells": an["slice"]["n_cells"],
                "n_genomes": r["n_genomes"],
                "estimate": r["coef"], "ci_lo": r["ci_lo"], "ci_hi": r["ci_hi"],
                "n_boot_valid": an["B"]["n_boot_valid"],
                "spearman_rho": float("nan"), "spearman_p": float("nan"),
                "shape": "categorical_contrast",
                "axis_iqr": float("nan"), "axis_nonzero_share": float("nan"),
                "verdict": (an["B"]["joint"]["verdict"] if lineage_gate
                            else "secondary_descriptive_downgraded"),
                "direction": (an["B"]["joint"]["direction"] if lineage_gate
                              else "descriptive"),
                "in_verdict": bool(lineage_gate),
                "gate_role": an["B"]["gate_role"],
                "canonical_status": an["slice"]["canonical_status"],
                "degenerate_small_n": r["degenerate_small_n"],
            })
            class_rows.append({"arm_key": key, "arm": ARMS[key]["arm"],
                               "model": an["slice"]["model"],
                               "half": f"half{an['slice']['half']}",
                               "in_verdict": bool(lineage_gate),
                               "gate_role": an["B"]["gate_role"], **r})
        fits_rows.append({
            "arm_key": key, "arm": ARMS[key]["arm"],
            "arm_label": ARMS[key]["label"],
            "hypothesis": "H3", "axis": "mean_n_mut",
            "model": an["slice"]["model"], "half": f"half{an['slice']['half']}",
            "n_rows": an["H3"]["n"], "n_cells": an["slice"]["n_cells"],
            "n_genomes": an["slice"]["n_genomes"],
            "estimate": an["H3"]["slope"], "ci_lo": an["H3"]["ci_lo"],
            "ci_hi": an["H3"]["ci_hi"], "n_boot_valid": n_boot,
            "spearman_rho": float("nan"), "spearman_p": float("nan"),
            "shape": "axis_degenerate_median_0"
            if an["H3"]["degeneracy"]["degenerate"] else "estimable",
            "axis_iqr": an["H3"]["degeneracy"]["iqr"],
            "axis_nonzero_share": an["H3"]["degeneracy"]["nonzero_share"],
            "verdict": an["H3"]["verdict_b42"] + "_descriptive",
            "direction": "descriptive", "in_verdict": False,
            "gate_role": "descriptive",
            "canonical_status": an["slice"]["canonical_status"],
        })
        for axis, s in an["secondary"].items():
            fits_rows.append({
                "arm_key": key, "arm": ARMS[key]["arm"],
                "arm_label": ARMS[key]["label"],
                "hypothesis": "secondary", "axis": axis,
                "model": an["slice"]["model"],
                "half": f"half{an['slice']['half']}",
                "n_rows": s["n"], "n_cells": an["slice"]["n_cells"],
                "n_genomes": an["slice"]["n_genomes"],
                "estimate": s["slope"], "ci_lo": s["ci_lo"], "ci_hi": s["ci_hi"],
                "n_boot_valid": n_boot, "spearman_rho": s["rho"],
                "spearman_p": s["p"], "shape": "descriptive",
                "axis_iqr": float("nan"), "axis_nonzero_share": float("nan"),
                "verdict": "secondary_descriptive", "direction": "descriptive",
                "in_verdict": False, "gate_role": "descriptive",
                "canonical_status": an["slice"]["canonical_status"],
            })
    fits = pd.DataFrame(fits_rows)

    arm_rows = []
    for key in ARM_KEYS:
        an = analyses[key]
        v = verdicts[key]
        arm_rows.append({
            "arm_key": key, "arm": ARMS[key]["arm"], "arm_label": ARMS[key]["label"],
            "model": PRIMARY_MODEL, "half": "half1",
            "H1_presence_margin": an["A"]["verdict"],
            "H1_direction": an["A"]["direction"],
            "H1_beta": an["A"]["slope"], "H1_ci_lo": an["A"]["ci_lo"],
            "H1_ci_hi": an["A"]["ci_hi"], "H1_n": an["A"]["n"],
            "H1_shape": an["A"]["shape"], "H1_gate_role": an["A"]["gate_role"],
            "H2_lineage": an["B"]["joint"]["verdict"],
            "H2_axis": an["B"]["axis_name"], "H2_baseline": an["B"]["baseline"],
            "H2_direction": an["B"]["joint"]["direction"],
            "H2_driving_classes": ",".join(an["B"]["joint"]["driving_classes"])
            or "none",
            "H2_degenerate_small_n": ",".join(
                an["B"]["joint"]["degenerate_classes"]) or "none",
            "H2_n_eligible_classes": an["B"]["joint"]["n_eligible_classes"],
            "H2_gate_role": an["B"]["gate_role"],
            "H3_mean_n_mut_descriptive": an["H3"]["verdict_b42"],
            "H3_beta": an["H3"]["slope"], "H3_ci_lo": an["H3"]["ci_lo"],
            "H3_ci_hi": an["H3"]["ci_hi"], "H3_median": an["H3"]["median"],
            "H3_share_zero": an["H3"]["share_zero"],
            "arm_verdict": v["arm_verdict"], "signal_axes": v["signal_axes"],
            "degenerate_axes": v["degenerate_axes"],
            "n_gate_axes": v["n_gate_axes"],
            "n_rows": an["slice"]["n_rows"], "n_genomes": an["slice"]["n_genomes"],
            "n_cells": an["slice"]["n_cells"],
            "canonical_status": "canonical", "bootstrap_B": n_boot,
            "bootstrap_seed": BOOT_SEED, "script_sha256": script_sha,
            "plan_sha256": plan_sha,
        })
    arm_df = pd.DataFrame(arm_rows)

    extrap_row = {
        "extrapolation_level": extrap["level"], "note": extrap["note"],
        "shv_A_verdict": extrap["shv_A_verdict"],
        "shv_A_direction": extrap["shv_A_direction"],
        "shv_B_verdict": extrap["shv_B_verdict"],
        "shv_B_direction": extrap["shv_B_direction"],
        "shv_arm_verdict": extrap["shv_arm_verdict"],
        "ctxm_A_verdict": extrap["ctxm_A_verdict"],
        "ctxm_A_direction": extrap["ctxm_A_direction"],
        "ctxm_A_beta": extrap["ctxm_A_beta"],
        "ctxm_A_ci_lo": extrap["ctxm_A_ci_lo"],
        "ctxm_A_ci_hi": extrap["ctxm_A_ci_hi"],
        "ctxm_B_descriptive_verdict": extrap["ctxm_B_descriptive_verdict"],
        "ctxm_arm_verdict": extrap["ctxm_arm_verdict"],
        "sign_flip_vs_shv": extrap["sign_flip_vs_shv"],
        "ctxm_lineage_axis_status": "descriptive_downgraded_at_prereg",
        "plan_sha256": plan_sha,
    }
    extrap_df = pd.DataFrame([extrap_row])

    per_genome = pd.concat([
        analyses[k]["frame"][[
            "cell", "species", "drug", "arm", "model", "genome_id",
            "half_recomputed", "y", "score_presence", "score_embedding",
            "rescue_contrib", "presence_margin", "lineage_class", "mean_n_mut",
            "mean_seqdist", "mean_oov_frac", "canonical_status"]].assign(
            arm_key=k)
        for k in ARM_KEYS], ignore_index=True)
    per_genome = per_genome.rename(columns={"half_recomputed": "half",
                                            "lineage_class": "lineage_class"})
    per_genome["plan_sha256"] = plan_sha

    report = build_report(plan_text, script_sha, plan_sha, checks, analyses,
                          class_stats, verdicts, extrap, per_cell, date_str,
                          n_boot=n_boot)
    dev = build_deviations(plan_text, script_sha, checks, analyses, verdicts,
                           extrap, class_stats, overwrite_conflicts, date_str)
    prov = provenance_block({
        "mode": mode,
        "headline_and_anchor_checks": checks,
        "n_anchor_checks": len(checks),
        "n_anchor_checks_pass": sum(1 for c in checks if c["pass"]),
        "confirmation_half": 1,
        "arms": {k: {"slice": analyses[k]["slice"],
                     "H1": analyses[k]["A"]["verdict"],
                     "H1_direction": analyses[k]["A"]["direction"],
                     "H2": analyses[k]["B"]["joint"]["verdict"],
                     "H2_gate_role": analyses[k]["B"]["gate_role"],
                     "arm_verdict": verdicts[k]["arm_verdict"]}
                 for k in ARM_KEYS},
        "lineage_encoding": lineage_stats,
        "class_sample_table": class_rows,
        "per_cell_class_table": {k: per_cell[k].to_dict(orient="records")
                                 for k in ARM_KEYS},
        "extrapolation": extrap_row,
        "H3_descriptive": {k: analyses[k]["H3"] for k in ARM_KEYS},
        "secondary_axes": {k: analyses[k]["secondary"] for k in ARM_KEYS},
        "inputs_sha256": input_hashes(),
        "products": {k: str(v.relative_to(REPO)) if v.is_relative_to(REPO)
                     else str(v) for k, v in paths.items()},
        "git_commit_actions": "none (red line: no commit/push)",
        "log_md_written": False,
    }, script_sha, plan_sha)

    fits.to_csv(paths["fits"], index=False)
    pd.DataFrame(class_rows).to_csv(paths["class_effects"], index=False)
    arm_df.to_csv(paths["arm_verdict"], index=False)
    extrap_df.to_csv(paths["extrapolation"], index=False)
    per_genome.to_csv(paths["per_genome"], index=False)
    paths["report"].write_text(report)
    paths["deviations"].write_text(dev)
    paths["provenance"].write_text(json.dumps(prov, indent=2, ensure_ascii=False)
                                   + "\n")
    if write_sidecar_files:
        write_sidecars(list(paths.values()))
    return paths


def _synthetic_face(n_genomes: int = 240, n_cells: int = 6,
                    seed: int = 0) -> pd.DataFrame:
    """In-memory synthetic per-genome face for --dry-run (no artifact reads)."""
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n_genomes):
        gid = f"syn{i:05d}"
        for c in range(n_cells):
            pres = float(rng.uniform(0.05, 0.95))
            rows.append({
                "cell": f"{'Escherichia coli' if c % 2 == 0 else 'Klebsiella pneumoniae'}"
                        f"|drug{c}",
                "species": ("Escherichia coli" if c % 2 == 0
                            else "Klebsiella pneumoniae"),
                "drug": f"drug{c}",
                "arm": "synthetic",
                "model": PRIMARY_MODEL,
                "genome_id": gid,
                "half_recomputed": 1,
                "y": int(rng.integers(0, 2)),
                "score_presence": pres,
                "score_embedding": float(min(1.0, max(0.0, pres + rng.normal(0, 0.2)))),
                "rescue_contrib": float(rng.normal(0.0, 0.2)),
                "mean_n_mut": float(rng.integers(0, 4)),
                "mean_seqdist": float(rng.uniform(0, 5)),
                "mean_oov_frac": float(rng.uniform(0, 1)),
                "canonical_status": "canonical",
                "half": 1,
            })
    return pd.DataFrame(rows)


def run_dry_run(args) -> int:
    """Exercise the whole analysis + write path on a synthetic face in a temp dir."""
    dose = dose_module()
    frame = _synthetic_face()
    frames = {k: frame.copy() for k in ARM_KEYS}
    rng = np.random.default_rng(7)
    class_maps = {}
    for key in ARM_KEYS:
        spec = axis_spec(key)
        classes = list(spec["classes"])
        weights = np.linspace(1.0, 0.2, len(classes))
        weights = weights / weights.sum()
        gids = sorted(set(frame.genome_id))
        class_maps[key] = dict(zip(gids, rng.choice(
            np.array(classes), size=len(gids), p=weights)))
    n_boot = min(args.n_boot, 200)
    analyses, verdicts, extrap, extras = evaluate(dose, frames, class_maps,
                                                  n_boot=n_boot)
    class_stats = extras["class_stats"]
    for k in ARM_KEYS:
        class_stats[k]["baseline"] = analyses[k]["B"]["baseline"]
        class_stats[k]["unassigned_alleles"] = []
        class_stats[k]["n_alleles_present"] = 0
        class_stats[k]["n_genomes_with_labeled_shv"] = 0
        class_stats[k]["n_genomes_with_labeled_ctxm"] = 0
    tmp = Path(tempfile.mkdtemp(prefix="shv_ctxm_dry_"))
    out_dir = tmp / "out"
    checks = [{"check": "dry_run_synthetic_face", "expected": "synthetic",
               "actual": "synthetic", "pass": True,
               "note": "dry-run: no real artifact read, no association reported"}]
    paths = write_products(
        out_dir, analyses, verdicts, extrap,
        plan_text="DRY-RUN (no plan read)", script_sha="DRY_RUN_SCRIPT_SHA",
        plan_sha="DRY_RUN_PLAN_SHA", checks=checks, class_stats=class_stats,
        per_cell=extras["per_cell"], date_str=str(pd.Timestamp.now().date()),
        mode="dry_run", lineage_stats={"dry_run": True},
        overwrite_conflicts=[], n_boot=n_boot)
    print(f"DRY-RUN OK extrapolation={extrap['level']} "
          f"products={len(paths)} out={paths['provenance']}")
    return 0


def run_preflight(args) -> int:
    """Structural fail-closed gates only — no axis-outcome association, no writes."""
    dose = dose_module()
    lin = lineage_module()
    print(f"[preflight] reusing primitives from {dose.__file__}", flush=True)
    print(f"[preflight] class parser from {lin.__file__}", flush=True)
    if not PER_GENOME.is_file() or not INVENTORY.is_file() or \
            not ALLELE_LABELS.is_file() or not ALLELE_FASTA.is_file():
        raise SystemExit("missing read-only input — fail-closed")
    stored = dose.load_stored_deltas()
    frames = {k: load_arm_frame(dose, k) for k in ARM_KEYS}
    class_maps = {}
    shv_map, shv_stats = load_shv_classes()
    ctxm_map, ctxm_stats = load_ctxm_classes()
    class_maps["shv"] = shv_map
    class_maps["ctxm"] = ctxm_map
    checks, failed = structural_gates(dose, frames, stored, class_maps)
    print(f"[preflight] {sum(c['pass'] for c in checks)}/{len(checks)} "
          f"structural checks PASS", flush=True)
    for c in checks:
        print(f"  - {c['check']}: {c['actual']} "
              f"({'PASS' if c['pass'] else 'FAIL'})", flush=True)
    if not failed.empty:
        print(failed.to_string(), flush=True)
        raise SystemExit("preflight FAILED — confirmation would abort (fail-closed)")
    for key in ARM_KEYS:
        h1 = frames[key][(frames[key].half_recomputed == 1)
                         & (frames[key].model == PRIMARY_MODEL)]
        print(f"[preflight] {key}: half1 logreg rows={len(h1)} "
              f"genomes={h1.genome_id.nunique()} cells={h1.cell.nunique()}",
              flush=True)
        dist = pd.Series([class_maps[key].get(g, "none")
                          for g in h1.genome_id.unique()]).value_counts().to_dict()
        print(f"[preflight] {key}: lineage class distribution (structural, "
              f"not outcome-linked): {dist}", flush=True)
    print(f"[preflight] SHV class calls: {shv_stats['allele_name_class_calls']}",
          flush=True)
    print(f"[preflight] CTX-M groups: "
          f"{pd.Series(list(ctxm_map.values())).value_counts().to_dict()}",
          flush=True)
    print("[preflight] OK — no association estimated, nothing written", flush=True)
    return 0


def run_confirm(args) -> int:
    """B4b.2c blind prereg confirmation on the frozen half1 faces."""
    dose = dose_module()
    if not PREREG_PLAN.is_file():
        raise SystemExit(f"prereg plan missing: {PREREG_PLAN} — fail-closed")
    plan_text = PREREG_PLAN.read_text()
    script_sha = sha256_file(Path(__file__).resolve())
    if script_sha not in plan_text:
        raise SystemExit(
            "prereg plan does not embed this script's sha256 — plan/code "
            "mismatch; refusing to confirm (fail-closed)")
    plan_sha = sha256_file(PREREG_PLAN)
    print(f"[confirm] plan embeds script sha256={script_sha[:16]}…", flush=True)

    paths = product_paths(OUT_DIR)
    conflicts = check_overwrite_safety(paths)
    if conflicts and not args.allow_overwrite:
        raise SystemExit(f"refusing to overwrite existing products: {conflicts}")

    stored = dose.load_stored_deltas()
    frames = {k: load_arm_frame(dose, k) for k in ARM_KEYS}
    shv_map, shv_stats = load_shv_classes()
    ctxm_map, ctxm_stats = load_ctxm_classes()
    class_maps = {"shv": shv_map, "ctxm": ctxm_map}
    checks, failed = structural_gates(dose, frames, stored, class_maps)
    if not failed.empty:
        print(failed.to_string(), flush=True)
        raise SystemExit("fail-closed gate(s) FAILED — no confirmation products "
                         "written")
    print(f"[confirm] {sum(c['pass'] for c in checks)}/{len(checks)} "
          f"fail-closed checks PASS", flush=True)

    analyses, verdicts, extrap, extras = evaluate(dose, frames, class_maps)
    class_stats = extras["class_stats"]
    for k, stats in (("shv", shv_stats), ("ctxm", ctxm_stats)):
        class_stats[k].update(stats)
        class_stats[k]["baseline"] = analyses[k]["B"]["baseline"]

    per_cell = extras["per_cell"]
    date_str = args.date or str(datetime.now().date())
    lineage_stats = {"shv": shv_stats, "ctxm": ctxm_stats}
    paths = write_products(
        OUT_DIR, analyses, verdicts, extrap, plan_text=plan_text,
        script_sha=script_sha, plan_sha=plan_sha, checks=checks,
        class_stats=class_stats, per_cell=per_cell, date_str=date_str,
        mode="confirm", lineage_stats=lineage_stats,
        overwrite_conflicts=conflicts, n_boot=N_BOOT)

    for key in ARM_KEYS:
        an = analyses[key]
        print(f"[confirm] {key}: H1={an['A']['verdict']}"
              f"({an['A']['direction']}) β={an['A']['slope']:+.4f} "
              f"CI=[{an['A']['ci_lo']:+.4f},{an['A']['ci_hi']:+.4f}] "
              f"| H2={an['B']['joint']['verdict']}"
              f"({an['B']['joint']['direction']}) "
              f"driving={an['B']['joint']['driving_classes']} "
              f"degenerate={an['B']['joint']['degenerate_classes']}",
              flush=True)
        print(f"[confirm] {key}: arm={verdicts[key]['arm_verdict']} "
              f"signal_axes={verdicts[key]['signal_axes']}", flush=True)
    print(f"[confirm] EXTRAPOLATION={extrap['level']} ({extrap['note']})",
          flush=True)
    print(f"[confirm] wrote {len(paths)} products (prefix {PREFIX}) in {OUT_DIR}",
          flush=True)
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=("confirm", "preflight", "self-check",
                                       "dry-run"), default="confirm")
    ap.add_argument("--n-boot", type=int, default=N_BOOT,
                    help="bootstrap reps (dry-run only; confirm is frozen at 10000)")
    ap.add_argument("--date", default=None, help="report date stamp (YYYY-MM-DD)")
    ap.add_argument("--allow-overwrite", action="store_true",
                    help="explicitly allow rewriting an existing product")
    ap.add_argument("--self-check", action="store_true",
                    help="run pure-logic self-check and exit")
    ap.add_argument("--dry-run", action="store_true",
                    help="full write path on a synthetic in-memory face")
    args = ap.parse_args(argv)
    if args.self_check or args.mode == "self-check":
        return self_check()
    if args.dry_run or args.mode == "dry-run":
        return run_dry_run(args)
    if args.mode == "preflight":
        return run_preflight(args)
    return run_confirm(args)


if __name__ == "__main__":
    raise SystemExit(main())