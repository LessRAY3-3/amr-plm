#!/usr/bin/env python3
"""B4b.2b: TEM new-axis blind prereg confirmation (presence_margin + lineage one-hot).

Frozen plan: ``results/prereg_confirm/prereg_tem_newaxis.md`` — hypotheses, criteria,
exclusions, data surface and the inference design are frozen there; this script is
only the executor. The confirmation run is fail-closed: it aborts (writing nothing)
unless (a) the plan exists and embeds THIS script's current sha256, (b) the B4-2
headline anchors reproduce, (c) every stored TEM OK cell reproduces its stored
``delta_auroc`` as ``mean(rescue_contrib)`` within tol 1e-6, (d) the recomputed
pairwise contributions reproduce the stored ``rescue_contrib`` column for logreg,
(e) the stored ``half`` column reproduces ``genome_half`` for every TEM row, and
(f) the half1 surface is non-empty with non-degenerate axis encodings.

Analysis (all reused from B4-1/B4-2 primitives, imported from
``experiments/rescue_dose_response_eval.py`` — no re-implementation of the
estimators): per-genome outcome ``rescue_contrib`` on ``family_era_matched_tem``
OK cells x logreg x half1; covariates cell-demeaned (cell = species|drug);
cell-stratified bootstrap B=10,000 seed=42; functional-class parse reused from
``experiments/rescue_lineage_catalog.py`` (``classify_functional``).

  H1 (axis A, two-sided)  presence_margin = |score_presence - 0.5|  (fusion_07 def)
  H2 (axis B, two-sided)  TEM lineage one-hot, baseline broad_spectrum,
                          multi-allele priority IRT > ESBL > other > broad_spectrum
  H3 (descriptive)        mean_n_mut restated on the same half1 face (not in gate)

Nothing under data/processed, results/embed_baseline, results/era_matched,
results/multi_family_holdout, results/rescue_dose_response, results/rescue_lineage
or the B4-2 files in results/prereg_confirm is written: outputs are new files
prefixed ``tem_newaxis_`` with sha256 sidecars. rf/xgb are descriptive only and
stamped ``pending_canonical_win4070``.

Pure-logic helpers are exercised by tests/test_rescue_tem_newaxis.py via
``--self-check`` (subprocess; test_ci_hygiene whitelist untouched).
``--mode preflight`` runs the structural fail-closed gates only — it prints and
writes NO association between any axis and the outcome — and is the only mode
allowed before the plan's code-hash placeholder is backfilled.

Usage (repo root):
  .venv/bin/python experiments/rescue_tem_newaxis_eval.py --self-check
  .venv/bin/python experiments/rescue_tem_newaxis_eval.py --mode preflight
  .venv/bin/python experiments/rescue_tem_newaxis_eval.py --mode confirm
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import sha256_file  # noqa: E402

PREREG_PLAN = REPO / "results/prereg_confirm/prereg_tem_newaxis.md"
PER_GENOME = REPO / "results/rescue_dose_response/per_genome_scores.csv"
INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
ALLELE_LABELS = REPO / "data/processed/bla_variant_labels.csv"
OUT_DIR = REPO / "results/prereg_confirm"
PREFIX = "tem_newaxis_"

ARM = "family_era_matched_tem"
PRIMARY_MODEL = "logreg"
MODELS = ("logreg", "rf", "xgb")
N_BOOT = 10_000
BOOT_SEED = 42
REPRO_TOL = 1e-6
CONTRIB_TOL = 1e-9
MIN_CLASS_GENOMES = 10
DEGENERATE_NONZERO_SHARE = 0.05

# frozen encoding (plan 3.2): baseline broad_spectrum, one-hot contrasts
BASELINE_CLASS = "broad_spectrum"
CLASS_DUMMIES = ("IRT", "ESBL", "other", "none")
CLASS_PRIORITY = ("IRT", "ESBL", "other", "broad_spectrum")
CLASSES_ALL = ("IRT", "ESBL", "other", "broad_spectrum", "none")

# ---------------------------------------------------------------------------
# pure-logic helpers (self-check only; no artifact reads)
# ---------------------------------------------------------------------------


def presence_margin(score_presence) -> np.ndarray:
    """Axis A (plan 2): |score_presence - 0.5|; NaN passes through as NaN."""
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


def onehot_design(classes, categories=CLASS_DUMMIES) -> np.ndarray:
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


def class_coef_bootstrap(y, classes, cell_ids, categories=CLASS_DUMMIES,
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


def classify_tem(raw_class: str) -> str:
    """Map the B4b.2a ``classify_functional`` output onto the plan 3.2 TEM table.

    IRT / ESBL / broad_spectrum pass through unchanged; every other parsed label
    (AmpC, MBL, carbapenemase, unclassified, other, empty) becomes ``other`` =
    "labeled allele that matches none of the plan's three text rules".
    """
    c = str(raw_class or "")
    if c in ("IRT", "ESBL", "broad_spectrum"):
        return c
    return "other"


def genome_class_priority(classes) -> str:
    """Plan 3.2 multi-allele rule: IRT > ESBL > other > broad_spectrum; 'none'
    when the genome carries no labeled TEM allele."""
    seen = set(classes)
    if not seen:
        return "none"
    for c in CLASS_PRIORITY:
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


def joint_class_verdict(rows: list[dict]) -> dict:
    """Plan 3.2.3-3.2.4 joint call over lineage contrasts.

    ``rows`` = per-class dicts with keys class, n_genomes, ci_lo, ci_hi.
    A class with n_genomes < MIN_CLASS_GENOMES is ``degenerate_small_n`` and does
    not count toward the "at least one" refutation; if no class is eligible the
    axis is FAIL_NULL_DEGENERATE (empty/degenerate on half1).
    """
    for r in rows:
        r["degenerate_small_n"] = bool(int(r["n_genomes"]) < MIN_CLASS_GENOMES)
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


def arm_verdict(h1: dict, h2: dict) -> dict:
    """Plan 3.3 arm-level call: either primary axis SIGNAL -> SIGNAL (A/B/A+B)."""
    sig = []
    if h1["verdict"] == "SIGNAL":
        sig.append("A_presence_margin")
    if h2["verdict"] == "SIGNAL":
        sig.append("B_tem_lineage_onehot")
    deg = []
    if h1["verdict"] == "FAIL_NULL_DEGENERATE":
        deg.append("A_presence_margin")
    if h2["verdict"] == "FAIL_NULL_DEGENERATE":
        deg.append("B_tem_lineage_onehot")
    if sig:
        overall = "SIGNAL"
    elif deg and len(deg) == 2:
        overall = "FAIL_NULL_DEGENERATE"
    elif h1["verdict"] in ("FAIL_NULL", "FAIL_NULL_DEGENERATE") \
            and h2["verdict"] in ("FAIL_NULL", "FAIL_NULL_DEGENERATE"):
        overall = "FAIL_NULL"
    else:
        overall = "FAIL_NULL_DEGENERATE"
    axes = "+".join(sig) if sig else ("none" if not deg else "none(degenerate)")
    return {"arm_verdict": overall, "signal_axes": axes,
            "degenerate_axes": ",".join(deg) if deg else "none"}


def self_check() -> int:
    """Pure-logic tests on synthetic inputs; no artifact reads, no associations."""
    pm = presence_margin([0.5, 0.9, 0.1, np.nan, 0.0])
    assert np.allclose(pm[:3], [0.0, 0.4, 0.4], equal_nan=True), pm
    assert np.isnan(pm[3]) and pm[4] == 0.5

    deg = axis_degeneracy([0.0] * 100 + [0.0, 0.5])
    assert deg["degenerate"], deg
    nd = axis_degeneracy(list(np.linspace(0.0, 0.5, 200)))
    assert not nd["degenerate"] and nd["iqr"] > 0, nd
    empty = axis_degeneracy([])
    assert empty["degenerate"] and empty["n"] == 0, empty

    assert classify_tem("IRT") == "IRT"
    assert classify_tem("ESBL") == "ESBL"
    assert classify_tem("broad_spectrum") == "broad_spectrum"
    assert classify_tem("AmpC") == "other" and classify_tem("") == "other"
    assert genome_class_priority([]) == "none"
    assert genome_class_priority(["broad_spectrum", "ESBL"]) == "ESBL"
    assert genome_class_priority(["broad_spectrum", "other"]) == "other"
    assert genome_class_priority(["ESBL", "IRT"]) == "IRT"
    assert genome_class_priority(["broad_spectrum"]) == "broad_spectrum"

    assert two_sided_verdict(0.01, 0.2) == ("SIGNAL", "positive")
    assert two_sided_verdict(-0.2, -0.01) == ("SIGNAL", "negative")
    assert two_sided_verdict(-0.2, 0.2) == ("FAIL_NULL", "na")
    assert two_sided_verdict(float("nan"), float("nan")) \
        == ("FAIL_NULL_DEGENERATE", "na")

    assert b42_n_mut_verdict(0.01, 0.2) == "PASS"
    assert b42_n_mut_verdict(-0.2, -0.01) == "FAIL_OPPOSITE"
    assert b42_n_mut_verdict(-0.2, 0.2) == "FAIL_INCONCLUSIVE"

    v = arm_verdict({"verdict": "FAIL_NULL"},
                    {"verdict": "SIGNAL", "direction": "positive"})
    assert v["arm_verdict"] == "SIGNAL" and v["signal_axes"] == "B_tem_lineage_onehot", v
    v2 = arm_verdict({"verdict": "SIGNAL"}, {"verdict": "SIGNAL"})
    assert v2["signal_axes"] == "A_presence_margin+B_tem_lineage_onehot", v2
    v3 = arm_verdict({"verdict": "FAIL_NULL"}, {"verdict": "FAIL_NULL"})
    assert v3["arm_verdict"] == "FAIL_NULL", v3
    v4 = arm_verdict({"verdict": "FAIL_NULL_DEGENERATE"}, {"verdict": "FAIL_NULL"})
    assert v4["arm_verdict"] == "FAIL_NULL" and v4["degenerate_axes"] \
        == "A_presence_margin", v4

    rows = [{"class": "IRT", "n_genomes": 40, "ci_lo": 0.02, "ci_hi": 0.30},
            {"class": "ESBL", "n_genomes": 3, "ci_lo": 0.10, "ci_hi": 0.90},
            {"class": "other", "n_genomes": 8, "ci_lo": -0.1, "ci_hi": 0.1},
            {"class": "none", "n_genomes": 20, "ci_lo": -0.2, "ci_hi": 0.05}]
    j = joint_class_verdict(rows)
    assert j["verdict"] == "SIGNAL" and j["driving_classes"] == ["IRT"], j
    assert j["degenerate_classes"] == ["ESBL", "other"], j
    j2 = joint_class_verdict([{"class": "IRT", "n_genomes": 2,
                              "ci_lo": 0.5, "ci_hi": 0.9}])
    assert j2["verdict"] == "FAIL_NULL_DEGENERATE", j2
    j3 = joint_class_verdict([{"class": "IRT", "n_genomes": 40,
                              "ci_lo": -0.1, "ci_hi": 0.1},
                             {"class": "ESBL", "n_genomes": 30,
                              "ci_lo": -0.2, "ci_hi": 0.0}])
    assert j3["verdict"] == "FAIL_NULL", j3

    # design + demeaned OLS recovers planted class contrasts
    rng = np.random.default_rng(0)
    n = 600
    cells = np.array(["c0", "c1", "c2", "c3", "c4", "c5"])[np.arange(n) % 6]
    cls = rng.choice(np.array(CLASSES_ALL), size=n,
                     p=[0.08, 0.07, 0.05, 0.65, 0.15])
    truth = {"IRT": 0.30, "ESBL": -0.25, "other": 0.05,
             "none": 0.0, BASELINE_CLASS: 0.0}
    y = np.array([truth[c] for c in cls]) + rng.normal(0, 0.1, n)
    fit = class_coef_bootstrap(y, cls, cells, n_boot=300, seed=1)
    names = list(CLASS_DUMMIES)
    got = dict(zip(names, fit["coef"]))
    assert got["IRT"] > 0.22 and got["IRT"] < 0.38, got
    assert got["ESBL"] < -0.18 and got["ESBL"] > -0.32, got
    assert fit["ci_lo"][names.index("IRT")] > 0, fit
    assert fit["ci_hi"][names.index("ESBL")] < 0, fit
    assert fit["ci_lo"][names.index("none")] < 0 < fit["ci_hi"][names.index("none")], fit
    # a class that is alone in its cells carries no within-cell contrast signal:
    # demeaning keeps the fit finite (rank-deficient columns handled by lstsq)
    x_all_zero = demean_columns(onehot_design(np.array(["IRT"] * 4)),
                                np.array(["a"] * 4))
    assert np.allclose(x_all_zero, 0.0), x_all_zero

    # stratified resampling preserves cell sizes
    idx = _dose_stratified_indices(cells, np.random.default_rng(0))
    assert idx.size == n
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


def load_tem_frame(dose) -> pd.DataFrame:
    """Stored B4-1 per-genome face restricted to the frozen TEM arm, status OK."""
    for p in (PER_GENOME, INVENTORY, ALLELE_LABELS):
        if not p.is_file():
            raise FileNotFoundError(f"missing read-only input: {p}")
    frame = pd.read_csv(PER_GENOME, dtype={"genome_id": str})
    tem = frame[(frame.arm == ARM) & (frame.status == "OK")
                & (frame.model.isin(MODELS))].copy()
    if tem.empty:
        raise SystemExit(f"no stored OK rows for arm {ARM} — fail-closed")
    tem["cell"] = tem.species.astype(str) + "|" + tem.drug.astype(str)
    tem["half_recomputed"] = tem.genome_id.map(dose.genome_half).astype(int)
    return tem.reset_index(drop=True)


def load_tem_lineage_classes() -> tuple[dict, dict]:
    """genome_id -> frozen TEM lineage class, plus provenance stats.

    Same inventory filter and class parser as B4b.2a (call_kind==bla_protein,
    feature_eligible, strip ``bla`` prefix, classify_functional on the AMRFinder
    allele_name), restricted to labeled TEM alleles (bla_variant_labels
    gene_family == TEM), then collapsed per genome by the frozen priority.
    """
    lin = lineage_module()
    strip_bla = lin.strip_bla
    classify = lin.classify_functional
    inventory = pd.read_csv(INVENTORY, dtype=str, keep_default_na=False)
    inv = inventory[(inventory.call_kind == "bla_protein")
                    & (inventory.feature_eligible.str.lower() == "true")]
    labels = pd.read_csv(ALLELE_LABELS)
    tem_labeled = set(labels.loc[labels.gene_family == "TEM", "allele"].astype(str))

    names_by_allele: dict[str, set] = {}
    classes_by_allele: dict[str, str] = {}
    per_genome: dict[str, set] = {}
    n_rows = 0
    for r in inv.itertuples():
        allele = strip_bla(r.gene_symbol)
        if allele not in tem_labeled:
            continue
        n_rows += 1
        nm = str(r.allele_name)
        names_by_allele.setdefault(allele, set()).add(nm)
        if allele not in classes_by_allele:
            classes_by_allele[allele] = classify_tem(classify(nm))
        per_genome.setdefault(str(r.genome_id), set()).add(
            classes_by_allele[allele])

    # an allele whose AMRFinder allele_name is not unique would make the frozen
    # class ambiguous -> fail closed (and record every ambiguous case first)
    conflicts = {a: sorted(v) for a, v in sorted(names_by_allele.items())
                 if len(v) > 1}
    genome_class = {g: genome_class_priority(sorted(cs))
                    for g, cs in per_genome.items()}
    extra = {"n_tem_labeled_inventory_rows": int(n_rows),
             "n_alleles": len(classes_by_allele),
             "n_allele_name_conflicts": len(conflicts),
             "allele_name_conflicts": dict(list(conflicts.items())[:20]),
             "allele_classes": {a: classes_by_allele[a]
                                for a in sorted(classes_by_allele)},
             "n_genomes_with_labeled_tem": len(genome_class)}
    if conflicts:
        raise SystemExit(f"TEM allele_name mapping is not unique: {conflicts} "
                         "— fail-closed (lineage encoding would be ambiguous)")
    return genome_class, extra


def structural_gates(dose, tem: pd.DataFrame, stored: dict[str, pd.DataFrame],
                     genome_class: dict) -> tuple[list[dict], pd.DataFrame]:
    """Fail-closed anchors that must pass before any axis is touched."""
    checks: list[dict] = []

    def record(name, expected, actual, ok, note=""):
        checks.append({"check": name, "expected": expected, "actual": actual,
                       "pass": bool(ok), "note": note})

    # 1. B4-2 headline anchors (family 24/10, era 7/2, shv 9, tem 9, pip-tazo)
    for c in dose.check_headlines(stored):
        record(c["check"], c["expected"], c["actual"], c["pass"],
               "B4-2 headline anchor")

    # 2. TEM OK-cell count (logreg) + per-cell mean(rescue_contrib) == stored delta
    tem_delta = stored[ARM]
    ok_delta = tem_delta[(tem_delta.model == PRIMARY_MODEL)
                         & (tem_delta.status == "OK")]
    record("tem_ok_cells_logreg", 9, int(len(ok_delta)), len(ok_delta) == 9,
           "stored delta CSV")
    cells_stored = {str(r.species) + "|" + str(r.drug): float(r.delta_auroc)
                   for r in ok_delta.itertuples()}

    prim = tem[tem.model == PRIMARY_MODEL]
    stored_delta = prim.groupby("cell").rescue_contrib.mean()
    n_repro_fail = 0
    worst = 0.0
    for cell, mean_c in stored_delta.items():
        ref = cells_stored.get(cell)
        if ref is None:
            record(f"cell_in_stored_delta::{cell}", "present", None, False,
                   "stored TEM OK cell missing from per-genome face")
            n_repro_fail += 1
            continue
        diff = abs(float(mean_c) - ref)
        worst = max(worst, diff)
        if diff > REPRO_TOL:
            n_repro_fail += 1
    record("tem_repro_cells", f"{len(cells_stored)} cells tol {REPRO_TOL}",
           f"{len(cells_stored) - n_repro_fail}/{len(cells_stored)} pass; "
           f"max|diff|={worst:.3e}", n_repro_fail == 0,
           "mean(rescue_contrib) == stored delta_auroc per OK cell")

    # 3. recomputed pairwise contributions reproduce the stored column (logreg)
    worst_c = 0.0
    for cell, sub in prim.groupby("cell"):
        rec = dose.pairwise_delta_contributions(
            sub.y.to_numpy(dtype=int),
            sub.score_embedding.to_numpy(dtype=float),
            sub.score_presence.to_numpy(dtype=float))
        worst_c = max(worst_c, float(np.nanmax(np.abs(
            rec - sub.rescue_contrib.to_numpy(dtype=float)))))
    record("tem_contrib_recompute", f"max|diff| <= {CONTRIB_TOL}",
           f"{worst_c:.3e}", worst_c <= CONTRIB_TOL,
           "pairwise_delta_contributions from stored scores == stored rescue_contrib")

    # 4. stored half column == recomputed genome_half for every TEM row
    match = bool((tem.half.to_numpy(dtype=int)
                  == tem.half_recomputed.to_numpy(dtype=int)).all())
    record("half_column_consistency", "all rows", "exact" if match else "mismatch",
           match, "sha256(genome_id) last byte % 2 (B4-1 formula)")

    # 5. frozen lineage encoding covers the face (unmapped -> none, never dropped)
    h1 = tem[tem.half_recomputed == 1]
    n_missing_mapping = int(sum(1 for g in h1.genome_id.unique()
                                if g not in genome_class))
    record("lineage_encoding_nonempty", ">0 labeled-TEM genomes",
           f"{len(genome_class)} labeled; {n_missing_mapping} half1 genomes unmapped"
           " (-> none)", len(genome_class) > 0,
           "unmapped genomes are class 'none', rows are never dropped (plan 4.3)")

    # 6. half1 surface non-empty, presence scores present for the canonical model
    h1_prim = h1[h1.model == PRIMARY_MODEL]
    record("half1_rows", ">0", int(len(h1_prim)), len(h1_prim) > 0,
           "confirmation surface (plan 3 / 4.2)")
    pm_nan = int(np.isnan(presence_margin(h1_prim.score_presence)).sum())
    record("score_presence_nan", 0, pm_nan, pm_nan == 0,
           "axis A needs the in-run presence score")

    failed = [c for c in checks if not c["pass"]]
    return checks, pd.DataFrame(failed)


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
        "protocol": "B4-1/B4-2 per-genome face (reused primitives), TEM arm only",
        "outcome": dose.__doc__.splitlines()[0] if dose.__doc__ else "",
        "delta_definition": (
            "per-genome pairwise AUROC flip contribution (B4-1); "
            "mean over cell genomes == cell delta_auroc"),
        "primary_model": PRIMARY_MODEL,
        "rf_xgb_canonical_status": "pending_canonical_win4070",
        "bootstrap": {"B": N_BOOT, "seed": BOOT_SEED,
                      "scheme": "cell-stratified resampling within species|drug"},
        "demeaning": "covariates and outcome cell-demeaned (cell = species|drug)",
        "half_split": "sha256(genome_id) last byte % 2; half1 = confirmation",
        "axes": {
            "H1_presence_margin": "|score_presence - 0.5| (in-run presence score, "
                                  "fusion_07_three_way_routing definition), "
                                  "two-sided SIGNAL/FAIL_NULL",
            "H2_tem_lineage_one_hot": "TEM functional-class one-hot, baseline "
                                      f"{BASELINE_CLASS}, priority "
                                      "IRT > ESBL > other > broad_spectrum, "
                                      "none = no labeled TEM allele",
            "H3_mean_n_mut": "B4-2 original axis, descriptive only",
        },
        "min_class_genomes": MIN_CLASS_GENOMES,
        "non_independence": "cell-level non-independent with B/B2/B3/B4-2 "
                            "(same OK cells); genome-level resample on the same "
                            "half1 face as B4-2, different axes",
        "inputs": {},
    }
    block.update(extra)
    return block


def input_hashes() -> dict:
    paths = {
        "per_genome_scores": PER_GENOME,
        "gene_inventory": INVENTORY,
        "bla_variant_labels": ALLELE_LABELS,
        "prereg_tem_newaxis_plan": PREREG_PLAN,
        "dose_response_eval": REPO / "experiments" / "rescue_dose_response_eval.py",
        "rescue_lineage_catalog": REPO / "experiments" / "rescue_lineage_catalog.py",
    }
    for arm, (_split, csv, _label) in dose_module().ARMS.items():
        paths[f"delta_{arm}"] = csv
    return {k: (sha256_file(p) if p.is_file() else None) for k, p in paths.items()}


def write_sidecars(paths: list[Path]) -> None:
    dose = dose_module()
    dose.write_sidecars(paths)


def build_analysis(dose, tem: pd.DataFrame, genome_class: dict,
                   model: str, half: int) -> dict:
    """Run the frozen estimators for one (model, half) slice.

    Returns axis A fit, axis B class rows, H3 restatement, descriptive extras.
    """
    sub = tem[(tem.model == model) & (tem.half_recomputed == half)].copy()
    sub["lin_class"] = [genome_class.get(g, "none") for g in sub.genome_id]
    sub["presence_margin"] = presence_margin(sub.score_presence)
    cells = sub.cell.to_numpy()
    y = sub.rescue_contrib.to_numpy(dtype=float)

    # H1: axis A (two-sided, plan 3.1)
    deg = axis_degeneracy(sub.presence_margin)
    fit_a = dose.slope_bootstrap(sub.presence_margin.to_numpy(dtype=float), y,
                                 cells, n_boot=N_BOOT, seed=BOOT_SEED)
    verdict_a, direction_a = two_sided_verdict(fit_a["ci_lo"], fit_a["ci_hi"],
                                               estimable=not deg["degenerate"])
    rho_a, p_a = dose.spearman_safe(_dose_cell_demean(sub.presence_margin, cells),
                                    _dose_cell_demean(y, cells))
    bins_a = dose.novelty_bins(sub.presence_margin.to_numpy(dtype=float), y,
                              cells, n_bins=5)
    shape_a = dose.shape_verdict(bins_a, rho_a, p_a)

    # H2: axis B (one-hot contrasts, plan 3.2)
    fit_b = class_coef_bootstrap(y, sub.lin_class.to_numpy(), cells,
                                 n_boot=N_BOOT, seed=BOOT_SEED)
    counts = sub.groupby("lin_class").genome_id.nunique().to_dict()
    rows_count = sub.lin_class.value_counts().to_dict()
    mean_rc = sub.groupby("lin_class").rescue_contrib.mean().to_dict()
    share_pos = sub.groupby("lin_class").rescue_contrib.apply(
        lambda s: float(np.mean(np.asarray(s, dtype=float) > 0))).to_dict()
    class_rows = []
    for i, c in enumerate(CLASS_DUMMIES):
        class_rows.append({
            "class": c, "baseline": BASELINE_CLASS,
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
                                 n_boot=N_BOOT, seed=BOOT_SEED)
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

    # descriptive secondary axes
    secondary = {}
    for axis in ("mean_seqdist", "mean_oov_frac"):
        f = dose.slope_bootstrap(sub[axis].to_numpy(dtype=float), y, cells,
                                 n_boot=N_BOOT, seed=BOOT_SEED)
        rho, p = dose.spearman_safe(_dose_cell_demean(sub[axis], cells),
                                    _dose_cell_demean(y, cells))
        secondary[axis] = {"slope": f["slope"], "ci_lo": f["ci_lo"],
                           "ci_hi": f["ci_hi"], "n": f["n"], "rho": rho, "p": p}

    return {
        "slice": {"model": model, "half": int(half),
                  "n_rows": int(len(sub)),
                  "n_cells": int(len(pd.unique(cells))),
                  "canonical_status": ("canonical" if model == PRIMARY_MODEL
                                       else "pending_canonical_win4070")},
        "A": {**fit_a, "verdict": verdict_a, "direction": direction_a,
              "rho": rho_a, "p": p_a, "shape": shape_a, "degeneracy": deg,
              "bins": bins_a},
        "B": {"rows": class_rows, "joint": joint,
              "n_boot_valid": fit_b["n_boot_valid"],
              "n_rows": fit_b["n_rows"], "n_cells": fit_b["n_cells"]},
        "H3": {**h3, "degeneracy": deg_n},
        "secondary": secondary,
        "frame": sub,
    }


def per_cell_class_table(dose, analysis: dict) -> pd.DataFrame:
    """Cell x lineage class sample sizes (plan 3.2.5 guard against tiny classes)."""
    sub = analysis["frame"]
    g = sub.groupby(["cell", "lin_class"]).rescue_contrib.agg(
        n_rows="size", n_genomes="nunique", mean_rescue="mean",
        share_positive=lambda s: float(np.mean(np.asarray(s, dtype=float) > 0)),
    ).reset_index()
    return g


def product_paths() -> dict[str, Path]:
    return {
        "fits": OUT_DIR / f"{PREFIX}confirmation_fits.csv",
        "class_effects": OUT_DIR / f"{PREFIX}class_effects.csv",
        "arm_verdict": OUT_DIR / f"{PREFIX}arm_verdict.csv",
        "per_genome": OUT_DIR / f"{PREFIX}per_genome.csv",
        "report": OUT_DIR / f"{PREFIX}report.md",
        "deviations": OUT_DIR / f"{PREFIX}deviations.md",
        "provenance": OUT_DIR / f"{PREFIX}provenance.json",
    }


def check_overwrite_safety(paths: dict[str, Path]) -> list[str]:
    """New files only — never touch the B4-2 products or an earlier tem_newaxis run."""
    return [str(p.relative_to(REPO)) for p in paths.values() if p.exists()]


def fmt_num(v, digits: int = 4) -> str:
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "nan"
    return f"{float(v):+.{digits}f}"


def build_report(plan_text: str, script_sha: str, plan_sha: str,
                 checks: list[dict], analyses: dict, lineage_stats: dict,
                 h1c: dict, h2c: dict, arm: dict, per_cell: pd.DataFrame,
                 n_half1_genomes: int) -> str:
    prim = analyses["canonical"]
    lines = [
        "# B4b.2b TEM 新轴盲态预注册确认（2026-11-04，m4air 本地）",
        "",
        "> 计划：`results/prereg_confirm/prereg_tem_newaxis.md`"
        "（假设/判据/排除/数据面已冻结；脚本 sha256 在确认前一次性回填，"
        "见计划「修订记录」）。数据面 = `family_era_matched_tem` × `status==OK` ×"
        " `model==logreg` × `half==1`（`sha256(genome_id)%2==1`）。"
        "**cell-level 非独立（与 B/B2/B3/B4-2 同 OK 格）、genome-level resample"
        "（与 B4-2 同 half1 面、不同轴）**。rf/xgb 仅描述，"
        "`canonical_status=pending_canonical_win4070`。",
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
        f"确认半（half1）logreg 行数 {prim['slice']['n_rows']}、"
        f"基因组 {n_half1_genomes} 个、格 {prim['slice']['n_cells']} 个；"
        "复现锚：每个 TEM OK 格的 `mean(rescue_contrib)` 与存储 `delta_auroc`"
        "一致（tol 1e-6），且由存储分数重算的 pairwise 贡献与存储 "
        "`rescue_contrib` 列一致（tol 1e-9）。",
        "",
        "## 1. 臂级判定（冻结措辞）",
        "",
        f"- **H1 主轴 A（presence_margin，双侧）**："
        f"**{h1c['verdict']}**，β={fmt_num(h1c['slope'])} "
        f"CI=[{fmt_num(h1c['ci_lo'])},{fmt_num(h1c['ci_hi'])}]，"
        f"方向={h1c['direction']}，n={h1c['n']}（B={N_BOOT}, seed={BOOT_SEED}），"
        f"Spearman ρ={h1c['rho']:+.3f}（p={h1c['p']:.3g}），形态={h1c['shape']}",
        f"- **H2 主轴 B（谱系 one-hot，基线 broad_spectrum，双侧）**："
        f"**{h2c['verdict']}**，方向={h2c['direction']}，"
        f"驱动类={h2c['driving_classes'] or '无'}，"
        f"合格类数={h2c['n_eligible_classes']}/4，"
        f"`degenerate_small_n` 类={h2c['degenerate_classes'] or '无'}"
        f"（阈值 n_genomes<{MIN_CLASS_GENOMES}）",
        f"- **H3 次轴（mean_n_mut，B4-2 原判据重述，不进门）**："
        f"{h1c['h3']['verdict_b42']}，β={fmt_num(h1c['h3']['slope'])} "
        f"CI=[{fmt_num(h1c['h3']['ci_lo'])},{fmt_num(h1c['h3']['ci_hi'])}]，"
        f"median={fmt_num(h1c['h3']['median'])}、零值占比="
        f"{h1c['h3']['share_zero']:.1%}、n={h1c['h3']['n']}——"
        "轴退化事实与 B4-2 记录一致，本条仅对照",
        f"- **臂级总判定：{arm['arm_verdict']}**（信号轴={arm['signal_axes']}，"
        f"退化轴={arm['degenerate_axes']}）",
        "",
        "## 2. H2 类效应与类样本量（plan 3.2.5 强制表）",
        "",
        "| class | n_genomes | n_rows | coef | 95% CI | 不含0 | degenerate_small_n |"
        " 类内 mean rescue | 正贡献占比 |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for r in prim["B"]["rows"]:
        excl = (np.isfinite(r["ci_lo"]) and np.isfinite(r["ci_hi"])
                and (r["ci_lo"] > 0 or r["ci_hi"] < 0))
        lines.append(
            f"| {r['class']} | {r['n_genomes']} | {r['n_rows']} | "
            f"{fmt_num(r['coef'])} | [{fmt_num(r['ci_lo'])},{fmt_num(r['ci_hi'])}] | "
            f"{'是' if excl else '否'} | "
            f"{'是' if r['degenerate_small_n'] else '否'} | "
            f"{fmt_num(r['class_mean_rescue'])} | "
            f"{r['class_share_positive_rescue']:.3f} |")
    lines += [
        "",
        f"基线类 `{BASELINE_CLASS}`（被 drop 的参照）："
        f"n_genomes={lineage_stats['baseline_n_genomes']}、"
        f"n_rows={lineage_stats['baseline_n_rows']}、类内 mean rescue="
        f"{fmt_num(lineage_stats['baseline_mean_rescue'])}；"
        f"类优先级 IRT > ESBL > other > broad_spectrum（多等位基因组取最高优先级），"
        f"`none` = 无有标签 TEM 等位（含无 inventory 映射）。",
        "",
        "### 2.1 格 × 类样本量（防「一个 n=3 的类被读成主结论」）",
        "",
        "| cell | class | n_rows | n_genomes | mean_rescue | 正贡献占比 |",
        "|---|---|---|---|---|---|",
    ]
    for _, r in per_cell.iterrows():
        lines.append(f"| {r.cell} | {r.lin_class} | {int(r.n_rows)} | "
                     f"{int(r.n_genomes)} | {fmt_num(r.mean_rescue)} | "
                     f"{r.share_positive:.3f} |")

    lines += [
        "",
        "## 3. H1 形态描述（五分位分箱，不进门）",
        "",
        "| bin | pm_lo | pm_hi | n | mean rescue | CI |",
        "|---|---|---|---|---|---|",
    ]
    for _, r in prim["A"]["bins"].iterrows():
        lines.append(f"| {int(r.bin)} | {r.x_lo:.4f} | {r.x_hi:.4f} | "
                     f"{int(r.n)} | {fmt_num(r.y_mean)} | "
                     f"[{fmt_num(r.y_ci_lo)},{fmt_num(r.y_ci_hi)}] |")
    lines += [
        "",
        f"形态判定（B4-1 词表）：`{prim['A']['shape']}`；"
        f"presence_margin 轴退化检查：IQR={prim['A']['degeneracy']['iqr']:.4f}、"
        f"非零值占比={prim['A']['degeneracy']['nonzero_share']:.3f}→"
        f"{'退化' if prim['A']['degeneracy']['degenerate'] else '不退化'}。",
        "",
        "## 4. 次轴与次模型（描述性，不改总判定）",
        "",
        "| model | half | n_rows | A β [CI] | A verdict | B joint verdict |"
        " B 驱动类 | seqdist β [CI] | oov β [CI] |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for key, an in analyses.items():
        if key == "canonical":
            continue
        sec = an["secondary"]
        lines.append(
            f"| {an['slice']['model']} | half{an['slice']['half']} | "
            f"{an['slice']['n_rows']} | {fmt_num(an['A']['slope'])} "
            f"[{fmt_num(an['A']['ci_lo'])},{fmt_num(an['A']['ci_hi'])}] | "
            f"{an['A']['verdict']} | {an['B']['joint']['verdict']} | "
            f"{','.join(an['B']['joint']['driving_classes']) or '无'} | "
            f"{fmt_num(sec['mean_seqdist']['slope'])} "
            f"[{fmt_num(sec['mean_seqdist']['ci_lo'])},"
            f"{fmt_num(sec['mean_seqdist']['ci_hi'])}] | "
            f"{fmt_num(sec['mean_oov_frac']['slope'])} "
            f"[{fmt_num(sec['mean_oov_frac']['ci_lo'])},"
            f"{fmt_num(sec['mean_oov_frac']['ci_hi'])}] |")
    lines += [
        "",
        "canonical 模型（logreg）的 mean_seqdist / mean_oov_frac：",
        f"- mean_seqdist：β={fmt_num(prim['secondary']['mean_seqdist']['slope'])} "
        f"[{fmt_num(prim['secondary']['mean_seqdist']['ci_lo'])},"
        f"{fmt_num(prim['secondary']['mean_seqdist']['ci_hi'])}]，"
        f"ρ={prim['secondary']['mean_seqdist']['rho']:+.3f}、n="
        f"{prim['secondary']['mean_seqdist']['n']}",
        f"- mean_oov_frac：β={fmt_num(prim['secondary']['mean_oov_frac']['slope'])} "
        f"[{fmt_num(prim['secondary']['mean_oov_frac']['ci_lo'])},"
        f"{fmt_num(prim['secondary']['mean_oov_frac']['ci_hi'])}]，"
        f"ρ={prim['secondary']['mean_oov_frac']['rho']:+.3f}、n="
        f"{prim['secondary']['mean_oov_frac']['n']}",
        "",
        "## 5. 解读（计划 §6 冻结措辞）",
        "",
    ]
    if arm["arm_verdict"] == "SIGNAL":
        dirs = []
        if h1c["verdict"] == "SIGNAL":
            dirs.append(f"轴 A（presence_margin，方向 {h1c['direction']}）")
        if h2c["verdict"] == "SIGNAL":
            dirs.append(f"轴 B（谱系 one-hot，方向 {h2c['direction']}，"
                        f"驱动类 {h2c['driving_classes']}）")
        lines += [
            f"「TEM 臂 half1 上，替代轴对救援贡献存在非零剂量关系"
            f"（轴 = {'、'.join(dirs)}）——**cell-level 非独立、genome-level "
            f"resample（与 B4-2 同面、不同轴）**；n_mut 退化问题下该信号支持"
            f"『换轴后剂量-反应可检出』，**不**外推为跨实验独立复现，"
            f"**不**改写 B4-2 的 n_mut 主判定。」",
        ]
    elif arm["arm_verdict"] == "FAIL_NULL":
        lines += [
            "「presence_margin 与谱系 one-hot 在 TEM half1 上均未检出非零关系——"
            "报告为无信号，不称复现也不称推翻；n_mut 退化仍成立，"
            "TEM 臂新颖度-救援关系整体存疑。」",
        ]
    else:
        lines += [
            "「两条主轴在 TEM half1 上不可估/退化（FAIL_NULL_DEGENERATE）——"
            "照实报告为不可解读，不称复现也不称推翻；总判定降权说明见 "
            "`tem_newaxis_deviations.md`。」",
        ]
    if h2c["degenerate_classes"]:
        lines += [
            "",
            f"降权说明：类 {h2c['degenerate_classes']} 的 CI 解读降权"
            f"（n_genomes < {MIN_CLASS_GENOMES}，`degenerate_small_n`）——"
            "禁止只报显著小类。",
        ]
    lines += [
        "",
        "多重比较：计划 §3.2.3 明确不做校正（与 B4b/B4-2 逐轴报告惯例一致），"
        "解读 H2 时须带此声明。",
        "",
        "## 6. 限制",
        "",
        "1. 格内基因组共享同一 train/test 结构，per-genome 观测非独立——推断用"
        "格内去均值 + 格内分层 bootstrap，不作独立样本检验；",
        "2. 确认半与 B4-2 同一批 half1 基因组（同面不同轴），属 resample 确认，"
        "不是新数据面；",
        "3. 谱系类由 AMRFinder `allele_name` 文本解析（B4b.2a 同函数），"
        "`other` 吸收所有非 IRT/ESBL/broad 解析结果；",
        "4. `presence_margin` 只依赖 in-run presence 分数（不含测试标签），"
        "但 presence 分数本身由同一冻结协议拟合；",
        "5. rf/xgb 本地数字 pending canonical，判定以 logreg 为准；",
        "6. 本确认不检验 CTX-M/SHV 臂新轴、不做等位功能→表型因果、"
        "不构成跨实验独立复现。",
        "",
        "产物 sha256 sidecar 与 provenance 见 `results/prereg_confirm/`；"
        "未做 git commit；未写 `experiments/LOG.md`。",
    ]
    return "\n".join(lines) + "\n"


def build_deviations(plan_text: str, script_sha: str, checks: list[dict],
                     analyses: dict, arm: dict, lineage_stats: dict,
                     overwrite_conflicts: list[str]) -> str:
    """Plan-clause-by-clause deviation table; zero deviations still listed."""
    prim = analyses["canonical"]
    lines = [
        "# B4b.2b TEM 新轴确认跑 — 偏差清单（对照冻结计划）",
        "",
        "计划文件：`results/prereg_confirm/prereg_tem_newaxis.md`"
        "（假设/判据/排除/数据面落盘后未改；唯一改动 = 确认前按修订规则填入"
        "脚本 sha256）。本清单由 `experiments/rescue_tem_newaxis_eval.py` 在确认"
        "跑完成后自动生成，逐项对照；**哪怕零偏差也列出**。",
        "",
        "| # | 计划条款 | 执行实况 | 偏差 |",
        "|---|---|---|---|",
    ]
    checks_tbl = [
        ("§头 + §5 代码 sha256 占位",
         "确认前把 `PENDING_CODE_SHA256` 替换为当轮脚本实值，并记入「修订记录」",
         f"脚本 sha256 `{script_sha}` 已内嵌于计划文本，确认前校验通过"
         f"（计划文本仍含占位符={ 'PENDING_CODE_SHA256' in plan_text}）",
         "无（属计划自身允许的修订①；确认跑后计划与脚本零改动）"),
        ("§2 分析单元与数据面",
         "`family_era_matched_tem` × `status==OK` × `model==logreg` × `half==1`；"
         "结局 `rescue_contrib`；协变量格内去均值",
         f"实际 {prim['slice']['n_rows']} 行、{prim['slice']['n_cells']} 格、"
         "logreg 主模型；`cell = species|drug` 格内去均值（复用 B4-1 原语）",
         "无"),
        ("§3.1 轴 A 估计与推断",
         "格内去均值 OLS 斜率；分层 bootstrap B=10,000、seed=42；双侧 SIGNAL/"
         "FAIL_NULL；退化规则 IQR=0 且非零占比<5%",
         f"β={fmt_num(prim['A']['slope'])} "
         f"CI=[{fmt_num(prim['A']['ci_lo'])},{fmt_num(prim['A']['ci_hi'])}]、"
         f"n_boot_valid={prim['A']['n_boot_valid']}、"
         f"IQR={prim['A']['degeneracy']['iqr']:.4f}、非零占比="
         f"{prim['A']['degeneracy']['nonzero_share']:.3f} → "
         f"判定 {prim['A']['verdict']}（方向 {prim['A']['direction']}）",
         "无"),
        ("§3.2 轴 B 编码",
         "AMRFinder `allele_name` 文本 + B4b.2a `classify_functional` 同函数；"
         "优先级 IRT>ESBL>other>broad_spectrum；基线 broad_spectrum；"
         "`none` = 无有标签 TEM 等位",
         f"直接 import B4b.2a `classify_functional`/`strip_bla`；"
         f"{lineage_stats['n_alleles']} 个有标签 TEM 等位、"
         f"{lineage_stats['n_genomes_with_labeled_tem']} 个基因组有映射、"
         f"{lineage_stats['n_unmapped_half1_genomes']} 个 half1 基因组无映射→`none`"
         "（行不剔除）；等位名冲突 0（有冲突即 fail-closed 中止）",
         "无"),
        ("§3.2 轴 B 判据",
         "one-hot 格内去均值 OLS 系数向量 + 同 bootstrap；任一类 CI 不含 0 → "
         "联合 SIGNAL；n_genomes<10 → `degenerate_small_n` 不计入否证但照实列出；"
         "不做多重比较校正",
         f"合格类 {prim['B']['joint']['n_eligible_classes']}/4；"
         f"驱动类={prim['B']['joint']['driving_classes'] or '无'}；"
         f"degenerate_small_n={prim['B']['joint']['degenerate_classes'] or '无'}；"
         f"联合判定={prim['B']['joint']['verdict']}；无校正（照计划声明）",
         "无（`n_genomes` 口径取 half1 上去重基因组数，"
         "`n_rows` = 格×基因组行数，两者同表输出——计划只写 n_genomes，"
         "此为实现口径说明，非判据改动）"),
        ("§3.3 臂级总判定",
         "A 或 B 至少一条 SIGNAL → SIGNAL；两条均 FAIL_NULL → FAIL_NULL；"
         "不可估降权说明不静默丢弃",
         f"{arm['arm_verdict']}（信号轴={arm['signal_axes']}，"
         f"退化轴={arm['degenerate_axes']}）",
         "无"),
        ("§4 排除规则",
         "只评存储 status==OK 格；NaN 轴按轴 mask（不填零、不插补）；"
         "谱系编码失败归 `none`；half0 不进 verdict；仅 TEM 臂",
         f"面 = 存储 OK 格；H1/H3/次轴 NaN 在各自 fit 内 mask"
         f"（mean_n_mut 在 half1 上 NaN {prim['H3']['n']} 行入拟合、"
         f"{prim['slice']['n_rows'] - prim['H3']['n']} 行被 mask）；"
         "half0 只作描述切片且明确标 `secondary_descriptive`；未扩臂",
         "无"),
        ("§4.6 不改既有数字",
         "只写 `results/prereg_confirm/tem_newaxis_*` 新文件，不覆盖 B4-2 产物",
         "全部产物为新建文件（B4-2 与各输入文件 sha256 未变，见 provenance）",
         "无" if not overwrite_conflicts else f"偏差：{overwrite_conflicts}"),
        ("§4.7 fail-closed",
         "headline 门 + TEM 格 mean(rescue_contrib)==存储 delta_auroc(tol 1e-6) + "
         "计划内嵌当前脚本 sha256 + half1 行数>0 且两轴编码非全空；任一失败 abort",
         f"{sum(1 for c in checks if c['pass'])}/{len(checks)} 检查 PASS"
         "（含 B4-2 同款 headline 锚、贡献列重算锚、half 列一致锚）",
         "无"),
        ("§4.8 禁止事项",
         "不 git commit/push；不写 LOG.md；不动 test_ci_hygiene 白名单；"
         "不 ssh 远端；rf/xgb 标 pending_canonical_win4070",
         "未执行任何 git 写操作；未写 LOG.md；测试走 subprocess `--self-check`；"
         "本机执行未 ssh；rf/xgb 标 `pending_canonical_win4070`",
         "无"),
        ("§5 产物清单",
         "confirmation_fits / class_effects / arm_verdict / per_genome / report /"
         " deviations / provenance（全部 `tem_newaxis_` 前缀 + sha256 sidecar）",
         "七件产物全部落盘并带 sidecar（文件名见 provenance.products）",
         "无"),
        ("§6 解读模板",
         "SIGNAL / FAIL_NULL / degenerate_small_n / 方向为负 四套冻结措辞",
         "报告 §5 按实际判定选用对应措辞，方向照实写",
         "无"),
    ]
    for i, (clause, planned, actual, dev) in enumerate(checks_tbl, 1):
        lines.append(f"| {i} | {clause}（{planned}） | {actual} | {dev} |")
    n_dev = sum(1 for *_, d in checks_tbl if not (d == "无" or d.startswith("无")))
    lines += [
        "",
        "## 判定结果（非偏差，附此备查）",
        "",
        f"- H1 轴 A：**{prim['A']['verdict']}**（方向 {prim['A']['direction']}），"
        f"β={fmt_num(prim['A']['slope'])} "
        f"CI=[{fmt_num(prim['A']['ci_lo'])},{fmt_num(prim['A']['ci_hi'])}]",
        f"- H2 轴 B：**{prim['B']['joint']['verdict']}**"
        f"（驱动类 {prim['B']['joint']['driving_classes'] or '无'}；"
        f"degenerate_small_n {prim['B']['joint']['degenerate_classes'] or '无'}）",
        f"- H3 mean_n_mut（对照）：{prim['H3']['verdict_b42']}，"
        f"β={fmt_num(prim['H3']['slope'])} "
        f"CI=[{fmt_num(prim['H3']['ci_lo'])},{fmt_num(prim['H3']['ci_hi'])}]"
        f"（median={fmt_num(prim['H3']['median'])}，零值占比="
        f"{prim['H3']['share_zero']:.1%}）",
        f"- 臂级：**{arm['arm_verdict']}**（信号轴 {arm['signal_axes']}）",
        "",
        f"偏差计数：{n_dev} 条（{'零偏差' if n_dev == 0 else '见上表'}）。",
        "预注册纪律：判据/排除/数据面在揭盲后零改动；本清单自动生成后未人工改写"
        "判定文本；脚本与计划在确认跑之后不再修改。",
        "",
    ]
    return "\n".join(lines) + "\n"


def run_preflight(args) -> int:
    """Structural fail-closed gates only — no axis-outcome association, no writes."""
    dose = dose_module()
    lin = lineage_module()
    print(f"[preflight] reusing primitives from {dose.__file__}", flush=True)
    print(f"[preflight] class parser from {lin.__file__}", flush=True)
    if not PER_GENOME.is_file() or not INVENTORY.is_file() or \
            not ALLELE_LABELS.is_file():
        raise SystemExit("missing read-only input — fail-closed")
    stored = dose.load_stored_deltas()
    tem = load_tem_frame(dose)
    genome_class, stats = load_tem_lineage_classes()
    checks, failed = structural_gates(dose, tem, stored, genome_class)
    print(f"[preflight] {sum(c['pass'] for c in checks)}/{len(checks)} "
          f"structural checks PASS", flush=True)
    for c in checks:
        print(f"  - {c['check']}: {c['actual']} "
              f"({'PASS' if c['pass'] else 'FAIL'})", flush=True)
    if not failed.empty:
        print(failed.to_string(), flush=True)
        raise SystemExit("preflight FAILED — confirmation would abort (fail-closed)")
    h1 = tem[(tem.half_recomputed == 1) & (tem.model == PRIMARY_MODEL)]
    print(f"[preflight] half1 logreg rows={len(h1)} "
          f"genomes={h1.genome_id.nunique()} cells={h1.cell.nunique()}", flush=True)
    print(f"[preflight] lineage mapping: "
          f"{stats['n_genomes_with_labeled_tem']} genomes with labeled TEM; "
          "class distribution (structural, not outcome-linked): "
          f"{pd.Series([genome_class.get(g, 'none') for g in h1.genome_id.unique()]).value_counts().to_dict()}",
          flush=True)
    print("[preflight] OK — no association estimated, nothing written", flush=True)
    return 0


def run_confirm(args) -> int:
    """B4b.2b blind prereg confirmation on the frozen half1 face."""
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

    paths = product_paths()
    conflicts = check_overwrite_safety(paths)
    if conflicts and not args.allow_overwrite:
        raise SystemExit(f"refusing to overwrite existing products: {conflicts}")

    stored = dose.load_stored_deltas()
    tem = load_tem_frame(dose)
    genome_class, lineage_stats = load_tem_lineage_classes()
    checks, failed = structural_gates(dose, tem, stored, genome_class)
    if not failed.empty:
        print(failed.to_string(), flush=True)
        raise SystemExit("fail-closed gate(s) FAILED — no confirmation products "
                         "written")
    print(f"[confirm] {sum(c['pass'] for c in checks)}/{len(checks)} "
          f"fail-closed checks PASS", flush=True)

    # frozen canonical slice
    analyses: dict[str, dict] = {}
    prim = build_analysis(dose, tem, genome_class, PRIMARY_MODEL, 1)
    if prim["slice"]["n_rows"] == 0:
        raise SystemExit("empty half1 confirmation surface — fail-closed")
    analyses["canonical"] = prim
    lineage_stats["n_unmapped_half1_genomes"] = int(sum(
        1 for g in prim["frame"].genome_id.unique() if g not in genome_class))
    baseline_mask = (prim["frame"].lin_class == BASELINE_CLASS)
    lineage_stats["baseline_n_genomes"] = int(
        prim["frame"].loc[baseline_mask, "genome_id"].nunique())
    lineage_stats["baseline_n_rows"] = int(baseline_mask.sum())
    lineage_stats["baseline_mean_rescue"] = float(
        prim["frame"].loc[baseline_mask, "rescue_contrib"].mean())
    lineage_stats["half1_genome_classes"] = prim[
        "frame"].groupby("lin_class").genome_id.nunique().to_dict()

    # descriptive slices: secondary axes already inside; half0 + rf/xgb not gated
    for model in ("rf", "xgb"):
        if args.models == "all" or model in args.models.split(","):
            analyses[f"{model}_half1"] = build_analysis(dose, tem, genome_class,
                                                        model, 1)
    if args.with_half0:
        analyses["logreg_half0"] = build_analysis(dose, tem, genome_class,
                                                  PRIMARY_MODEL, 0)

    h1 = prim["A"]
    h2 = dict(prim["B"]["joint"])
    h1c = {**h1, "h3": prim["H3"]}
    arm = arm_verdict(h1, h2)
    per_cell = per_cell_class_table(dose, prim)

    # ---- products -----------------------------------------------------------
    fits_rows = []
    for key, an in analyses.items():
        canonical = an["slice"]["canonical_status"] == "canonical"
        in_gate = (key == "canonical")
        fits_rows.append({
            "arm": ARM, "hypothesis": "H1", "axis": "presence_margin",
            "model": an["slice"]["model"], "half": f"half{an['slice']['half']}",
            "n_rows": an["A"]["n"], "n_cells": an["slice"]["n_cells"],
            "estimate": an["A"]["slope"], "ci_lo": an["A"]["ci_lo"],
            "ci_hi": an["A"]["ci_hi"], "n_boot_valid": an["A"]["n_boot_valid"],
            "spearman_rho": an["A"]["rho"], "spearman_p": an["A"]["p"],
            "shape": an["A"]["shape"],
            "axis_iqr": an["A"]["degeneracy"]["iqr"],
            "axis_nonzero_share": an["A"]["degeneracy"]["nonzero_share"],
            "verdict": an["A"]["verdict"] if in_gate else "secondary_descriptive",
            "direction": an["A"]["direction"] if in_gate else "descriptive",
            "in_verdict": bool(in_gate and canonical),
            "canonical_status": an["slice"]["canonical_status"],
        })
        for r in an["B"]["rows"]:
            fits_rows.append({
                "arm": ARM, "hypothesis": "H2",
                "axis": f"tem_lineage[{r['class']}]",
                "model": an["slice"]["model"], "half": f"half{an['slice']['half']}",
                "n_rows": r["n_rows"], "n_cells": an["slice"]["n_cells"],
                "estimate": r["coef"], "ci_lo": r["ci_lo"], "ci_hi": r["ci_hi"],
                "n_boot_valid": an["B"]["n_boot_valid"],
                "spearman_rho": float("nan"), "spearman_p": float("nan"),
                "shape": "categorical_contrast",
                "axis_iqr": float("nan"), "axis_nonzero_share": float("nan"),
                "verdict": (an["B"]["joint"]["verdict"] if in_gate
                            else "secondary_descriptive"),
                "direction": (an["B"]["joint"]["direction"] if in_gate
                              else "descriptive"),
                "in_verdict": bool(in_gate and canonical),
                "canonical_status": an["slice"]["canonical_status"],
                "degenerate_small_n": r["degenerate_small_n"],
            })
        fits_rows.append({
            "arm": ARM, "hypothesis": "H3", "axis": "mean_n_mut",
            "model": an["slice"]["model"], "half": f"half{an['slice']['half']}",
            "n_rows": an["H3"]["n"], "n_cells": an["slice"]["n_cells"],
            "estimate": an["H3"]["slope"], "ci_lo": an["H3"]["ci_lo"],
            "ci_hi": an["H3"]["ci_hi"], "n_boot_valid": N_BOOT,
            "spearman_rho": float("nan"), "spearman_p": float("nan"),
            "shape": "axis_degenerate_median_0"
            if an["H3"]["degeneracy"]["degenerate"] else "estimable",
            "axis_iqr": an["H3"]["degeneracy"]["iqr"],
            "axis_nonzero_share": an["H3"]["degeneracy"]["nonzero_share"],
            "verdict": an["H3"]["verdict_b42"] + "_descriptive",
            "direction": "descriptive", "in_verdict": False,
            "canonical_status": an["slice"]["canonical_status"],
        })
        for axis, s in an["secondary"].items():
            fits_rows.append({
                "arm": ARM, "hypothesis": "secondary", "axis": axis,
                "model": an["slice"]["model"],
                "half": f"half{an['slice']['half']}",
                "n_rows": s["n"], "n_cells": an["slice"]["n_cells"],
                "estimate": s["slope"], "ci_lo": s["ci_lo"], "ci_hi": s["ci_hi"],
                "n_boot_valid": N_BOOT, "spearman_rho": s["rho"],
                "spearman_p": s["p"], "shape": "descriptive",
                "axis_iqr": float("nan"), "axis_nonzero_share": float("nan"),
                "verdict": "secondary_descriptive", "direction": "descriptive",
                "in_verdict": False,
                "canonical_status": an["slice"]["canonical_status"],
            })
    fits = pd.DataFrame(fits_rows)

    class_rows = []
    for key, an in analyses.items():
        in_gate = (key == "canonical")
        for r in an["B"]["rows"]:
            class_rows.append({"arm": ARM, "model": an["slice"]["model"],
                               "half": f"half{an['slice']['half']}",
                               "in_verdict": bool(in_gate), **r})
    class_df = pd.DataFrame(class_rows)

    arm_df = pd.DataFrame([{
        "arm": ARM, "model": PRIMARY_MODEL, "half": "half1",
        "H1_presence_margin": h1["verdict"], "H1_direction": h1["direction"],
        "H1_beta": h1["slope"], "H1_ci_lo": h1["ci_lo"], "H1_ci_hi": h1["ci_hi"],
        "H1_n": h1["n"], "H1_shape": h1["shape"],
        "H2_tem_lineage": h2["verdict"], "H2_direction": h2["direction"],
        "H2_driving_classes": ",".join(h2["driving_classes"]) or "none",
        "H2_degenerate_small_n": ",".join(h2["degenerate_classes"]) or "none",
        "H2_n_eligible_classes": h2["n_eligible_classes"],
        "H3_mean_n_mut_descriptive": prim["H3"]["verdict_b42"],
        "H3_beta": prim["H3"]["slope"], "H3_ci_lo": prim["H3"]["ci_lo"],
        "H3_ci_hi": prim["H3"]["ci_hi"], "H3_median": prim["H3"]["median"],
        "H3_share_zero": prim["H3"]["share_zero"],
        "arm_verdict": arm["arm_verdict"], "signal_axes": arm["signal_axes"],
        "degenerate_axes": arm["degenerate_axes"],
        "n_rows": prim["slice"]["n_rows"], "n_genomes": int(
            prim["frame"].genome_id.nunique()),
        "n_cells": prim["slice"]["n_cells"],
        "canonical_status": "canonical", "bootstrap_B": N_BOOT,
        "bootstrap_seed": BOOT_SEED, "script_sha256": script_sha,
        "plan_sha256": plan_sha,
    }])

    per_genome = prim["frame"][["cell", "species", "drug", "model", "genome_id",
                                "half_recomputed", "y", "score_presence",
                                "score_embedding", "rescue_contrib",
                                "presence_margin", "lin_class", "mean_n_mut",
                                "mean_seqdist", "mean_oov_frac",
                                "canonical_status"]].copy()
    per_genome = per_genome.rename(columns={"half_recomputed": "half",
                                            "lin_class": "tem_lineage_class"})
    per_genome["plan_sha256"] = plan_sha

    report = build_report(plan_text, script_sha, plan_sha, checks, analyses,
                          lineage_stats, h1c, h2, arm, per_cell,
                          int(prim["frame"].genome_id.nunique()))
    dev = build_deviations(plan_text, script_sha, checks, analyses, arm,
                           lineage_stats, conflicts)
    prov = provenance_block({
        "mode": "confirm",
        "headline_and_anchor_checks": checks,
        "n_anchor_checks": len(checks),
        "n_anchor_checks_pass": sum(1 for c in checks if c["pass"]),
        "confirmation_half": 1,
        "n_half1_rows": int(prim["slice"]["n_rows"]),
        "n_half1_genomes": int(prim["frame"].genome_id.nunique()),
        "n_half1_cells": int(prim["slice"]["n_cells"]),
        "lineage_encoding": lineage_stats,
        "class_sample_table": class_rows,
        "per_cell_class_table": per_cell.to_dict(orient="records"),
        "H1": {"verdict": h1["verdict"], "direction": h1["direction"],
               "beta": h1["slope"], "ci_lo": h1["ci_lo"], "ci_hi": h1["ci_hi"],
               "n": h1["n"], "shape": h1["shape"],
               "axis_degeneracy": h1["degeneracy"]},
        "H2": h2,
        "H3_descriptive": prim["H3"],
        "secondary_axes": prim["secondary"],
        "arm_verdict": arm,
        "descriptive_slices": {k: {"model": v["slice"]["model"],
                                   "half": v["slice"]["half"],
                                   "canonical_status":
                                   v["slice"]["canonical_status"],
                                   "H1": v["A"]["verdict"],
                                   "H2": v["B"]["joint"]["verdict"]}
                              for k, v in analyses.items() if k != "canonical"},
        "inputs_sha256": input_hashes(),
        "products": {k: str(v.relative_to(REPO)) for k, v in paths.items()},
        "git_commit_actions": "none (red line: no commit/push)",
        "log_md_written": False,
    }, script_sha, plan_sha)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fits.to_csv(paths["fits"], index=False)
    class_df.to_csv(paths["class_effects"], index=False)
    arm_df.to_csv(paths["arm_verdict"], index=False)
    per_genome.to_csv(paths["per_genome"], index=False)
    paths["report"].write_text(report)
    paths["deviations"].write_text(dev)
    paths["provenance"].write_text(json.dumps(prov, indent=2, ensure_ascii=False)
                                   + "\n")
    write_sidecars(list(paths.values()))

    print(f"[confirm] H1={h1['verdict']}({h1['direction']}) "
          f"β={h1['slope']:+.4f} CI=[{h1['ci_lo']:+.4f},{h1['ci_hi']:+.4f}]",
          flush=True)
    print(f"[confirm] H2={h2['verdict']}({h2['direction']}) "
          f"driving={h2['driving_classes']} degenerate={h2['degenerate_classes']}",
          flush=True)
    print(f"[confirm] H3={prim['H3']['verdict_b42']} (descriptive) "
          f"β={prim['H3']['slope']:+.4f} median={prim['H3']['median']} "
          f"share_zero={prim['H3']['share_zero']:.3f}", flush=True)
    print(f"[confirm] ARM={arm['arm_verdict']} signal_axes={arm['signal_axes']}",
          flush=True)
    print(f"[confirm] wrote {len(paths)} products (prefix {PREFIX}) in {OUT_DIR}",
          flush=True)
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=("confirm", "preflight", "self-check"),
                    default="confirm")
    ap.add_argument("--models", default="logreg",
                    help="comma list or 'all' for the descriptive rf/xgb slices")
    ap.add_argument("--with-half0", action="store_true",
                    help="also emit the half0 descriptive slice (never in verdict)")
    ap.add_argument("--allow-overwrite", action="store_true",
                    help="explicitly allow rewriting an existing tem_newaxis_* file")
    ap.add_argument("--self-check", action="store_true",
                    help="run pure-logic self-check and exit")
    args = ap.parse_args(argv)
    if args.self_check or args.mode == "self-check":
        return self_check()
    if args.mode == "preflight":
        return run_preflight(args)
    if args.mode == "confirm":
        return run_confirm(args)
    raise SystemExit(f"unknown mode {args.mode}")


if __name__ == "__main__":
    raise SystemExit(main())
