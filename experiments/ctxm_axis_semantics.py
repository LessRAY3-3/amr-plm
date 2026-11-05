#!/usr/bin/env python3
"""CTX-M A-axis sign reversal: what does ``presence_margin`` carry there?

TEM's preregistered new-axis confirmation (``results/prereg_confirm/``
``tem_newaxis_*``) found a negative H1 association: beta = -0.7964, i.e. a
larger presence_margin goes with a *smaller* rescue contribution, and the
dose ordering was clean.  The SHV/CTX-M extrapolation
(``shv_ctxm_newaxis_*``) then found CTX-M's A axis SIGNAL in the *opposite*
direction (beta = +0.8599, CI [+0.2138, +1.5077]).  The standing hypothesis
was that CTX-M -- an all-ESBL family with no broad-spectrum class (47 alleles)
-- re-reads the margin: a large margin would mark "further from the family
reference ESBL" rather than "closer to wild type", so the same feature would
carry different biological information.

This script tests that reading descriptively, from stored artifacts only.  No
model is trained, no preregistered criterion is changed, and no stored verdict
is rewritten: the confirmed CTX-M A-axis SIGNAL stands exactly as reported.
What is examined is whether the *sign* is carried by a within-stratum dose
relation (semantic drift) or by composition/geometry of the axis.

Analyses (all descriptive):

 1. Axis distribution: signed presence score and ``|p - 0.5|`` per family
    (histograms, share on either side of 0.5, per-cell margin dispersion,
    near-degenerate-variance cells flagged at sd < 0.01).
 2. Direction: cell-demeaned OLS on the frozen margin scale, the same slope on
    a within-cell z-scaled margin, and Spearman rho -- per family, per side of
    0.5, and per lineage stratum.
 3. Key test: CTX-M group strata (CTX-M-1/2/8/9, frozen prototype assignment
    from ``shv_ctxm_newaxis_provenance.json``, reached through the AMRFinder
    ``allele_name``/``gene_symbol`` parse).  Per-group slope, group fixed
    effects on top of cell demeaning, and an exact between/within-block
    numerator decomposition over group x cell blocks.
 4. Controls: TEM broad_spectrum / ESBL / IRT strata and SHV ESBL /
    broad_spectrum strata, with the project's ``n_genomes < 10``
    ``degenerate_small_n`` flag.
 5. Margin composition: margin is ``|p - 0.5|`` by construction, so the
    question is whether anything beyond the presence column rides along.
    Reported: margin vs reference distance (``mean_seqdist``), margin vs
    ``mean_n_mut``, joint group-FE slopes, within-cell margin quintiles against
    the resistance rate and the cell-demeaned rescue, per-cell presence AUROC
    from the stored delta tables, and a leave-one-cell-out sweep of the CTX-M
    slope.

The three-way verdict is computed from pre-declared criteria in
``verdict_semantics`` (see its docstring), never typed by hand.

Outputs land in ``results/ctxm_axis_semantics/`` only, each with a ``.sha256``
sidecar; nothing under ``results/prereg_confirm/`` or any other results
directory is written.  ``--self-check`` exercises the pure logic on synthetic
data and ``--dry-run`` writes the full product set for a synthetic in-memory
face into a temporary directory, so a fresh CI checkout never reads a
gitignored artifact.

Usage (repo root):
  .venv/bin/python experiments/ctxm_axis_semantics.py --self-check
  .venv/bin/python experiments/ctxm_axis_semantics.py --dry-run
  .venv/bin/python experiments/ctxm_axis_semantics.py
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import re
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

OUT_DIR = REPO / "results/ctxm_axis_semantics"
SHV_CTXM_FACE = REPO / "results/prereg_confirm/shv_ctxm_newaxis_per_genome.csv"
TEM_FACE = REPO / "results/prereg_confirm/tem_newaxis_per_genome.csv"
SHV_CTXM_FITS = REPO / "results/prereg_confirm/shv_ctxm_newaxis_confirmation_fits.csv"
TEM_FITS = REPO / "results/prereg_confirm/tem_newaxis_confirmation_fits.csv"
CTXM_PROVENANCE = (
    REPO / "results/prereg_confirm/shv_ctxm_newaxis_provenance.json")
INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
CTXM_DELTA = REPO / "results/era_matched/paired_delta_era_matched.csv"
SHV_DELTA = REPO / "results/multi_family_holdout/paired_delta_multi_family.csv"
TEM_DELTA = REPO / "results/multi_family_holdout/paired_delta_multi_family.csv"

FAMILIES = {
    "ctxm": {"label": "CTX-M", "arm": "family_era_matched",
             "class_col": "lineage_class", "lin_kind": "group",
             "face": SHV_CTXM_FACE, "fits": SHV_CTXM_FITS},
    "shv": {"label": "SHV", "arm": "family_era_matched_shv",
            "class_col": "lineage_class", "lin_kind": "functional",
            "face": SHV_CTXM_FACE, "fits": SHV_CTXM_FITS},
    "tem": {"label": "TEM", "arm": "family_era_matched_tem",
            "class_col": "tem_lineage_class", "lin_kind": "functional",
            "face": TEM_FACE, "fits": TEM_FITS},
}
FAMILY_KEYS = ("ctxm", "shv", "tem")

# Frozen CTX-M group vocabulary and multi-allele priority (prereg B4b.2c 3.3).
GROUP_PRIORITY = ("CTX-M-1", "CTX-M-2", "CTX-M-8", "CTX-M-9", "unassigned")
GROUPS = GROUP_PRIORITY + ("none",)

# Descriptive parameters (declared, never tuned against outcomes).
N_BOOT = 2000
BOOT_SEED = 42
MIN_STRATUM_GENOMES = 10          # project degenerate_small_n convention
LOW_VARIANCE_SD = 0.01            # |p-0.5| sd below this -> near-degenerate
N_BINS = 5
ANCHOR_BETA_TOL = 1e-6
ANCHOR_MARGIN_TOL = 1e-12
ALLELE_RE = re.compile(r"CTX-M-(\d+)")




def die(msg: str) -> None:
    raise SystemExit("ctxm-axis-semantics fail-closed: " + msg)




# ---------------------------------------------------------------------------
# Pure logic (self-check only; no artifact reads)
# ---------------------------------------------------------------------------


def presence_margin(score_presence) -> np.ndarray:
    """Axis A definition, reused verbatim: |score_presence - 0.5|."""
    p = np.asarray(score_presence, dtype=float)
    return np.abs(p - 0.5)


def margin_side(score_presence) -> np.ndarray:
    """Which side of 0.5 the signed presence score sits on."""
    p = np.asarray(score_presence, dtype=float)
    return np.where(p > 0.5, "above_half", "below_half")


def demean_by(values, groups) -> np.ndarray:
    """Subtract the mean within each group (NaN values ignored, kept NaN)."""
    v = np.asarray(values, dtype=float).copy()
    g = np.asarray(groups)
    for key in pd.unique(g):
        mask = g == key
        chunk = v[mask]
        if np.isfinite(chunk).any():
            v[mask] = chunk - np.nanmean(chunk)
    return v


def within_group_z(values, groups) -> np.ndarray:
    """z-score within each group; groups with sd ~ 0 pass through as NaN."""
    v = np.asarray(values, dtype=float)
    g = np.asarray(groups)
    out = np.full(v.shape, np.nan, dtype=float)
    for key in pd.unique(g):
        mask = g == key
        chunk = v[mask]
        finite = chunk[np.isfinite(chunk)]
        if finite.size < 2:
            continue
        sd = float(np.std(finite, ddof=1))
        if not np.isfinite(sd) or sd <= 1e-12:
            continue
        out[mask] = (chunk - float(np.mean(finite))) / sd
    return out


def between_within(x, y, blocks) -> dict:
    """Exact split of ``sum(x*y)`` into between-block and within-block parts.

    Blocks are (cell x stratum) subsets.  ``num_between`` uses block means
    (``n_b * xbar_b * ybar_b``), ``num_within`` the centred values; the two sum
    to the pooled numerator by construction, so the shares are arithmetic, not
    a model choice.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    b = np.asarray(blocks)
    keep = np.isfinite(x) & np.isfinite(y)
    x, y, b = x[keep], y[keep], b[keep]
    num_total = float(np.sum(x * y))
    den_total = float(np.sum(x * x))
    num_between = den_between = num_within = den_within = 0.0
    for key in pd.unique(b):
        mask = b == key
        xb, yb = x[mask], y[mask]
        n = float(mask.sum())
        num_between += n * float(np.mean(xb)) * float(np.mean(yb))
        den_between += n * float(np.mean(xb)) ** 2
        xc, yc = xb - np.mean(xb), yb - np.mean(yb)
        num_within += float(np.sum(xc * yc))
        den_within += float(np.sum(xc * xc))
    return dict(
        n=int(x.size), num_total=num_total, den_total=den_total,
        beta_total=num_total / den_total if den_total > 0 else float("nan"),
        num_between=num_between, den_between=den_between,
        num_within=num_within, den_within=den_within,
        between_share=num_between / num_total if num_total != 0 else float("nan"),
        within_share=num_within / num_total if num_total != 0 else float("nan"),
        beta_within=num_within / den_within if den_within > 0 else float("nan"),
        beta_between=num_between / den_between if den_between > 0 else float("nan"),
    )


def margin_quintile_bins(values, groups, n_bins: int = N_BINS) -> np.ndarray:
    """Rank-based bin index computed inside each group (ties broken stably)."""
    v = np.asarray(values, dtype=float)
    g = np.asarray(groups)
    out = np.full(v.shape, -1, dtype=int)
    for key in pd.unique(g):
        mask = g == key
        chunk = v[mask]
        finite = np.isfinite(chunk)
        if finite.sum() < n_bins:
            continue
        order = np.argsort(chunk[finite], kind="mergesort")
        ranks = np.empty(int(finite.sum()), dtype=float)
        ranks[order] = np.arange(int(finite.sum()))
        idx = np.minimum((ranks * n_bins / ranks.size).astype(int), n_bins - 1)
        out[mask] = idx
    return out


def parse_ctxm_allele(gene_symbol: str) -> str:
    """AMRFinder ``gene_symbol`` (e.g. ``blaCTX-M-15``) -> ``CTX-M-15``."""
    s = str(gene_symbol or "")
    for prefix in ("bla", "BLA"):
        if s.startswith(prefix):
            s = s[len(prefix):]
            break
    return s


def group_priority(groups, priority=GROUP_PRIORITY) -> str:
    """Frozen multi-allele rule: highest-priority group carried; else none."""
    seen = set(groups)
    if not seen:
        return "none"
    for g in priority:
        if g in seen:
            return g
    return "none"


def verdict_semantics(within_group_z_lo, within_group_raw_lo,
                      margin_seqdist_rho, margin_seqdist_lo,
                      between_share, within_block_beta, loco_flip_count,
                      n_groups_ge10) -> dict:
    """Pre-declared three-way call for the semantic-drift reading.

    DRIFT_SUPPORTED requires BOTH (a) a positive within-group CTX-M dose
    relation (group-FE z slope, CI_lo > 0) AND (b) the margin to track
    reference distance in the direction the hypothesis needs (Spearman rho
    between margin and mean_seqdist > 0, bootstrap CI_lo > 0).  "Semantic
    drift" is a claim that the feature carries divergence information; without
    both, the claim has no support.

    DRIFT_NOT_SUPPORTED additionally requires a quantified alternative: either
    the between-block part carries >= 50% of the pooled numerator while the
    within-block slope is <= 0, or dropping one cell flips the sign.

    INSUFFICIENT_DATA when fewer than two strata have n_genomes >= 10, or when
    the within-group interval is not estimable.
    """
    a_ok = (within_group_z_lo is not None
            and np.isfinite(within_group_z_lo) and within_group_z_lo > 0)
    b_ok = (margin_seqdist_lo is not None
            and np.isfinite(margin_seqdist_lo) and margin_seqdist_lo > 0)
    alt_ok = ((np.isfinite(between_share) and between_share >= 0.50
               and np.isfinite(within_block_beta) and within_block_beta <= 0)
              or loco_flip_count >= 1)
    estimable = (within_group_raw_lo is not None
                 and np.isfinite(within_group_raw_lo))
    if n_groups_ge10 < 2 or not estimable:
        verdict = "INSUFFICIENT_DATA"
        rule = ("支配群 < 2 或群内区间不可估：分层不足以判定")
    elif a_ok and b_ok:
        verdict = "SEMANTIC_DRIFT_SUPPORTED"
        rule = ("群内 z 斜率 CI_lo>0 且 margin↔参考距离 ρ CI_lo>0："
                "特征确实承载家族内发散信息")
    elif alt_ok:
        verdict = "SEMANTIC_DRIFT_NOT_SUPPORTED"
        rule = ("群内剂量关系未成立（或方向为负），且群间/分块成分或单格"
                "留一法给出可量化的替代来源")
    else:
        verdict = "INSUFFICIENT_DATA"
        rule = ("群内关系未成立，但替代来源也未达预声明门槛："
                "只能报『不支持语义漂移』，不给替代机制")
    return {
        "verdict": verdict, "rule": rule,
        "criterion_within_group_z_ci_lo_positive": bool(a_ok),
        "criterion_margin_seqdist_rho_ci_lo_positive": bool(b_ok),
        "criterion_alternative_quantified": bool(alt_ok),
        "within_group_z_ci_lo": _none_if_nan(within_group_z_lo),
        "within_group_raw_ci_lo": _none_if_nan(within_group_raw_lo),
        "margin_seqdist_rho": _none_if_nan(margin_seqdist_rho),
        "margin_seqdist_ci_lo": _none_if_nan(margin_seqdist_lo),
        "between_block_share": _none_if_nan(between_share),
        "within_block_beta": _none_if_nan(within_block_beta),
        "loco_flip_count": int(loco_flip_count),
        "n_groups_ge10": int(n_groups_ge10),
        "descriptive": True,
    }


def _none_if_nan(v):
    if v is None:
        return None
    return None if not np.isfinite(v) else float(v)


def wilson_ci(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n <= 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (max(0.0, (c - half) / d), min(1.0, (c + half) / d))


# ---------------------------------------------------------------------------
# Frozen primitives (reused, not re-implemented)
# ---------------------------------------------------------------------------


_DOSE = None


def dose_module():
    global _DOSE
    if _DOSE is None:
        spec = importlib.util.spec_from_file_location(
            "amr_rescue_dose_semantics",
            REPO / "experiments" / "rescue_dose_response_eval.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        _DOSE = module
    return _DOSE


def ols_slope(x, y) -> float:
    """Cell-agnostic OLS slope on already-demeaned inputs."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    if mask.sum() < 3 or np.ptp(x[mask]) == 0:
        return float("nan")
    return float(np.polyfit(x[mask], y[mask], 1)[0])


def ols_multi(x_cols, y) -> np.ndarray:
    """OLS coefficients for a list of already-demeaned design columns."""
    y = np.asarray(y, dtype=float)
    cols = [np.asarray(c, dtype=float) for c in x_cols]
    mask = np.isfinite(y)
    for c in cols:
        mask &= np.isfinite(c)
    if mask.sum() < max(5, len(cols) + 1):
        return np.full(len(cols), np.nan)
    design = np.column_stack([c[mask] for c in cols])
    coef, *_ = np.linalg.lstsq(design, y[mask], rcond=None)
    return np.asarray(coef, dtype=float)


def boot_interval(stat_fn, cell_ids, n_boot: int = N_BOOT,
                  seed: int = BOOT_SEED):
    """Cell-stratified percentile bootstrap for an arbitrary point statistic.

    ``stat_fn`` takes a row index array and returns a float (or a tuple/list of
    floats).  Resampling reuses the frozen ``stratified_indices`` primitive.
    """
    cell_ids = np.asarray(cell_ids)
    rng = np.random.default_rng(seed)
    draws: list = []
    for _ in range(n_boot):
        idx = dose_module().stratified_indices(cell_ids, rng)
        val = stat_fn(idx)
        if val is None:
            continue
        draws.append(val)
    if not draws:
        return None
    arr = np.asarray(draws, dtype=float)
    if arr.ndim == 1:
        return (float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5)))
    lo = np.percentile(arr, 2.5, axis=0)
    hi = np.percentile(arr, 97.5, axis=0)
    return ([float(v) for v in lo], [float(v) for v in hi])


def slope_fit(frame: pd.DataFrame, x_col: str, y_col: str = "rescue_contrib",
              n_boot: int = N_BOOT) -> dict:
    """Cell-demeaned OLS slope + cell-stratified bootstrap CI + Spearman."""
    x = frame[x_col].to_numpy(dtype=float)
    y = frame[y_col].to_numpy(dtype=float)
    cells = frame["cell"].to_numpy()
    keep = np.isfinite(x) & np.isfinite(y)
    x, y, cells = x[keep], y[keep], cells[keep]
    if len(x) < 5:
        return dict(n=int(len(x)), estimate=float("nan"), ci_lo=float("nan"),
                    ci_hi=float("nan"), rho=float("nan"), p=float("nan"))
    xd = dose_module().cell_demean(x, cells)
    yd = dose_module().cell_demean(y, cells)
    point = ols_slope(xd, yd)
    ci = boot_interval(lambda idx: ols_slope(xd[idx], yd[idx]), cells,
                       n_boot=n_boot)
    lo, hi = ci if ci is not None else (float("nan"), float("nan"))
    rho, p = dose_module().spearman_safe(xd, yd)
    return dict(n=int(len(x)), estimate=point, ci_lo=lo, ci_hi=hi,
                rho=rho, p=p)


def slope_fit_z(frame: pd.DataFrame, x_col: str,
                y_col: str = "rescue_contrib", fe_group_col: str | None = None,
                n_boot: int = N_BOOT) -> dict:
    """Within-cell z-scaled slope (optionally with a group fixed effect).

    Returns the point slope, bootstrap CI, and the number of rows used.  The
    z scaling is descriptive: it puts cells with near-degenerate margin spread
    on the same footing instead of letting them dominate a raw-scale OLS.
    """
    work = frame.copy()
    work["_x"] = within_group_z(work[x_col].to_numpy(dtype=float),
                                work["cell"].to_numpy())
    work["_y"] = within_group_z(work[y_col].to_numpy(dtype=float),
                                work["cell"].to_numpy())
    if fe_group_col is not None:
        work["_x"] = demean_by(work["_x"].to_numpy(),
                               work[fe_group_col].to_numpy())
        work["_y"] = demean_by(work["_y"].to_numpy(),
                               work[fe_group_col].to_numpy())
    x = work["_x"].to_numpy(dtype=float)
    y = work["_y"].to_numpy(dtype=float)
    cells = work["cell"].to_numpy()
    keep = np.isfinite(x) & np.isfinite(y)
    x, y, cells = x[keep], y[keep], cells[keep]
    if len(x) < 5 or np.ptp(x) == 0:
        return dict(n=int(len(x)), estimate=float("nan"), ci_lo=float("nan"),
                    ci_hi=float("nan"))
    point = ols_slope(x, y)
    ci = boot_interval(lambda idx: ols_slope(x[idx], y[idx]), cells,
                       n_boot=n_boot)
    lo, hi = ci if ci is not None else (float("nan"), float("nan"))
    return dict(n=int(len(x)), estimate=point, ci_lo=lo, ci_hi=hi)


def multi_fit_z(frame: pd.DataFrame, x_cols: list[str],
                fe_group_col: str | None = None,
                n_boot: int = N_BOOT) -> dict:
    """Joint within-cell z regression, optional group FE, bootstrap CIs."""
    work = frame.copy()
    for c in x_cols:
        work["_z_" + c] = within_group_z(work[c].to_numpy(dtype=float),
                                         work["cell"].to_numpy())
    work["_y"] = within_group_z(work["rescue_contrib"].to_numpy(dtype=float),
                                work["cell"].to_numpy())
    if fe_group_col is not None:
        for c in x_cols:
            work["_z_" + c] = demean_by(work["_z_" + c].to_numpy(),
                                        work[fe_group_col].to_numpy())
        work["_y"] = demean_by(work["_y"].to_numpy(),
                               work[fe_group_col].to_numpy())
    cols = [work["_z_" + c].to_numpy(dtype=float) for c in x_cols]
    y = work["_y"].to_numpy(dtype=float)
    cells = work["cell"].to_numpy()
    coef = ols_multi(cols, y)
    ci = boot_interval(lambda idx: ols_multi([c[idx] for c in cols], y[idx]),
                       cells, n_boot=n_boot)
    lo, hi = ci if ci is not None else ([float("nan")] * len(cols),
                                        [float("nan")] * len(cols))
    return {"coef": [float(v) for v in coef],
            "ci_lo": [float(v) for v in lo], "ci_hi": [float(v) for v in hi],
            "n": int(np.isfinite(y).sum()),
            "n_rows_all_finite": int(sum(
                1 for i in range(len(y)) if np.isfinite(y[i])
                and all(np.isfinite(c[i]) for c in cols)))}


def vect_boot_rho(frame: pd.DataFrame, x_col: str, y_col: str,
                  n_boot: int = N_BOOT) -> dict:
    """Cell-demeaned Spearman rho with a descriptive bootstrap interval."""
    x = frame[x_col].to_numpy(dtype=float)
    y = frame[y_col].to_numpy(dtype=float)
    cells = frame["cell"].to_numpy()
    keep = np.isfinite(x) & np.isfinite(y)
    x, y, cells = x[keep], y[keep], cells[keep]
    if len(x) < 5:
        return dict(n=int(len(x)), rho=float("nan"), ci_lo=float("nan"),
                    ci_hi=float("nan"), p=float("nan"))
    xd = dose_module().cell_demean(x, cells)
    yd = dose_module().cell_demean(y, cells)
    rho, p = dose_module().spearman_safe(xd, yd)

    def stat(idx):
        r, _ = dose_module().spearman_safe(xd[idx], yd[idx])
        return r if np.isfinite(r) else None

    ci = boot_interval(stat, cells, n_boot=n_boot)
    lo, hi = ci if ci is not None else (float("nan"), float("nan"))
    return dict(n=int(len(x)), rho=rho, ci_lo=lo, ci_hi=hi, p=p)


# ---------------------------------------------------------------------------
# Self-check
# ---------------------------------------------------------------------------


def self_check() -> int:
    pm = presence_margin([0.5, 0.9, 0.1, np.nan])
    assert np.allclose(pm[:3], [0.0, 0.4, 0.4]) and np.isnan(pm[3]), pm
    assert list(margin_side([0.2, 0.5, 0.7])) == \
        ["below_half", "below_half", "above_half"]

    dem = demean_by([1.0, 3.0, 10.0, 14.0], ["a", "a", "b", "b"])
    assert np.allclose(dem, [-1.0, 1.0, -2.0, 2.0]), dem

    z = within_group_z([1.0, 2.0, 3.0, 7.0, 7.0], ["a", "a", "a", "b", "b"])
    assert np.allclose(z[:3], [-1.0, 0.0, 1.0], atol=1e-6), z
    assert np.isnan(z[3]) and np.isnan(z[4]), z
    assert np.isnan(within_group_z([0.0, 0.0, 0.0], ["a"] * 3)).all()

    # exact between/within split: pure between-block variation
    x = np.array([0.0, 0.0, 1.0, 1.0])
    y = np.array([0.0, 0.0, 2.0, 2.0])
    b = np.array(["p", "p", "q", "q"])
    dec = between_within(x, y, b)
    assert abs(dec["num_between"] + dec["num_within"] - dec["num_total"]) < 1e-12
    assert abs(dec["between_share"] - 1.0) < 1e-12, dec
    assert dec["num_within"] == 0.0

    # Simpson: negative within-block slopes, positive pooled slope
    x2 = np.array([0.0, 1.0, 2.0, 3.0, 10.0, 11.0, 12.0, 13.0])
    y2 = np.array([2.0, 1.0, 0.0, -1.0, 12.0, 11.0, 10.0, 9.0])
    b2 = np.array(["p"] * 4 + ["q"] * 4)
    dec2 = between_within(x2, y2, b2)
    assert dec2["beta_total"] > 0 and dec2["beta_within"] < 0, dec2
    assert dec2["between_share"] > 1.0, dec2

    bins = margin_quintile_bins(list(range(10)), ["a"] * 5 + ["b"] * 5)
    assert sorted(set(bins[:5])) == [0, 1, 2, 3, 4] and \
        sorted(set(bins[5:])) == [0, 1, 2, 3, 4], bins

    assert parse_ctxm_allele("blaCTX-M-15") == "CTX-M-15"
    assert parse_ctxm_allele("CTX-M-14") == "CTX-M-14"
    assert parse_ctxm_allele("") == ""
    assert group_priority([]) == "none"
    assert group_priority(["CTX-M-9", "CTX-M-1"]) == "CTX-M-1"
    assert group_priority(["CTX-M-9"]) == "CTX-M-9"
    assert group_priority(["CTX-M-9", "unassigned"]) == "CTX-M-9"

    v = verdict_semantics(0.10, 0.05, 0.20, 0.05, 0.2, 0.3, 0, 2)
    assert v["verdict"] == "SEMANTIC_DRIFT_SUPPORTED", v
    v = verdict_semantics(-0.10, -0.05, -0.20, -0.30, 1.5, -0.5, 2, 2)
    assert v["verdict"] == "SEMANTIC_DRIFT_NOT_SUPPORTED", v
    v = verdict_semantics(-0.10, -0.05, -0.20, -0.30, 0.1, 0.2, 0, 2)
    assert v["verdict"] == "INSUFFICIENT_DATA", v
    v = verdict_semantics(-0.10, -0.05, -0.20, -0.30, 1.5, -0.5, 0, 1)
    assert v["verdict"] == "INSUFFICIENT_DATA", v
    v = verdict_semantics(np.nan, np.nan, 0.0, 0.0, 0.0, 0.0, 0, 2)
    assert v["verdict"] == "INSUFFICIENT_DATA", v

    lo, hi = wilson_ci(6, 49)
    assert 0.056 < lo < 0.058 and 0.242 < hi < 0.243, (lo, hi)

    print("SELF-CHECK OK")
    return 0

# ---------------------------------------------------------------------------
# Artifact-side helpers
# ---------------------------------------------------------------------------


def _fits_lookup(path: Path, arm_key: str | None) -> dict:
    """Stored H1 presence_margin fit for one arm (order-independent lookup)."""
    fits = pd.read_csv(path)
    sub = fits[(fits.axis == "presence_margin") & (fits.model == "logreg")
               & (fits.half == "half1")]
    if arm_key is not None and "arm_key" in fits.columns:
        sub = sub[sub.arm_key == arm_key]
    if len(sub) != 1:
        die(f"expected exactly one stored H1 row in {path.name} for {arm_key}, "
            f"got {len(sub)}")
    r = sub.iloc[0]
    has_arm = "arm_key" in fits.columns
    has_ng = "n_genomes" in fits.columns
    return {"arm_key": str(r.arm_key) if has_arm else (arm_key or ""),
            "estimate": float(r.estimate),
            "ci_lo": float(r.ci_lo), "ci_hi": float(r.ci_hi),
            "n_rows": int(r.n_rows), "n_cells": int(r.n_cells),
            "n_genomes": int(r.n_genomes) if has_ng else None,
            "verdict": str(r.verdict),
            "direction": str(r.direction), "shape": str(r.shape),
            "spearman_rho": float(r.spearman_rho)}


def load_faces() -> dict[str, pd.DataFrame]:
    """Half1 logreg per-genome faces of the three families (read-only)."""
    for p in (SHV_CTXM_FACE, TEM_FACE, CTXM_PROVENANCE):
        if not p.is_file():
            die("missing read-only input: " + str(p))
    shared = pd.read_csv(SHV_CTXM_FACE, dtype={"genome_id": str})
    tem = pd.read_csv(TEM_FACE, dtype={"genome_id": str})
    frames: dict[str, pd.DataFrame] = {}
    for key in FAMILY_KEYS:
        if key == "tem":
            sub = tem
        else:
            sub = shared[shared.arm_key == key]
        if sub.empty:
            die(f"empty half1 logreg face for {key}")
        frames[key] = derive_face(sub, key)
    return frames


def load_ctxm_group_map() -> tuple[dict, dict]:
    """genome -> frozen CTX-M group, reached through the allele_name parse.

    The group vocabulary and the multi-allele priority are the ones frozen in
    the B4b.2c preregistration; this function only re-derives the assignment
    from the inventory so the strata in this report are documented, and the
    caller anchors the result against the stored ``lineage_class`` column.
    """
    prov = json.loads(CTXM_PROVENANCE.read_text())
    allele_groups = {str(k): str(v) for k, v in
                     prov["lineage_encoding"]["ctxm"]["allele_groups"].items()}
    inventory = pd.read_csv(INVENTORY, dtype=str, keep_default_na=False)
    inv = inventory[(inventory.call_kind == "bla_protein")
                    & (inventory.feature_eligible.str.lower() == "true")]
    inv = inv[inv.gene_symbol.str.contains("CTX-M", regex=False, na=False)]
    per_genome: dict[str, set] = {}
    n_bare_family = 0
    n_numbered = 0
    mismatches = []
    for r in inv.itertuples():
        m = ALLELE_RE.search(str(r.allele_name))
        if m is None:
            n_bare_family += 1
            continue
        allele = "CTX-M-" + m.group(1)
        symbol_allele = parse_ctxm_allele(r.gene_symbol)
        if symbol_allele != allele:
            mismatches.append((str(r.gene_symbol), str(r.allele_name), allele))
        if allele not in allele_groups:
            continue
        n_numbered += 1
        per_genome.setdefault(str(r.genome_id), set()).add(allele_groups[allele])
    if mismatches:
        die(f"allele_name / gene_symbol CTX-M parse disagree: {mismatches[:3]}")
    genome_group = {g: group_priority(sorted(gs)) for g, gs in per_genome.items()}
    stats = {"n_labeled_alleles": len(allele_groups),
             "n_numbered_inventory_calls": n_numbered,
             "n_bare_family_calls": n_bare_family,
             "n_genomes_mapped": len(genome_group),
             "alignment_mismatches": 0,
             "parse_source": "AMRFinder allele_name regex CTX-M-<n>; group from "
                             "the frozen B4b.2c prototype assignment"}
    return genome_group, stats


def apply_ctxm_groups(frames: dict, genome_group: dict) -> None:
    """Replace the stored CTX-M stratum by the allele_name-derived one."""
    frame = frames["ctxm"]
    frame["lineage_stratum"] = [genome_group.get(g, "none")
                                for g in frame.genome_id]


def fit_raw_fe(frame: pd.DataFrame, x_col: str,
               fe_group_col: str | None = None,
               n_boot: int = N_BOOT) -> dict:
    """Raw-scale slope, cell-demeaned, optionally with a group fixed effect."""
    x = frame[x_col].to_numpy(dtype=float)
    y = frame["rescue_contrib"].to_numpy(dtype=float)
    cells = frame["cell"].to_numpy()
    xd = dose_module().cell_demean(x, cells)
    yd = dose_module().cell_demean(y, cells)
    if fe_group_col is not None:
        xd = demean_by(xd, frame[fe_group_col].to_numpy())
        yd = demean_by(yd, frame[fe_group_col].to_numpy())
    keep = np.isfinite(xd) & np.isfinite(yd)
    xd, yd, cells = xd[keep], yd[keep], cells[keep]
    if len(xd) < 5 or np.ptp(xd) == 0:
        return dict(n=int(len(xd)), estimate=float("nan"),
                    ci_lo=float("nan"), ci_hi=float("nan"))
    point = ols_slope(xd, yd)
    ci = boot_interval(lambda idx: ols_slope(xd[idx], yd[idx]), cells,
                       n_boot=n_boot)
    lo, hi = ci if ci is not None else (float("nan"), float("nan"))
    return dict(n=int(len(xd)), estimate=point, ci_lo=lo, ci_hi=hi)


def anchors(frames: dict, group_stats: dict) -> list[dict]:
    """Fail-closed reproduction anchors; a drifted input aborts before writing."""
    checks: list[dict] = []

    def record(name, expected, actual, ok, note=""):
        checks.append({"check": name, "expected": expected, "actual": actual,
                       "pass": bool(ok), "note": note})

    stored = {"ctxm": _fits_lookup(SHV_CTXM_FITS, "ctxm"),
              "shv": _fits_lookup(SHV_CTXM_FITS, "shv"),
              "tem": _fits_lookup(TEM_FITS, None)}
    expected_rows = {"ctxm": (644, 199, 7), "shv": (1067, 470, 9),
                     "tem": (5198, 1321, 9)}
    for key in FAMILY_KEYS:
        fr = frames[key]
        rows, genomes, cells = expected_rows[key]
        record(f"{key}_rows", rows, int(len(fr)), len(fr) == rows,
               "stored half1 logreg face")
        record(f"{key}_genomes", genomes, int(fr.genome_id.nunique()),
               fr.genome_id.nunique() == genomes, "stored half1 logreg face")
        record(f"{key}_cells", cells, int(fr.cell.nunique()),
               fr.cell.nunique() == cells, "stored half1 logreg face")
        margin_max = float(np.max(np.abs(
            fr.presence_margin - np.abs(fr.score_presence - 0.5))))
        record(f"{key}_margin_recompute", f"max|diff| <= {ANCHOR_MARGIN_TOL}",
               f"{margin_max:.3e}", margin_max <= ANCHOR_MARGIN_TOL,
               "presence_margin == |score_presence - 0.5|")
        fit = slope_fit(fr, "presence_margin", n_boot=200)
        diff = abs(fit["estimate"] - stored[key]["estimate"])
        record(f"{key}_h1_beta_reproduce", stored[key]["estimate"],
               round(float(fit["estimate"]), 10), diff <= ANCHOR_BETA_TOL,
               "cell-demeaned OLS on the stored face (B4b.2b/2c H1)")
        record(f"{key}_h1_n_reproduce", stored[key]["n_rows"], fit["n"],
               fit["n"] == stored[key]["n_rows"], "stored H1 n_rows")

    # CTX-M strata must reproduce the stored lineage_class column exactly.
    frame = frames["ctxm"]
    stored_cls = pd.read_csv(SHV_CTXM_FACE, dtype={"genome_id": str})
    stored_cls = stored_cls[stored_cls.arm_key == "ctxm"]
    stored_map = dict(zip(stored_cls.genome_id, stored_cls.lineage_class))
    mism = [g for g in frame.genome_id.unique()
            if stored_map.get(g) != frame.loc[frame.genome_id == g,
                                              "lineage_stratum"].iloc[0]]
    record("ctxm_group_encoding_reproduce", 0, len(mism), len(mism) == 0,
           "allele_name-derived group == stored lineage_class for every genome")
    record("ctxm_group_parse_alignment", 0, group_stats["alignment_mismatches"],
           group_stats["alignment_mismatches"] == 0,
           "allele_name token matches gene_symbol token")
    failed = [c for c in checks if not c["pass"]]
    if failed:
        for c in failed:
            print(f"  ANCHOR FAIL: {c['check']} expected={c['expected']} "
                  f"actual={c['actual']}", flush=True)
    return checks


def distribution_table(frames: dict) -> pd.DataFrame:
    """Family-level distribution of the signed presence score and the margin."""
    rows = []
    for key in FAMILY_KEYS:
        fr = frames[key]
        p = fr.score_presence
        pm = fr.presence_margin
        rows.append({
            "family": key, "family_label": FAMILIES[key]["label"],
            "n_rows": int(len(fr)), "n_genomes": int(fr.genome_id.nunique()),
            "n_cells": int(fr.cell.nunique()),
            "presence_mean": float(p.mean()), "presence_median": float(p.median()),
            "presence_q25": float(p.quantile(0.25)),
            "presence_q75": float(p.quantile(0.75)),
            "share_above_half": float(np.mean(p > 0.5)),
            "margin_mean": float(pm.mean()), "margin_median": float(pm.median()),
            "margin_q25": float(pm.quantile(0.25)),
            "margin_q75": float(pm.quantile(0.75)),
            "margin_iqr": float(pm.quantile(0.75) - pm.quantile(0.25)),
            "share_rows_in_low_variance_cells": float(
                np.mean(fr.low_variance_cell.to_numpy(dtype=bool))),
            "n_low_variance_cells": int(fr.loc[fr.low_variance_cell,
                                               "cell"].nunique()),
            "resistance_rate": float(np.mean(fr.y.to_numpy(dtype=float))),
            "mean_rescue": float(fr.rescue_contrib.mean()),
            "share_rescue_positive": float(np.mean(fr.rescue_contrib > 0)),
        })
    return pd.DataFrame(rows)


def axis_fit_table(frames: dict) -> pd.DataFrame:
    """Raw / within-cell-z fits per family, per side, and with group FE."""
    rows = []

    def add(family, model, fit, extra=None):
        row = {"family": family, "family_label": FAMILIES[family]["label"],
               "model": model, "n_rows": fit["n"],
               "estimate": fit["estimate"], "ci_lo": fit["ci_lo"],
               "ci_hi": fit["ci_hi"],
               "spearman_rho": fit.get("rho", float("nan")),
               "spearman_p": fit.get("p", float("nan")),
               "in_verdict": False, "descriptive": True}
        if extra:
            row.update(extra)
        rows.append(row)

    for key in FAMILY_KEYS:
        fr = frames[key]
        add(key, "raw_cell_demeaned", slope_fit(fr, "presence_margin"))
        add(key, "z_within_cell", slope_fit_z(fr, "presence_margin"))
        add(key, "group_fe_raw", fit_raw_fe(fr, "presence_margin",
                                           fe_group_col="lineage_stratum"))
        add(key, "group_fe_z", slope_fit_z(fr, "presence_margin",
                                           fe_group_col="lineage_stratum"))
        for side in ("below_half", "above_half"):
            sub = fr[fr.margin_side == side]
            add(key, f"raw_cell_demeaned__{side}",
                slope_fit(sub, "presence_margin"))
            add(key, f"z_within_cell__{side}",
                slope_fit_z(sub, "presence_margin"))
    return pd.DataFrame(rows)


def lineage_breakdown(frames: dict) -> pd.DataFrame:
    """Family x (side, lineage stratum) descriptive profile and fits."""
    rows = []

    def add(family, kind, stratum, sub):
        if len(sub) == 0:
            rows.append({"family": family, "stratum_kind": kind,
                         "stratum": stratum, "n_rows": 0, "n_genomes": 0,
                         "n_cells": 0, "mean_margin": float("nan"),
                         "mean_presence": float("nan"),
                         "resistance_rate": float("nan"),
                         "mean_rescue": float("nan"),
                         "raw_beta": float("nan"), "raw_lo": float("nan"),
                         "raw_hi": float("nan"), "z_beta": float("nan"),
                         "z_lo": float("nan"), "z_hi": float("nan"),
                         "degenerate_small_n": True})
            return
        raw = slope_fit(sub, "presence_margin", n_boot=1000)
        zfit = slope_fit_z(sub, "presence_margin", n_boot=1000)
        rows.append({
            "family": family, "stratum_kind": kind, "stratum": stratum,
            "n_rows": int(len(sub)),
            "n_genomes": int(sub.genome_id.nunique()),
            "n_cells": int(sub.cell.nunique()),
            "mean_margin": float(sub.presence_margin.mean()),
            "mean_presence": float(sub.score_presence.mean()),
            "resistance_rate": float(sub.y.mean()),
            "mean_rescue": float(sub.rescue_contrib.mean()),
            "raw_beta": raw["estimate"], "raw_lo": raw["ci_lo"],
            "raw_hi": raw["ci_hi"],
            "z_beta": zfit["estimate"], "z_lo": zfit["ci_lo"],
            "z_hi": zfit["ci_hi"],
            "degenerate_small_n": bool(sub.genome_id.nunique()
                                       < MIN_STRATUM_GENOMES)})

    for key in FAMILY_KEYS:
        fr = frames[key]
        add(key, "family", "all", fr)
        for side in ("below_half", "above_half"):
            add(key, "margin_side", side, fr[fr.margin_side == side])
        strata = sorted(fr.lineage_stratum.unique())
        if key == "ctxm":
            order = [g for g in GROUPS if g in strata]
            strata = order + [s for s in strata if s not in order]
        for stratum in strata:
            add(key, "lineage", stratum, fr[fr.lineage_stratum == stratum])
    return pd.DataFrame(rows)


def block_decomposition(frames: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Exact between/within-block split of the pooled margin numerator."""
    summary = []
    blocks = []
    for key in FAMILY_KEYS:
        fr = frames[key].copy()
        fr["x_r"] = dose_module().cell_demean(
            fr.presence_margin.to_numpy(dtype=float), fr.cell.to_numpy())
        fr["y_r"] = dose_module().cell_demean(
            fr.rescue_contrib.to_numpy(dtype=float), fr.cell.to_numpy())
        fr["block"] = fr.cell.astype(str) + "|" + fr.lineage_stratum.astype(str)
        dec = between_within(fr.x_r.to_numpy(), fr.y_r.to_numpy(),
                             fr.block.to_numpy())
        # between-cell split (by construction zero after cell demeaning)
        cell_dec = between_within(fr.presence_margin.to_numpy(),
                                  fr.rescue_contrib.to_numpy(),
                                  fr.cell.to_numpy())
        summary.append({
            "family": key, "family_label": FAMILIES[key]["label"],
            "n_rows": dec["n"], "beta_total": dec["beta_total"],
            "between_block_share": dec["between_share"],
            "within_block_share": dec["within_share"],
            "beta_between_block": dec["beta_between"],
            "beta_within_block": dec["beta_within"],
            "raw_between_cell_share_undeaned": cell_dec["between_share"],
            "raw_beta_undeaned": cell_dec["beta_total"]})
        for block, sub in fr.groupby("block"):
            cell, stratum = str(block).split("|", 1)
            contrib = float(np.sum(sub.x_r * sub.y_r))
            blocks.append({
                "family": key, "cell": cell, "lineage_stratum": stratum,
                "n_rows": int(len(sub)),
                "n_genomes": int(sub.genome_id.nunique()),
                "mean_margin_resid": float(sub.x_r.mean()),
                "mean_rescue_resid": float(sub.y_r.mean()),
                "numerator_contrib": contrib,
                "numerator_share_pct": (100.0 * contrib / dec["num_total"]
                                        if dec["num_total"] != 0
                                        else float("nan")),
                "resistance_rate": float(sub.y.mean()),
                "descriptive": True})
    return pd.DataFrame(summary), pd.DataFrame(blocks)


def loco_table(frames: dict) -> pd.DataFrame:
    """Leave-one-cell-out sweep of the raw pooled slope."""
    rows = []
    for key in FAMILY_KEYS:
        fr = frames[key]
        full = slope_fit(fr, "presence_margin", n_boot=200)["estimate"]
        for cell in sorted(fr.cell.unique()):
            sub = fr[fr.cell != cell]
            fit = slope_fit(sub, "presence_margin", n_boot=200)
            rows.append({
                "family": key, "excluded_cell": cell,
                "n_rows_remaining": int(len(sub)),
                "beta_full": full, "beta_loco": fit["estimate"],
                "sign_flipped": bool(np.isfinite(full) and np.isfinite(
                    fit["estimate"]) and np.sign(full) != np.sign(fit["estimate"])),
                "descriptive": True})
    return pd.DataFrame(rows)


def margin_bin_table(frames: dict, n_boot: int = 500) -> pd.DataFrame:
    """Within-cell margin quintiles: resistance rate and cell-demeaned rescue."""
    rows = []
    for key in FAMILY_KEYS:
        fr = frames[key].copy()
        fr["bin"] = margin_quintile_bins(
            fr.presence_margin.to_numpy(dtype=float),
            fr.cell.to_numpy(), N_BINS)
        fr = fr[fr.bin >= 0]
        for (side, b), sub in fr.groupby(["margin_side", "bin"]):
            yd = dose_module().cell_demean(
                sub.rescue_contrib.to_numpy(dtype=float), sub.cell.to_numpy())
            cells = sub.cell.to_numpy()
            ci = boot_interval(
                lambda idx: float(np.mean(yd[idx])), cells, n_boot=n_boot)
            lo, hi = ci if ci is not None else (float("nan"), float("nan"))
            rows.append({
                "family": key, "margin_side": side, "bin": int(b),
                "n_rows": int(len(sub)),
                "n_genomes": int(sub.genome_id.nunique()),
                "margin_lo": float(sub.presence_margin.min()),
                "margin_hi": float(sub.presence_margin.max()),
                "mean_presence": float(sub.score_presence.mean()),
                "resistance_rate": float(sub.y.mean()),
                "rescue_mean_resid": float(np.mean(yd)),
                "rescue_ci_lo": lo, "rescue_ci_hi": hi,
                "descriptive": True})
    return pd.DataFrame(rows)


def cell_table(frames: dict) -> pd.DataFrame:
    """Cell-level margin geometry plus the stored presence AUROC readout."""
    deltas = {"ctxm": CTXM_DELTA, "shv": SHV_DELTA, "tem": TEM_DELTA}
    split_names = {"ctxm": None, "shv": "family_era_matched_shv",
                   "tem": "family_era_matched_tem"}
    dtab = {}
    for key, path in deltas.items():
        if not path.is_file():
            continue
        d = pd.read_csv(path)
        d = d[(d.model == "logreg") & (d.status == "OK")]
        if split_names[key] is not None and "split" in d.columns:
            d = d[d["split"] == split_names[key]]
        d["cell"] = d.species.astype(str) + "|" + d.drug.astype(str)
        dtab[key] = d
    rows = []
    for key in FAMILY_KEYS:
        fr = frames[key]
        loco = loco_table(frames)
        loco = loco[loco.family == key].set_index("excluded_cell")
        for cell, sub in fr.groupby("cell"):
            raw = slope_fit(sub, "presence_margin", n_boot=500)
            ref = dtab.get(key)
            hit = None if ref is None else ref[ref.cell == cell]
            rows.append({
                "family": key, "cell": cell, "n_rows": int(len(sub)),
                "n_genomes": int(sub.genome_id.nunique()),
                "resistance_rate": float(sub.y.mean()),
                "auroc_presence": float(hit.auroc_presence.iloc[0])
                if hit is not None and len(hit) else float("nan"),
                "auroc_embedding": float(hit.auroc_embedding.iloc[0])
                if hit is not None and len(hit) else float("nan"),
                "delta_auroc": float(hit.delta_auroc.iloc[0])
                if hit is not None and len(hit) else float("nan"),
                "margin_mean": float(sub.presence_margin.mean()),
                "margin_sd": float(sub.presence_margin.std(ddof=1)),
                "margin_iqr": float(sub.presence_margin.quantile(0.75)
                                    - sub.presence_margin.quantile(0.25)),
                "low_variance_cell": bool(
                    sub.cell_margin_sd.iloc[0] < LOW_VARIANCE_SD),
                "raw_within_cell_beta": raw["estimate"],
                "loco_beta": float(loco.loc[cell, "beta_loco"])
                if cell in loco.index else float("nan"),
                "loco_sign_flipped": bool(loco.loc[cell, "sign_flipped"])
                if cell in loco.index else False,
                "descriptive": True})
    return pd.DataFrame(rows)


def reference_correlations(frames: dict) -> pd.DataFrame:
    """Does the margin track divergence from the family reference at all?"""
    rows = []
    for key in FAMILY_KEYS:
        for col, label in (("mean_seqdist", "reference_distance"),
                           ("mean_n_mut", "n_mut"),
                           ("mean_oov_frac", "oov_fraction")):
            r = vect_boot_rho(frames[key], "presence_margin", col)
            rows.append({"family": key, "axis": col, "axis_label": label,
                         "n_rows": r["n"], "spearman_rho": r["rho"],
                         "ci_lo": r["ci_lo"], "ci_hi": r["ci_hi"],
                         "p": r["p"], "descriptive": True})
    return pd.DataFrame(rows)


def joint_models(frames: dict, ref_corr: pd.DataFrame) -> pd.DataFrame:
    """Group-FE joint fit of margin and reference distance, per family."""
    rows = []
    for key in FAMILY_KEYS:
        fit = multi_fit_z(frames[key], ["presence_margin", "mean_seqdist"],
                          fe_group_col="lineage_stratum")
        for i, name in enumerate(("presence_margin", "mean_seqdist")):
            rows.append({
                "family": key, "term": name,
                "estimate": fit["coef"][i], "ci_lo": fit["ci_lo"][i],
                "ci_hi": fit["ci_hi"][i], "n_rows": fit["n"],
                "model": "within_cell_z + group FE",
                "descriptive": True})
    return pd.DataFrame(rows)


def build_stats(frames: dict, group_stats: dict, checks: list[dict]) -> dict:
    """All descriptive tables plus the pre-declared verdict inputs."""
    dist = distribution_table(frames)
    fits = axis_fit_table(frames)
    lin = lineage_breakdown(frames)
    dec, blocks = block_decomposition(frames)
    loco = loco_table(frames)
    bins = margin_bin_table(frames)
    cells = cell_table(frames)
    ref_corr = reference_correlations(frames)
    joint = joint_models(frames, ref_corr)

    ctxm_fits = fits[fits.family == "ctxm"].set_index("model")
    within_z = ctxm_fits.loc["group_fe_z"]
    within_raw = ctxm_fits.loc["group_fe_raw"]
    rho_row = ref_corr[(ref_corr.family == "ctxm")
                       & (ref_corr.axis == "mean_seqdist")].iloc[0]
    ctxm_dec = dec[dec.family == "ctxm"].iloc[0]
    ctxm_loco = loco[loco.family == "ctxm"]
    ctxm_groups = lin[(lin.family == "ctxm") & (lin.stratum_kind == "lineage")
                      & (lin.stratum.isin(GROUP_PRIORITY))]
    n_groups_ge10 = int((ctxm_groups.n_genomes >= MIN_STRATUM_GENOMES).sum())
    verdict = verdict_semantics(
        within_group_z_lo=within_z["ci_lo"],
        within_group_raw_lo=within_raw["ci_lo"],
        margin_seqdist_rho=rho_row["spearman_rho"],
        margin_seqdist_lo=rho_row["ci_lo"],
        between_share=ctxm_dec["between_block_share"],
        within_block_beta=ctxm_dec["beta_within_block"],
        loco_flip_count=int(ctxm_loco["sign_flipped"].sum()),
        n_groups_ge10=n_groups_ge10)

    return {
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "positioning": ("descriptive; no new model, no preregistered criterion "
                        "changed, no stored verdict rewritten"),
        "parameters": {"n_boot": N_BOOT, "boot_seed": BOOT_SEED,
                       "min_stratum_genomes": MIN_STRATUM_GENOMES,
                       "low_variance_sd": LOW_VARIANCE_SD,
                       "margin_bins": N_BINS,
                       "bootstrap": "cell-stratified resampling (frozen "
                                    "B4-1 primitive); descriptive percentile "
                                    "interval, not a test"},
        "family_distribution": dist,
        "axis_fits": fits,
        "lineage_breakdown": lin,
        "block_decomposition": dec,
        "block_contributions": blocks,
        "leave_one_cell_out": loco,
        "margin_bins": bins,
        "cells_annotated": cells,
        "reference_correlations": ref_corr,
        "joint_models": joint,
        "ctxm_group_stats": group_stats,
        "anchors": checks,
        "verdict": verdict,
        "caveats": [
            "descriptive only: no new model, no new preregistered gate, no "
            "p-value used as evidence; every interval is a percentile "
            f"bootstrap over cells (B={N_BOOT}, seed={BOOT_SEED})",
            "the confirmed CTX-M A-axis SIGNAL (beta=+0.8599, "
            "CI [+0.2138, +1.5077]) stands exactly as preregistered; this "
            "report only re-reads what carries the sign",
            "presence_margin is |score_presence - 0.5| by definition, so a "
            "margin slope is a fold of the signed presence slope: the two "
            "halves of the score range mix opposite mechanisms",
            "cells with a near-degenerate margin spread (sd < "
            f"{LOW_VARIANCE_SD}) carry almost no within-cell dose information "
            "but can still dominate a raw-scale OLS; the within-cell z slope "
            "is reported beside the frozen-scale slope for that reason",
            "CTX-M strata come from the frozen B4b.2c prototype assignment "
            "reached through the AMRFinder allele_name parse; the group axis "
            "there was pre-registered as descriptive, not confirmatory",
            "the 7 CTX-M cells / 199 half1 genomes are a small, non-independent "
            "face; cell-stratified bootstrapping does not create independence",
            "SHV and TEM are K. pneumoniae-heavy and E. coli-only respectively; "
            "family comparisons remain confounded by species composition",
        ],
    }


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------


def _fmt(v, digits: int = 3) -> str:
    if v is None:
        return "NA"
    try:
        f = float(v)
    except (TypeError, ValueError):
        return str(v)
    if not np.isfinite(f):
        return "NA"
    return f"{f:+.{digits}f}"


def _fmt_pct(v, digits: int = 1) -> str:
    if v is None or not np.isfinite(float(v)):
        return "NA"
    return f"{100.0 * float(v):.{digits}f}%"


def md_table(headers: list[str], rows: list[list]) -> str:
    out = ["| " + " | ".join(headers) + " |",
           "|" + "|".join("---" for _ in headers) + "|"]
    for row in rows:
        out.append("| " + " | ".join(str(v) for v in row) + " |")
    return "\n".join(out)


def build_report(stats: dict, date_str: str, figure_made: bool) -> str:
    dist = stats["family_distribution"].set_index("family")
    fits = stats["axis_fits"]
    lin = stats["lineage_breakdown"]
    dec = stats["block_decomposition"].set_index("family")
    blocks = stats["block_contributions"]
    loco = stats["leave_one_cell_out"]
    bins = stats["margin_bins"]
    cells = stats["cells_annotated"]
    ref_corr = stats["reference_correlations"]
    joint = stats["joint_models"]
    verdict = stats["verdict"]

    def fit_of(family, model):
        row = fits[(fits.family == family) & (fits.model == model)]
        return row.iloc[0] if len(row) else None

    c_raw = fit_of("ctxm", "raw_cell_demeaned")
    c_z = fit_of("ctxm", "z_within_cell")
    c_gfe = fit_of("ctxm", "group_fe_raw")
    c_gfz = fit_of("ctxm", "group_fe_z")
    t_raw = fit_of("tem", "raw_cell_demeaned")
    t_z = fit_of("tem", "z_within_cell")
    t_gfe = fit_of("tem", "group_fe_raw")
    s_raw = fit_of("shv", "raw_cell_demeaned")
    s_z = fit_of("shv", "z_within_cell")
    c_dec = dec.loc["ctxm"]
    c_loco = loco[loco.family == "ctxm"]
    flips = c_loco[c_loco.sign_flipped]
    c_groups = lin[(lin.family == "ctxm") & (lin.stratum_kind == "lineage")]
    c_groups = c_groups[c_groups.stratum.isin(GROUPS)]
    c_ref = ref_corr[ref_corr.family == "ctxm"].set_index("axis_label")
    c_joint = joint[joint.family == "ctxm"].set_index("term")

    lines = [
        f"# CTX-M A 轴反向：presence_margin 在该家族里到底承载了什么"
        f"（{date_str}，m4air 本地）",
        "",
        "> **定位（descriptive，纯分析）**：本报告只读 `results/prereg_confirm/` "
        "已落盘的三份 per-genome 面与对照表，**不训练任何新模型、不改任何预注册"
        "判据、不重写任何已确认判定**。所有区间是 cell 分层 bootstrap 的描述性"
        "百分位区间（B=" + str(stats["parameters"]["n_boot"]) + "，seed="
        + str(stats["parameters"]["boot_seed"]) + "），不作检验证据。"
        "已确认的 CTX-M A 轴 SIGNAL（β=+0.8599，CI [+0.2138,+1.5077]）**原样"
        "成立**；本报告只回答「这个正号由什么承载」。",
        "",
        "## 0. 口径、锚点与数据面",
        "",
        "- 数据面：`shv_ctxm_newaxis_per_genome.csv`（SHV/CTX-M）与 "
        "`tem_newaxis_per_genome.csv`（TEM），`model==logreg`、`half==1`；"
        "A 轴定义沿用 `|score_presence - 0.5|`，逐行核对通过。",
        "- CTX-M 群归属：AMRFinder `allele_name` 的 `CTX-M-<n>` 解析 → "
        "B4b.2c 冻结的四原型归属（`shv_ctxm_newaxis_provenance.json`）；"
        f"库存中 {stats['ctxm_group_stats']['n_numbered_inventory_calls']} 条编号"
        f"调用、{stats['ctxm_group_stats']['n_bare_family_calls']} 条裸家族调用"
        "（`blaCTX-M`，不参与归群）。",
        "",
        "| check | expected | actual | pass | note |",
        "|---|---|---|---|---|",
    ]
    for c in stats["anchors"]:
        lines.append(f"| {c['check']} | {c['expected']} | {c['actual']} | "
                     f"{'PASS' if c['pass'] else 'FAIL'} | {c['note']} |")
    lines += [
        "",
        "## 1. 两族的 `presence_margin` 分布并不在同一 regime",
        "",
        "| family | rows | genomes | cells | presence 中位 | >0.5 占比 | "
        "margin 中位 | margin IQR | 低方差 cell 行占比 | 耐药率 | mean rescue |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for key in FAMILY_KEYS:
        r = dist.loc[key]
        lines.append(
            f"| {r.family_label} | {int(r.n_rows)} | {int(r.n_genomes)} | "
            f"{int(r.n_cells)} | {r.presence_median:.3f} | "
            f"{_fmt_pct(r.share_above_half)} | {r.margin_median:.3f} | "
            f"{r.margin_iqr:.3f} | "
            f"{_fmt_pct(r.share_rows_in_low_variance_cells)} | "
            f"{_fmt_pct(r.resistance_rate)} | {_fmt(r.mean_rescue)} |")
    lines += [
        "",
        f"- **有符号 presence 分数的家族差异是结构性的**：CTX-M 只有 "
        f"{_fmt_pct(dist.loc['ctxm', 'share_above_half'])} 的行落在 0.5 以上，"
        f"TEM {_fmt_pct(dist.loc['tem', 'share_above_half'])}、SHV "
        f"{_fmt_pct(dist.loc['shv', 'share_above_half'])}。`presence_margin` 是"
        "**无符号折叠**：在 0.5 以下，margin 变大 = presence 更接近 0；在 0.5 "
        "以上，margin 变大 = presence 更接近 1。两半混合了相反方向的机制。",
        f"- **近退化方差 cell**（cell 内 margin sd < "
        f"{stats['parameters']['low_variance_sd']}）：TEM 有 "
        f"{int(dist.loc['tem', 'n_low_variance_cells'])} 个 cell、占 "
        f"{_fmt_pct(dist.loc['tem', 'share_rows_in_low_variance_cells'])} 的行；"
        f"CTX-M 有 {int(dist.loc['ctxm', 'n_low_variance_cells'])} 个、占 "
        f"{_fmt_pct(dist.loc['ctxm', 'share_rows_in_low_variance_cells'])}。"
        "这些 cell 的 cell 内 margin 几乎没有可读剂量，却仍能对原始尺度 OLS "
        "贡献杠杆——所以下面同时报冻结尺度 β 与 cell 内 z 尺度 β。",
        "",
        "## 2. A 轴方向：原始尺度 vs cell 内 z 尺度 vs 群固定效应",
        "",
        "| family | 模型 | n | β | 95% 区间 | Spearman ρ |",
        "|---|---|---|---|---|---|",
    ]
    for key in FAMILY_KEYS:
        for model in ("raw_cell_demeaned", "z_within_cell", "group_fe_raw",
                      "group_fe_z"):
            r = fit_of(key, model)
            lines.append(f"| {dist.loc[key, 'family_label']} | {model} | "
                         f"{int(r.n_rows)} | {_fmt(r.estimate, 4)} | "
                         f"[{_fmt(r.ci_lo, 4)},{_fmt(r.ci_hi, 4)}] | "
                         f"{_fmt(r.spearman_rho, 3)} |")
    lines += [
        "",
        f"- **TEM 的负向在所有尺度上都成立**：原始 β={_fmt(t_raw.estimate, 4)} "
        f"[{_fmt(t_raw.ci_lo, 4)},{_fmt(t_raw.ci_hi, 4)}]，z β="
        f"{_fmt(t_z.estimate, 4)} [{_fmt(t_z.ci_lo, 4)},{_fmt(t_z.ci_hi, 4)}]，"
        f"群固定效应原始 β={_fmt(t_gfe.estimate, 4)} "
        f"[{_fmt(t_gfe.ci_lo, 4)},{_fmt(t_gfe.ci_hi, 4)}]。",
        f"- **CTX-M 的正向只在冻结尺度上出现**：原始 β="
        f"{_fmt(c_raw.estimate, 4)} [{_fmt(c_raw.ci_lo, 4)},"
        f"{_fmt(c_raw.ci_hi, 4)}]，但 cell 内 z β={_fmt(c_z.estimate, 4)} "
        f"[{_fmt(c_z.ci_lo, 4)},{_fmt(c_z.ci_hi, 4)}]；在 cell 去均值之上再加"
        f"群固定效应，原始 β={_fmt(c_gfe.estimate, 4)} "
        f"[{_fmt(c_gfe.ci_lo, 4)},{_fmt(c_gfe.ci_hi, 4)}]、z β="
        f"{_fmt(c_gfz.estimate, 4)} [{_fmt(c_gfz.ci_lo, 4)},"
        f"{_fmt(c_gfz.ci_hi, 4)}]。",
        f"- **SHV 在冻结尺度是 null**（β={_fmt(s_raw.estimate, 4)} "
        f"[{_fmt(s_raw.ci_lo, 4)},{_fmt(s_raw.ci_hi, 4)}]），z 尺度 "
        f"{_fmt(s_z.estimate, 4)} [{_fmt(s_z.ci_lo, 4)},{_fmt(s_z.ci_hi, 4)}]，"
        "不再解读为方向发现。",
        "",
        "### 2.1 按 0.5 的哪一侧分层",
        "",
        "| family | side | n | 原始 β | 95% 区间 | z β | 95% 区间 |",
        "|---|---|---|---|---|---|---|",
    ]
    for _, r in lin[lin.stratum_kind == "margin_side"].iterrows():
        lines.append(f"| {FAMILIES[r.family]['label']} | {r.stratum} | "
                     f"{int(r.n_rows)} | {_fmt(r.raw_beta, 3)} | "
                     f"[{_fmt(r.raw_lo, 3)},{_fmt(r.raw_hi, 3)}] | "
                     f"{_fmt(r.z_beta, 3)} | [{_fmt(r.z_lo, 3)},"
                     f"{_fmt(r.z_hi, 3)}] |")
    lines += [
        "",
        "两侧的符号并不按家族稳定排列（CTX-M/SHV 的下半侧为正、上半侧为负；"
        "TEM 相反），说明「折叠后的 margin」与救援贡献的关系取决于该家族在该"
        "cell 里把哪一类基因组放在哪一侧，而不是一个家族级的固定语义。",
        "",
        "## 3. 关键检验：CTX-M 群内效应是否仍然为正",
        "",
        "| 群 | n_rows | n_genomes | mean margin | mean presence | 耐药率 | "
        "mean rescue | 原始 β | 95% 区间 | z β | 95% 区间 | small-n |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for _, r in c_groups.iterrows():
        lines.append(f"| {r.stratum} | {int(r.n_rows)} | {int(r.n_genomes)} | "
                     f"{_fmt(r.mean_margin, 3)} | {_fmt(r.mean_presence, 3)} | "
                     f"{_fmt_pct(r.resistance_rate)} | {_fmt(r.mean_rescue, 3)} | "
                     f"{_fmt(r.raw_beta, 3)} | [{_fmt(r.raw_lo, 3)},"
                     f"{_fmt(r.raw_hi, 3)}] | {_fmt(r.z_beta, 3)} | "
                     f"[{_fmt(r.z_lo, 3)},{_fmt(r.z_hi, 3)}] | "
                     f"{'是' if r.degenerate_small_n else '否'} |")
    top_blocks = blocks[blocks.family == "ctxm"].reindex(
        blocks[blocks.family == "ctxm"].numerator_contrib.abs()
        .sort_values(ascending=False).index).head(4)
    lines += [
        "",
        f"- **群内效应塌掉**：两个可估群的点估计都是负的"
        f"（CTX-M-1 {_fmt(c_groups[c_groups.stratum == 'CTX-M-1'].raw_beta.iloc[0], 3)}；"
        f"CTX-M-9 {_fmt(c_groups[c_groups.stratum == 'CTX-M-9'].raw_beta.iloc[0], 3)}），"
        f"95% 区间都跨 0；群+cell 双去均值后原始 β="
        f"{_fmt(c_gfe.estimate, 4)} [{_fmt(c_gfe.ci_lo, 4)},"
        f"{_fmt(c_gfe.ci_hi, 4)}]。（对照：未分群的冻结值 "
        f"{_fmt(c_raw.estimate, 4)}。）",
        f"- **精确分解**（cell×群区块）：合并分子 "
        f"{_fmt(c_dec.beta_total, 4)} 的 β 中，区块间项占 "
        f"{_fmt_pct(c_dec.between_block_share)}，区块内项占 "
        f"{_fmt_pct(c_dec.within_block_share)}；区块内 β="
        f"{_fmt(c_dec.beta_within_block, 4)}。即**正号全部来自群×cell 区块之间的"
        "均值差**，区块内部方向为负。",
        f"- **单格留一**：CTX-M 的 7 个 cell 中剔除任一格后 β 符号翻转的有 "
        f"{len(flips)} 个"
        + (f"（{', '.join(flips.excluded_cell.astype(str))}；剔除后 β="
           f"{_fmt(flips.beta_loco.iloc[0], 3)}）" if len(flips) else "")
        + "。原始正号不是 7 格共同支持的剂量关系。",
        "",
        "驱动区块（按对合并分子的贡献绝对值）：",
        "",
        "| cell | 群 | n | 耐药率 | mean margin 残差 | mean rescue 残差 | "
        "分子贡献 | 占合并分子 |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for _, r in top_blocks.iterrows():
        lines.append(f"| {r.cell} | {r.lineage_stratum} | {int(r.n_rows)} | "
                     f"{_fmt_pct(r.resistance_rate)} | "
                     f"{_fmt(r.mean_margin_resid, 4)} | "
                     f"{_fmt(r.mean_rescue_resid, 4)} | "
                     f"{_fmt(r.numerator_contrib, 4)} | "
                     f"{_fmt(r.numerator_share_pct, 1)}% |")
    lines += [
        "",
        "## 4. 对照物：TEM 与 SHV 的子群",
        "",
        "| family | 子群 | n_rows | n_genomes | 原始 β | 95% 区间 | z β | "
        "95% 区间 | small-n |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for key in ("tem", "shv"):
        sub = lin[(lin.family == key) & (lin.stratum_kind == "lineage")]
        for _, r in sub.iterrows():
            lines.append(f"| {FAMILIES[key]['label']} | {r.stratum} | "
                         f"{int(r.n_rows)} | {int(r.n_genomes)} | "
                         f"{_fmt(r.raw_beta, 3)} | [{_fmt(r.raw_lo, 3)},"
                         f"{_fmt(r.raw_hi, 3)}] | {_fmt(r.z_beta, 3)} | "
                         f"[{_fmt(r.z_lo, 3)},{_fmt(r.z_hi, 3)}] | "
                         f"{'是' if r.degenerate_small_n else '否'} |")
    tem_broad = lin[(lin.family == "tem") & (lin.stratum == "broad_spectrum")
                    & (lin.stratum_kind == "lineage")].iloc[0]
    tem_esbl = lin[(lin.family == "tem") & (lin.stratum == "ESBL")
                   & (lin.stratum_kind == "lineage")].iloc[0]
    shv_esbl = lin[(lin.family == "shv") & (lin.stratum == "ESBL")
                   & (lin.stratum_kind == "lineage")].iloc[0]
    lines += [
        "",
        f"- TEM 的负号在其主导类 broad_spectrum 内仍然成立"
        f"（β={_fmt(tem_broad.raw_beta, 3)} "
        f"[{_fmt(tem_broad.raw_lo, 3)},{_fmt(tem_broad.raw_hi, 3)}]），"
        f"ESBL 子群只有 {int(tem_esbl.n_genomes)} 个基因组（"
        f"β={_fmt(tem_esbl.raw_beta, 3)}，区间宽到不可读），不构成对照证据。",
        f"- SHV 唯一指向 CTX-M 方向的子群是 ESBL（n_genomes="
        f"{int(shv_esbl.n_genomes)}，β={_fmt(shv_esbl.raw_beta, 3)} "
        f"[{_fmt(shv_esbl.raw_lo, 3)},{_fmt(shv_esbl.raw_hi, 3)}]），"
        "但区间含 0，只能记为「方向提示、未成立」，不能当作「ESBL 语义」的证据。",
        "",
        "## 5. margin 构成分解：presence 列本身 vs 参考距离",
        "",
        "margin 按定义只含 presence 分数（`|p-0.5|`），所以问题是：家族内「越偏离"
        "参考」是否随 margin 一起变。",
        "",
        "| family | 轴 | n | Spearman ρ | 95% 区间 |",
        "|---|---|---|---|---|",
    ]
    for _, r in ref_corr.iterrows():
        lines.append(f"| {FAMILIES[r.family]['label']} | {r.axis_label} | "
                     f"{int(r.n_rows)} | {_fmt(r.spearman_rho, 3)} | "
                     f"[{_fmt(r.ci_lo, 3)},{_fmt(r.ci_hi, 3)}] |")
    lines += [
        "",
        f"- **CTX-M 内 margin 与参考距离是负相关**（ρ="
        f"{_fmt(c_ref.loc['reference_distance', 'spearman_rho'], 3)}，区间 "
        f"[{_fmt(c_ref.loc['reference_distance', 'ci_lo'], 3)},"
        f"{_fmt(c_ref.loc['reference_distance', 'ci_hi'], 3)}]）：margin 越大，"
        "基因组反而**越接近**参考等位，与「margin 大 = 越偏离参考的 ESBL」的假设"
        "方向相反。",
        f"- 群固定效应联合模型里，margin 的系数 "
        f"{_fmt(c_joint.loc['presence_margin', 'estimate'], 4)} "
        f"[{_fmt(c_joint.loc['presence_margin', 'ci_lo'], 4)},"
        f"{_fmt(c_joint.loc['presence_margin', 'ci_hi'], 4)}]、参考距离的系数 "
        f"{_fmt(c_joint.loc['mean_seqdist', 'estimate'], 4)} "
        f"[{_fmt(c_joint.loc['mean_seqdist', 'ci_lo'], 4)},"
        f"{_fmt(c_joint.loc['mean_seqdist', 'ci_hi'], 4)}]——两侧都跨 0，"
        "即群内既没有 margin 剂量、也没有参考距离剂量。",
        "",
        "### 5.1 margin 五分位桶（cell 内分桶）：margin 是否标记耐药率",
        "",
        "| family | side | bin | n | margin 区间 | presence 均值 | 耐药率 | "
        "cell 去均值 rescue | 95% 区间 |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for key in FAMILY_KEYS:
        for _, r in bins[bins.family == key].iterrows():
            lines.append(f"| {FAMILIES[key]['label']} | {r.margin_side} | "
                         f"{int(r.bin)} | {int(r.n_rows)} | "
                         f"{r.margin_lo:.3f}–{r.margin_hi:.3f} | "
                         f"{r.mean_presence:.3f} | "
                         f"{_fmt_pct(r.resistance_rate)} | "
                         f"{_fmt(r.rescue_mean_resid, 4)} | "
                         f"[{_fmt(r.rescue_ci_lo, 4)},"
                         f"{_fmt(r.rescue_ci_hi, 4)}] |")
    lines += [
        "",
        "### 5.2 逐格 presence AUROC 与 margin 几何",
        "",
        "| family | cell | n | 耐药率 | presence AUROC | margin 均值 | margin sd | "
        "格内 β | 留一后 β | 低方差 |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for _, r in cells.iterrows():
        lines.append(f"| {FAMILIES[r.family]['label']} | {r.cell} | "
                     f"{int(r.n_rows)} | {_fmt_pct(r.resistance_rate)} | "
                     f"{_fmt(r.auroc_presence, 3)} | {r.margin_mean:.3f} | "
                     f"{r.margin_sd:.4f} | {_fmt(r.raw_within_cell_beta, 3)} | "
                     f"{_fmt(r.loco_beta, 3)} | "
                     f"{'是' if r.low_variance_cell else '否'} |")
    lines += [
        "",
        "- presence AUROC 的 cell 级读数（来自既有 delta 表）与 margin 的 cell 级"
        "几何并不一一对应：例如 CTX-M 的 cefotaxime 格 presence AUROC 中上，"
        "但该格正是驱动冻结尺度正号的主区块；presence AUROC 高不等于「presence "
        "分数在格内没有可折叠的变异」。",
        "",
        "## 6. 三选一判定（预先声明的判据，自动生成）",
        "",
        f"**判定：{verdict['verdict']}**",
        "",
        f"判据说明：{verdict['rule']}。",
        "",
        "| 判据 | 阈值 | 实测 | 满足 |",
        "|---|---|---|---|",
        f"| 群内 CTX-M 剂量关系（group-FE z，CI_lo） | > 0 | "
        f"{_fmt(verdict['within_group_z_ci_lo'], 4)} | "
        f"{'是' if verdict['criterion_within_group_z_ci_lo_positive'] else '否'} |",
        f"| margin↔参考距离（ρ，CI_lo） | > 0 | "
        f"{_fmt(verdict['margin_seqdist_ci_lo'], 3)} | "
        f"{'是' if verdict['criterion_margin_seqdist_rho_ci_lo_positive'] else '否'} |",
        f"| 替代来源已量化（区块间占比≥50% 且区块内 β≤0，或留一翻号≥1） | "
        f"是 | 区块间 {_fmt_pct(verdict['between_block_share'])}、区块内 β="
        f"{_fmt(verdict['within_block_beta'], 4)}、留一翻号 "
        f"{verdict['loco_flip_count']} | "
        f"{'是' if verdict['criterion_alternative_quantified'] else '否'} |",
        "",
        "### 6.1 支持判定的证据数字",
        "",
    ]
    if verdict["verdict"] == "SEMANTIC_DRIFT_NOT_SUPPORTED":
        lines += [
            f"1. **群内不成立**：CTX-M 群内（group FE）z β="
            f"{_fmt(c_gfz.estimate, 4)} [{_fmt(c_gfz.ci_lo, 4)},"
            f"{_fmt(c_gfz.ci_hi, 4)}]、原始 β={_fmt(c_gfe.estimate, 4)} "
            f"[{_fmt(c_gfe.ci_lo, 4)},{_fmt(c_gfe.ci_hi, 4)}]；两个可估群的点估计"
            f"均为负（{_fmt(c_groups[c_groups.stratum == 'CTX-M-1'].raw_beta.iloc[0], 3)}"
            f" / {_fmt(c_groups[c_groups.stratum == 'CTX-M-9'].raw_beta.iloc[0], 3)}）。",
            f"2. **假设方向反了**：CTX-M 内 margin 与参考距离 ρ="
            f"{_fmt(c_ref.loc['reference_distance', 'spearman_rho'], 3)} "
            f"[{_fmt(c_ref.loc['reference_distance', 'ci_lo'], 3)},"
            f"{_fmt(c_ref.loc['reference_distance', 'ci_hi'], 3)}]，margin 越大越"
            "接近参考，而不是越偏离。",
            f"3. **替代来源可量化**：cell×群区块间项占合并分子的 "
            f"{_fmt_pct(c_dec.between_block_share)}，区块内项占 "
            f"{_fmt_pct(c_dec.within_block_share)}（区块内 β="
            f"{_fmt(c_dec.beta_within_block, 4)}）；剔除 "
            f"{flips.excluded_cell.iloc[0] if len(flips) else 'NA'} 格后 β 从 "
            f"{_fmt(c_dec.beta_total, 4)} 变为 "
            f"{_fmt(flips.beta_loco.iloc[0], 3) if len(flips) else 'NA'}。",
            "4. 因此 CTX-M 的 A 轴正号**不能**读成「margin 在 ESBL 全功能家族里"
            "改指参考发散度」；它更像是群×cell 组成差异（外加减杠杆的尺度效应）"
            "的合并产物。**这不改写预注册的 SIGNAL 判定**，只是给该判定加一条"
            "描述性限定：该信号不是群内剂量关系。",
        ]
    elif verdict["verdict"] == "SEMANTIC_DRIFT_SUPPORTED":
        lines += [
            "群内 z 斜率区间不含 0，且 margin 与参考距离同向：假设所要求的两个"
            "条件同时成立；仍须按小样本与非独立性降权解读。",
        ]
    else:
        lines += [
            "分层样本不足以判定：最大群之外的可用群不足两个，或群内区间不可估；"
            "本报告只报描述性数字，不给出语义结论。",
        ]
    lines += [
        "",
        "## 7. 限制",
        "",
    ]
    for c in stats["caveats"]:
        lines.append("- " + c)
    lines += [
        "- 参考距离用 `mean_seqdist`（既有面里的参考距离列），它本身是冻结协议"
        "的产物，不是本报告新算的；`mean_n_mut` 是旧轴，二者在 CTX-M 内高度相关，"
        "不作为独立证据。",
        "- 群固定效应只吸收群级均值，不吸收群×cell 的交互；因此 3 节的区块分解"
        "是必要的补充，而不是重复。",
        "- 本报告不做等位功能→表型的因果推断，也不对 CTX-M 群结构作谱系确认",
        "（该轴在预注册时已降级为 descriptive）。",
        "",
        "## 8. 产物",
        "",
        "| 文件 | 内容 |",
        "|---|---|",
        "| `per_genome_annotated.csv` | 三家族 half1 logreg 逐行标注（margin、"
        "side、群、cell 内 z、cell margin 离散度、低方差标记） |",
        "| `lineage_group_breakdown.csv` | 家族 / 0.5 侧 / 谱系群的样本量与"
        "原始、z 两套 β |",
        "| `axis_fits.csv` | 家族级四套拟合（原始、z、群 FE 原始、群 FE z）"
        "及分侧拟合 |",
        "| `block_decomposition.csv` | 每家族 cell×群区块的精确 between/within "
        "分解 |",
        "| `block_contributions.csv` | 每个 cell×群区块对合并分子的贡献 |",
        "| `leave_one_cell_out.csv` | 逐 cell 留一的 β 与翻号标记 |",
        "| `margin_bins.csv` | cell 内 margin 五分位的耐药率与 cell 去均值救援 |",
        "| `cells_annotated.csv` | 逐格 presence/embedding AUROC、margin 几何、"
        "格内 β、留一 β |",
        "| `fig_ctxm_axis_semantics.png` | presence 分布、margin 分布、分层 β 森林图"
        f"（{'已生成' if figure_made else 'matplotlib 不可用，未生成'}） |",
        "| `provenance.json` | 输入/输出 sha256、锚点、参数、判定与红线 |",
        "",
        "每个产物带 `.sha256` sidecar；本脚本只写 "
        "`results/ctxm_axis_semantics/`。",
        "",
        "---",
        "",
        f"生成：`experiments/ctxm_axis_semantics.py`，"
        f"{stats['generated_at']}；descriptive 定位，未做 git commit/push。",
    ]
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------


def make_figure(frames: dict, stats: dict, path: Path) -> bool:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return False
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4))
    colors = {"ctxm": "tab:red", "shv": "tab:blue", "tem": "tab:green"}
    bins = np.linspace(0.0, 1.0, 21)
    for key in FAMILY_KEYS:
        fr = frames[key]
        axes[0].hist(fr.score_presence, bins=bins, density=True, alpha=0.45,
                     color=colors[key], label=FAMILIES[key]["label"])
        axes[1].hist(fr.presence_margin, bins=np.linspace(0.0, 0.5, 21),
                     density=True, alpha=0.45, color=colors[key],
                     label=FAMILIES[key]["label"])
    axes[0].axvline(0.5, ls="--", c="k", lw=1)
    axes[0].set_xlabel("score_presence (signed)")
    axes[0].set_ylabel("density")
    axes[0].set_title("signed presence score by family")
    axes[0].legend(fontsize=7)
    axes[1].set_xlabel("presence_margin = |p - 0.5|")
    axes[1].set_title("the unsigned axis A")
    axes[1].legend(fontsize=7)

    fits = stats["axis_fits"]
    rows = []
    for key in FAMILY_KEYS:
        for model, label in (("raw_cell_demeaned", "raw"),
                             ("group_fe_raw", "group FE")):
            r = fits[(fits.family == key) & (fits.model == model)]
            if len(r):
                rows.append((f"{FAMILIES[key]['label']} {label}",
                             r.iloc[0].estimate, r.iloc[0].ci_lo,
                             r.iloc[0].ci_hi, colors[key]))
    lin = stats["lineage_breakdown"]
    for _, r in lin[(lin.family == "ctxm")
                    & (lin.stratum_kind == "lineage")].iterrows():
        if int(r.n_rows) >= 20:
            rows.append((f"CTX-M {r.stratum}", r.raw_beta, r.raw_lo,
                         r.raw_hi, colors["ctxm"]))
    ax = axes[2]
    for i, (label, est, lo, hi, colour) in enumerate(rows):
        ax.errorbar(est, i, xerr=[[max(0, est - lo)], [max(0, hi - est)]],
                    fmt="o", color=colour, capsize=3, ms=5)
        ax.text(lo, i + 0.18, label, fontsize=6.2, color=colour, ha="left")
    ax.axvline(0.0, ls="--", c="grey", lw=0.9)
    ax.set_yticks([])
    ax.set_xlabel("cell-demeaned slope (rescue per margin unit)")
    ax.set_title("raw-scale slope, descriptive 95% intervals")
    fig.subplots_adjust(left=0.06, right=0.99, top=0.90, bottom=0.16,
                        wspace=0.20)
    fig.savefig(path, dpi=160)
    plt.close(fig)
    return True


# ---------------------------------------------------------------------------
# Products
# ---------------------------------------------------------------------------


def per_genome_table(frames: dict) -> pd.DataFrame:
    cols = ["family", "family_label", "cell", "species", "drug", "genome_id",
            "y", "score_presence", "score_embedding", "rescue_contrib",
            "presence_margin", "margin_side", "lineage_stratum",
            "margin_z_cell", "rescue_z_cell", "cell_margin_sd",
            "cell_margin_iqr", "low_variance_cell", "mean_n_mut",
            "mean_seqdist", "mean_oov_frac"]
    out = pd.concat([frames[k][cols] for k in FAMILY_KEYS], ignore_index=True)
    out["descriptive"] = True
    return out.sort_values(["family", "cell", "genome_id"]).reset_index(
        drop=True)


def product_paths(out_dir: Path) -> dict[str, Path]:
    return {
        "report": out_dir / "report.md",
        "per_genome": out_dir / "per_genome_annotated.csv",
        "lineage_group_breakdown": out_dir / "lineage_group_breakdown.csv",
        "axis_fits": out_dir / "axis_fits.csv",
        "block_decomposition": out_dir / "block_decomposition.csv",
        "block_contributions": out_dir / "block_contributions.csv",
        "leave_one_cell_out": out_dir / "leave_one_cell_out.csv",
        "margin_bins": out_dir / "margin_bins.csv",
        "cells_annotated": out_dir / "cells_annotated.csv",
        "figure": out_dir / "fig_ctxm_axis_semantics.png",
        "provenance": out_dir / "provenance.json",
    }


def write_products(out_dir: Path, frames: dict, stats: dict,
                   date_str: str, write_sidecar_files: bool = True,
                   mode: str = "real") -> dict[str, Path]:
    paths = product_paths(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    per_genome_table(frames).round({
        "score_presence": 6, "score_embedding": 6, "rescue_contrib": 6,
        "presence_margin": 6, "margin_z_cell": 6, "rescue_z_cell": 6,
        "cell_margin_sd": 6, "cell_margin_iqr": 6}).to_csv(
            paths["per_genome"], index=False)
    stats["lineage_breakdown"].to_csv(paths["lineage_group_breakdown"],
                                      index=False)
    stats["axis_fits"].to_csv(paths["axis_fits"], index=False)
    stats["block_decomposition"].to_csv(paths["block_decomposition"],
                                        index=False)
    stats["block_contributions"].to_csv(paths["block_contributions"],
                                        index=False)
    stats["leave_one_cell_out"].to_csv(paths["leave_one_cell_out"],
                                       index=False)
    stats["margin_bins"].to_csv(paths["margin_bins"], index=False)
    stats["cells_annotated"].to_csv(paths["cells_annotated"], index=False)

    fig_made = make_figure(frames, stats, paths["figure"])
    if not fig_made and paths["figure"].exists():
        paths["figure"].unlink()
    paths["report"].write_text(build_report(stats, date_str, fig_made),
                               encoding="utf-8")

    inputs = {}
    for p in (SHV_CTXM_FACE, TEM_FACE, SHV_CTXM_FITS, TEM_FITS,
              CTXM_PROVENANCE, INVENTORY, CTXM_DELTA, SHV_DELTA, TEM_DELTA,
              Path(__file__).resolve()):
        if Path(p).is_file():
            inputs[str(Path(p).resolve().relative_to(REPO))] = sha256_file(
                Path(p))
    payload = {
        "generated_by": "experiments/ctxm_axis_semantics.py",
        "generated_at": stats["generated_at"],
        "mode": mode,
        "positioning": stats["positioning"],
        "interpretation": "descriptive; no new model, no preregistered "
                          "criterion changed, no stored verdict rewritten",
        "parameters": stats["parameters"],
        "anchors": stats["anchors"],
        "n_anchors": len(stats["anchors"]),
        "n_anchors_pass": sum(1 for c in stats["anchors"] if c["pass"]),
        "family_distribution": stats["family_distribution"].to_dict(
            orient="records"),
        "verdict": stats["verdict"],
        "ctxm_group_stats": stats["ctxm_group_stats"],
        "reference_correlations": stats["reference_correlations"].to_dict(
            orient="records"),
        "joint_models": stats["joint_models"].to_dict(orient="records"),
        "caveats": stats["caveats"],
        "inputs_sha256": inputs,
        "outputs": {},
        "red_lines": {
            "existing_results": "read-only; only results/ctxm_axis_semantics "
                                "is written",
            "git_commit_push": "not performed",
            "test_ci_hygiene": "untouched; tests run the script via subprocess",
            "new_models": "none trained",
            "large_files_in_git": "none; results/ is gitignored",
        },
    }
    products = [paths[k] for k in ("report", "per_genome",
                                   "lineage_group_breakdown", "axis_fits",
                                   "block_decomposition", "block_contributions",
                                   "leave_one_cell_out", "margin_bins",
                                   "cells_annotated")]
    if fig_made:
        products.append(paths["figure"])
    payload["outputs"] = {p.name: sha256_file(p) for p in products}
    paths["provenance"].write_text(
        json.dumps(payload, indent=2, ensure_ascii=False) + "\n")
    if write_sidecar_files:
        dose_module().write_sidecars(products + [paths["provenance"]])
    return {k: v for k, v in paths.items() if v.exists()}


# ---------------------------------------------------------------------------
# Dry run (synthetic in-memory faces; no artifact read)
# ---------------------------------------------------------------------------


def derive_face(sub: pd.DataFrame, key: str) -> pd.DataFrame:
    """Attach the derived axis columns to one family's stored-shape face."""
    cfg = FAMILIES[key]
    sub = sub[(sub.model == "logreg") & (sub.half == 1)].copy()
    sub["family"] = key
    sub["family_label"] = cfg["label"]
    sub["lineage_stratum"] = sub[cfg["class_col"]].astype(str)
    sub["presence_margin"] = presence_margin(sub.score_presence)
    sub["margin_side"] = margin_side(sub.score_presence)
    sub["margin_z_cell"] = within_group_z(
        sub.presence_margin.to_numpy(dtype=float), sub.cell.to_numpy())
    sub["rescue_z_cell"] = within_group_z(
        sub.rescue_contrib.to_numpy(dtype=float), sub.cell.to_numpy())
    sd = sub.groupby("cell").presence_margin.transform("std").fillna(0.0)
    iqr = sub.groupby("cell").presence_margin.transform(
        lambda s: float(s.quantile(0.75) - s.quantile(0.25)))
    sub["cell_margin_sd"] = sd
    sub["cell_margin_iqr"] = iqr
    sub["low_variance_cell"] = sd < LOW_VARIANCE_SD
    return sub.reset_index(drop=True)


def _synthetic_faces(n_genomes: int = 150, seed: int = 0) -> dict:
    """Synthetic faces with a planted Simpson structure for the CTX-M arm."""
    rng = np.random.default_rng(seed)
    cells = [f"Escherichia coli|drug{i}" for i in range(6)]
    groups = {"ctxm": ["CTX-M-1", "CTX-M-9", "none"],
              "shv": ["broad_spectrum", "ESBL", "none"],
              "tem": ["broad_spectrum", "IRT", "ESBL"]}
    frames = {}
    for fi, key in enumerate(FAMILY_KEYS):
        rows = []
        grp_of = {}
        for i in range(n_genomes):
            gid = f"syn{key}{i:04d}"
            grp_of[gid] = groups[key][i % len(groups[key])]
            for c in cells:
                true_rescue = rng.normal(0.0, 0.25)
                if key == "ctxm" and grp_of[gid] == "CTX-M-9":
                    true_rescue += 0.35
                if key == "ctxm" and grp_of[gid] == "CTX-M-1":
                    true_rescue -= 0.30
                pres = float(rng.uniform(0.0, 1.0)) if key != "ctxm" \
                    else float(rng.uniform(0.01, 0.45))
                rows.append({
                    "cell": c, "species": "Escherichia coli",
                    "drug": c.split("|")[1], "model": "logreg",
                    "genome_id": gid, "half": 1,
                    "y": int(rng.integers(0, 2)),
                    "score_presence": pres,
                    "score_embedding": float(np.clip(
                        pres + rng.normal(0, 0.25), 0.0, 1.0)),
                    "rescue_contrib": float(true_rescue),
                    "lineage_class": grp_of[gid],
                    "tem_lineage_class": grp_of[gid],
                    "mean_n_mut": float(rng.integers(0, 4)),
                    "mean_seqdist": float(rng.uniform(0.0, 1.0)),
                    "mean_oov_frac": float(rng.uniform(0.0, 1.0)),
                    "canonical_status": "canonical",
                    "arm_key": key,
                })
        frames[key] = derive_face(pd.DataFrame(rows), key)
    return frames


def run_dry_run(args) -> int:
    frames = _synthetic_faces()
    checks = [{"check": "dry_run_synthetic_face", "expected": "synthetic",
               "actual": "synthetic", "pass": True,
               "note": "dry-run: no artifact read, no real association"}]
    stats = build_stats(frames, {
        "n_labeled_alleles": 0, "n_numbered_inventory_calls": 0,
        "n_bare_family_calls": 0, "n_genomes_mapped": 0,
        "alignment_mismatches": 0, "parse_source": "dry-run synthetic"}, checks)
    tmp = Path(tempfile.mkdtemp(prefix="ctxm_semantics_dry_"))
    out_dir = tmp / "out"
    products = write_products(out_dir, frames, stats,
                              str(pd.Timestamp.now().date()),
                              mode="dry_run")
    print(f"DRY-RUN OK verdict={stats['verdict']['verdict']} "
          f"products={len(products)} out={out_dir}")
    return 0


# ---------------------------------------------------------------------------
# Real run
# ---------------------------------------------------------------------------


def check_overwrite_safety(paths: dict[str, Path]) -> list[str]:
    return [str(p.relative_to(REPO)) if p.is_relative_to(REPO) else str(p)
            for p in paths.values() if p.exists()]


def run_real(args) -> int:
    for p in (SHV_CTXM_FACE, TEM_FACE, SHV_CTXM_FITS, TEM_FITS,
              CTXM_PROVENANCE, INVENTORY):
        if not p.is_file():
            die("missing read-only input: " + str(p))
    frames = load_faces()
    genome_group, group_stats = load_ctxm_group_map()
    apply_ctxm_groups(frames, genome_group)
    checks = anchors(frames, group_stats)
    if not all(c["pass"] for c in checks):
        raise SystemExit("fail-closed anchor(s) FAILED — nothing written")

    stats = build_stats(frames, group_stats, checks)
    paths = product_paths(args.out_dir)
    conflicts = check_overwrite_safety(paths)
    if conflicts and not args.allow_overwrite:
        raise SystemExit(f"refusing to overwrite existing products: {conflicts}")

    date_str = args.date or str(datetime.now().date())
    products = write_products(args.out_dir, frames, stats, date_str)
    print(f"[ctxm-semantics] anchors {len(checks)}/{len(checks)} PASS")
    print(f"[ctxm-semantics] verdict={stats['verdict']['verdict']}")
    for k, v in stats["verdict"].items():
        if k in ("verdict", "rule", "descriptive"):
            continue
        print(f"  {k}: {v}")
    print(f"[ctxm-semantics] wrote {len(products)} products to {args.out_dir}")
    for p in products.values():
        print("  " + p.name + "  " + sha256_file(p)[:16] + "…")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--date", default=None,
                    help="report date stamp (YYYY-MM-DD)")
    ap.add_argument("--self-check", action="store_true",
                    help="pure-logic checks on synthetic data; reads no artifact")
    ap.add_argument("--dry-run", action="store_true",
                    help="full write path on a synthetic in-memory face")
    ap.add_argument("--allow-overwrite", action="store_true",
                    help="explicitly allow rewriting existing products")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()
    if args.dry_run:
        return run_dry_run(args)
    if args.out_dir.resolve() != OUT_DIR.resolve():
        die("refusing to write outside results/ctxm_axis_semantics: "
            + str(args.out_dir))
    return run_real(args)


if __name__ == "__main__":
    raise SystemExit(main())
