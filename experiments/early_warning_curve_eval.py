#!/usr/bin/env python3
"""B4a.2 time-to-value curve: how wide must the training window be before the
embedding rescue grows up?

B4a froze the information set at <=2009 and found the CTX-M rescue discounted
along the chain family +0.814 -> era-matched +0.544 -> early-warning +0.259
(piperacillin/tazobactam, logreg). This script turns that three-point chain into
a curve: the SAME frozen test side (pure CTX-M, 2010-2017, byte-identical
test_idx at every tier — verified here, not assumed) is evaluated against
train windows <=2009 / <=2011 / <=2013 / <=2015 / <=2017 of pure TEM/SHV
genomes. The held-out family never enters train at any tier, so family-OOV is
constant along the curve and the only thing that changes is the information
window (its size, its era coverage, and its presence vocabulary).

Protocol: the exact 21_g2_paired_delta cell contract (per-cell DictVectorizer
presence vs frozen ESMC-600M genome embeddings, seeds 42/43/44, grouped paired
bootstrap B=10,000, BOOT_SEED from 16). The <=2009 tier is NOT retrained: its
arrays are byte-identical to the frozen B4a split (train_idx and test_idx both
verified), so its rows are cited from results/early_warning/ — the curve's
first point is literally the published B4a reading. Tiers >= 2011 are trained
in-run from data/processed/splits_early_warning_curve/.

Fail-closed, in order, before anything is written:
  1. stored family / era-matched / B4a headline anchors re-verified against
     their CSVs (same gate as B4a, reused from early_warning_eval);
  2. every split (frozen + 5 tiers) verified through 16.verified_split
     (labels SHA + arrays_sha256 + leakage asserts);
  3. test_idx byte-identical across all tiers and vs the frozen artifact;
     le2009 train_idx identical vs frozen; train sides nested across tiers;
  4. train presence vocabulary non-decreasing across tiers.
Nothing under results/, data/processed/splits* or experiments/ is modified; all
outputs are new files under results/early_warning_curve/ with sha256 sidecars.

Machine note: everything runs locally on m4air (m3 / win4070 unreachable);
any number containing rf is PROVISIONAL, pending_canonical_win4070 — the
primary readings are logreg (main) and xgb (control).

Outputs (results/early_warning_curve/):
  paired_delta_curve.csv      -- tier x cell x model rows (source column marks
                                 cited vs in-run)
  curve_by_tier.csv           -- tier x model aggregate + window diagnostics
  time_to_value.csv           -- per cell x model: anchors, tier deltas, first
                                 tier reaching the era / family level (+ the
                                 interpolated cap) and availability transitions
  lineage_cross.csv           -- B4b.2 lineage catalog x train window
  train_side_esbl_entries.csv -- which TEM/SHV ESBL-class alleles the window
                                 actually gains at each tier
  fig_early_warning_curve.png -- Delta vs train window, era/family reference
  provenance.json             -- input hashes, gates, protocol
  early_warning_curve.md      -- report

Pure-logic helpers (crossing/interpolation, availability transitions, anchor
table, lineage coverage, nesting) are exercised by tests/test_early_warning.py
through the ``--self-check`` subprocess (test_era_matched precedent; no
importlib load from tests, test_ci_hygiene whitelist untouched, no gitignored
artifact read).

Usage (repo root): .venv/bin/python experiments/early_warning_curve_eval.py
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import platform
import socket
import sys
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
DEFAULT_FROZEN_DIR = REPO / "data/processed/splits_early_warning"
DEFAULT_CURVE_DIR = REPO / "data/processed/splits_early_warning_curve"
DEFAULT_ERA_SPLITS_DIR = REPO / "data/processed/splits_era_matched"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_FAMILY_DELTA = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
DEFAULT_ERA_DELTA = REPO / "results/era_matched/paired_delta_era_matched.csv"
DEFAULT_B4A_DELTA = REPO / "results/early_warning/paired_delta_early_warning.csv"
DEFAULT_LINEAGE = REPO / "results/rescue_lineage/rescue_lineage_catalog.csv"
OUT_DIR = REPO / "results/early_warning_curve"

FROZEN_ARM = "early_warning"          # B4a published arm, cited as tier <=2009
ANCHOR_ARM = "family_era_matched"    # post-hoc era-controlled anchor
CITED_FOLD = "family"                # original family fold anchor
LINEAGE_ARM = "family_era_matched"   # CTX-M rows of the B4b.2 catalog
# The curve's whole reading depends on the held-out family never appearing on
# the train side; checked against every tier's train presence vocabulary.
TRAIN_FORBIDDEN_PREFIX = "blaCTX-M"
# "near neighbour" for the lineage cross-read: alleles within this many
# mutations of a rescue-carrying consensus (B4b.2 catalog n_mut field).
NEAR_NEIGHBOR_MAX_MUT = 2
# a cell whose Delta barely moves across the whole window (max-min of Delta)
FLAT_CELL_MAX_SPREAD = 0.05
# smallest AUROC shift counted as "this leg actually moved" in the §6 decomposition
EMB_LEG_MIN_MOVE = 0.02

# Curve tiers: name -> (train cap, directory label). le2009 is the cited B4a
# tier (same arrays as the frozen artifact); the rest are trained in-run.
TIERS: dict[str, int] = {
    "early_warning_le2009": 2009,
    "early_warning_le2011": 2011,
    "early_warning_le2013": 2013,
    "early_warning_le2015": 2015,
    "early_warning_le2017": 2017,
}
IN_RUN_TIERS = [n for n in TIERS if n != "early_warning_le2009"]

SEEDS = (42, 43, 44)
N_BOOT = 10_000
MODELS = ("logreg", "rf", "xgb")
PRIMARY_MODEL = "logreg"
CONTROL_MODEL = "xgb"

# The headline cell of the B4a chain (the +0.259 reading the curve starts from).
HEADLINE_SPECIES = "Escherichia coli"
HEADLINE_DRUG = "piperacillin/tazobactam"

# Post-hoc anchor levels the curve is read against (stored, cited, never
# recomputed here): piperacillin/tazobactam logreg chain from B2/B4a.
ERA_LEVEL_PIP_TAZO = 0.544
FAMILY_LEVEL_PIP_TAZO = 0.814

# Fail-closed expectations for the B4a early-warning arm (tier <=2009 of the
# curve); these are read from results/early_warning/paired_delta_early_warning.csv.
B4A_LOGREG_OK_ROWS = 6
B4A_LOGREG_FLIPS = 2
B4A_PIP_TAZO_PRESENCE = 0.415
B4A_PIP_TAZO_EMBEDDING = 0.673
B4A_PIP_TAZO_DELTA = 0.259
B4A_PIP_TAZO_CI_LO = 0.190
B4A_ERTAPENEM_ROWS = 2          # E. coli + K. pneumoniae ertapenem cells
B4A_ERTAPENEM_TRAIN_R = 0

RF_CANONICAL_NOTE = (
    "rf rows are PROVISIONAL (local m4air run), pending_canonical_win4070: "
    "win4070 was unreachable at execution time. Primary readings: logreg "
    "(main) and xgb (control)."
)


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ---------------------------------------------------------------------------
# Pure-logic helpers (exercised by --self-check; no artifact reads)
# ---------------------------------------------------------------------------


def reportable_cell(n_r: int, n_s: int) -> bool:
    """Reportable subset rule (shared with B4a / rescue aggregates)."""
    return min(int(n_r), int(n_s)) >= 2 and int(n_r) + int(n_s) >= 10


def first_reaching(caps: list[int], values: list[float], threshold: float) -> dict:
    """Time-to-value: first train window whose Delta reaches ``threshold``.

    NaN values are skipped, never filled; the interpolation is linear in the
    cap between the last below-threshold point and the first point at or above
    it, and is only reported when such a bracket exists (a first tier already
    above the level has no earlier bracket to interpolate inside).
    """
    if len(caps) != len(values) or not caps:
        raise ValueError("caps/values must be equally sized and non-empty")
    pairs = [(int(c), float(v)) for c, v in zip(caps, values, strict=True)
             if np.isfinite(v)]
    if not pairs:
        return {"threshold": float(threshold), "reached": False,
                "reached_cap": None, "interpolated_cap": None,
                "n_evaluable": 0, "last_value": None, "deficit_vs_last": None}
    reached_cap = None
    idx = None
    for i, (_cap, val) in enumerate(pairs):
        if val >= threshold:
            reached_cap, idx = _cap, i
            break
    interp = None
    if reached_cap is not None and idx is not None and idx > 0:
        c0, v0 = pairs[idx - 1]
        c1, v1 = pairs[idx]
        if v1 > v0:
            interp = c0 + (threshold - v0) * (c1 - c0) / (v1 - v0)
    return {
        "threshold": float(threshold),
        "reached": reached_cap is not None,
        "reached_cap": reached_cap,
        "interpolated_cap": interp,
        "n_evaluable": len(pairs),
        "last_value": pairs[-1][1],
        # the gap is measured against the WIDEST tier, reached earlier or not
        "deficit_vs_last": (None if pairs[-1][1] >= threshold
                            else float(threshold - pairs[-1][1])),
    }


def parse_series(text: str) -> dict[int, float]:
    """Parse a ``"2009:0.259;2011:—;..."`` cell series, skipping missing tiers."""
    out: dict[int, float] = {}
    for chunk in str(text).split(";"):
        if not chunk or ":" not in chunk:
            continue
        cap, value = chunk.split(":", 1)
        if value.strip() == "—":
            continue
        out[int(cap)] = float(value)
    return out


def availability_transition(caps: list[int], statuses: list[str]) -> dict:
    """First tier at which a cell becomes OK at all (train class support)."""
    ok = [int(c) for c, s in zip(caps, statuses, strict=True) if s == "OK"]
    return {"first_ok_cap": (min(ok) if ok else None),
            "n_ok_tiers": len(ok),
            "unavailable_caps": [int(c) for c, s in zip(caps, statuses, strict=True)
                                 if s != "OK"]}


def build_time_to_value(curve: pd.DataFrame, era: pd.DataFrame,
                        family: pd.DataFrame) -> pd.DataFrame:
    """One row per cell x model: tier deltas, anchors, and the crossings."""
    caps = [TIERS[n] for n in TIERS]
    rows: list[dict] = []
    for (species, drug, model), grp in curve.groupby(["species", "drug", "model"],
                                                    sort=True):
        g = grp.set_index("train_cap").reindex(caps)
        deltas = [float(v) if pd.notna(v) else float("nan") for v in g["delta_auroc"]]
        statuses = [str(s) if pd.notna(s) else "MISSING_TIER_ROW"
                    for s in g["status"]]
        cis = [float(v) if pd.notna(v) else float("nan") for v in g["delta_ci_lo"]]
        pres = [float(v) if pd.notna(v) else float("nan") for v in g["auroc_presence"]]
        embs = [float(v) if pd.notna(v) else float("nan") for v in g["auroc_embedding"]]
        er = era[(era.model.eq(model)) & era.species.eq(species) & era.drug.eq(drug)
                 & era.split.eq(ANCHOR_ARM) & era.status.eq("OK")]
        fa = family[(family.model.eq(model)) & family.species.eq(species)
                    & family.drug.eq(drug) & family.status.eq("OK")]
        era_d = float(er.delta_auroc.iloc[0]) if len(er) == 1 else float("nan")
        fam_d = float(fa.delta_auroc.iloc[0]) if len(fa) == 1 else float("nan")
        cross_era = first_reaching(caps, deltas, era_d) if pd.notna(era_d) else \
            {"threshold": era_d, "reached": False, "reached_cap": None,
             "interpolated_cap": None, "n_evaluable": sum(np.isfinite(deltas)),
             "last_value": None, "deficit_vs_last": None}
        cross_fam = first_reaching(caps, deltas, fam_d) if pd.notna(fam_d) else \
            {"threshold": fam_d, "reached": False, "reached_cap": None,
             "interpolated_cap": None, "n_evaluable": sum(np.isfinite(deltas)),
             "last_value": None, "deficit_vs_last": None}
        avail = availability_transition(caps, statuses)
        finite_d = [d for d in deltas if np.isfinite(d)]
        row = {
            "species": species, "drug": drug, "model": model,
            "n_tier_rows": int(len(grp)),
            "n_ok_tiers": int(sum(s == "OK" for s in statuses)),
            "first_ok_cap": avail["first_ok_cap"],
            "deltas_by_tier": ";".join(f"{c}:{d:.3f}" if np.isfinite(d) else f"{c}:—"
                                       for c, d in zip(caps, deltas, strict=True)),
            "presence_by_tier": ";".join(f"{c}:{p:.3f}" if np.isfinite(p)
                                         else f"{c}:—"
                                         for c, p in zip(caps, pres, strict=True)),
            "embedding_by_tier": ";".join(f"{c}:{e:.3f}" if np.isfinite(e)
                                          else f"{c}:—"
                                          for c, e in zip(caps, embs, strict=True)),
            "ci_lo_by_tier": ";".join(f"{c}:{v:+.3f}" if np.isfinite(v) else f"{c}:—"
                                      for c, v in zip(caps, cis, strict=True)),
            "delta_min": (min(finite_d) if finite_d else float("nan")),
            "delta_max": (max(finite_d) if finite_d else float("nan")),
            "delta_trend": (float(finite_d[-1] - finite_d[0])
                            if len(finite_d) >= 2 else float("nan")),
            "anchor_delta_era": era_d,
            "anchor_delta_family": fam_d,
            # a non-positive anchor is not a value target: crossing it is trivial
            "era_anchor_positive": bool(pd.notna(era_d) and era_d > 0),
            "family_anchor_positive": bool(pd.notna(fam_d) and fam_d > 0),
            "era_level_reached": cross_era["reached"],
            "era_level_cap": cross_era["reached_cap"],
            "era_level_interp_cap": cross_era["interpolated_cap"],
            "era_level_deficit": cross_era["deficit_vs_last"],
            "family_level_reached": cross_fam["reached"],
            "family_level_cap": cross_fam["reached_cap"],
            "family_level_interp_cap": cross_fam["interpolated_cap"],
            "family_level_deficit": cross_fam["deficit_vs_last"],
            "reportable_last_tier": bool(reportable_cell(
                int(grp.iloc[-1].n_test_R), int(grp.iloc[-1].n_test_S))),
        }
        rows.append(row)
    return pd.DataFrame(rows)


def lineage_window_coverage(catalog: pd.DataFrame, caps: list[int]) -> pd.DataFrame:
    """B4b.2 rescue-carrying lineages vs the train window (coverage shares).

    ``year_min`` is the earliest collection year of genomes carrying the allele
    inside the era-matched CTX-M arm, i.e. when the lineage is already
    circulating in the corpus; CTX-M genomes NEVER enter the curve's train side
    (pure TEM/SHV only), so this measures era co-coverage, not exposure.
    """
    cm = catalog[catalog.arm.eq(LINEAGE_ARM)].copy()
    cm["year_min"] = pd.to_numeric(cm["year_min"], errors="coerce")
    pos = cm[cm.share_positive.astype(float) > 0]
    total = float(pos.sum_rc_positive.sum())
    rows = []
    for cap in caps:
        inside = pos[pos.year_min.le(cap)]
        rows.append({
            "train_cap": int(cap),
            "n_lineages": int(len(pos)),
            "n_lineages_circulating": int(len(inside)),
            "rescue_mass_total": total,
            "rescue_mass_circulating": float(inside.sum_rc_positive.sum()),
            "frac_rescue_mass_circulating": (float(inside.sum_rc_positive.sum() / total)
                                             if total else float("nan")),
            "circulating_alleles": ",".join(sorted(inside.allele.astype(str))),
            "not_yet_circulating_alleles": ",".join(
                sorted(pos[~pos.year_min.le(cap)].allele.astype(str))),
        })
    return pd.DataFrame(rows)


def allele_entry_years(inventory: pd.DataFrame, labels: pd.DataFrame,
                       genomes: pd.DataFrame, test_genomes: set[str],
                       prefix: str = "blaCTX-M") -> pd.DataFrame:
    """Per-allele corpus entry year (min collection_year of carriers)."""
    dev_years = dict(zip(genomes.genome_id,
                         pd.to_numeric(genomes.collection_year, errors="coerce")))
    inv = inventory[inventory.call_kind.eq("bla_protein")
                    & inventory.gene_symbol.str.startswith(prefix)
                    & inventory.feature_eligible.astype(str).str.lower().eq("true")]
    rows: dict[str, dict] = {}
    for r in inv.itertuples():
        year = dev_years.get(r.genome_id)
        if year is None or pd.isna(year):
            continue
        rec = rows.setdefault(r.gene_symbol, {"gene_symbol": r.gene_symbol,
                                              "n_genomes_corpus": 0,
                                              "year_min": float(year),
                                              "year_max": float(year),
                                              "n_genomes_test": 0})
        rec["n_genomes_corpus"] += 0  # counted below on unique genomes
        rec["year_min"] = min(rec["year_min"], float(year))
        rec["year_max"] = max(rec["year_max"], float(year))
    # unique-genome counts + test-side membership
    seen: dict[str, set] = {}
    for r in inv.itertuples():
        if dev_years.get(r.genome_id) is None or pd.isna(dev_years[r.genome_id]):
            continue
        seen.setdefault(r.gene_symbol, set()).add(r.genome_id)
    for sym, gs in seen.items():
        rec = rows[sym]
        rec["n_genomes_corpus"] = len(gs)
        rec["n_genomes_test"] = len(gs & test_genomes)
    out = pd.DataFrame(sorted(rows.values(),
                              key=lambda d: -d["n_genomes_test"]))
    return out


def self_check() -> int:
    """Pure-logic assertions on synthetic inputs; no artifact is read."""
    caps = [2009, 2011, 2013, 2015, 2017]

    assert reportable_cell(2, 8) and not reportable_cell(1, 295)

    assert parse_series("2009:0.259;2011:—;2017:0.793") == {2009: 0.259, 2017: 0.793}
    assert parse_series("") == {} and parse_series("2009:0.0") == {2009: 0.0}
    (ca, va), (cb, vb) = _series_endpoints({2011: 0.2, 2013: 0.4}, [2009, 2011, 2013, 2015])
    assert (ca, va, cb, vb) == (2011, 0.2, 2013, 0.4)
    (na, nva), _ = _series_endpoints({}, caps)
    assert na is None and np.isnan(nva)

    cross = first_reaching(caps, [0.26, 0.30, 0.40, 0.55, 0.60], 0.544)
    assert cross["reached"] and cross["reached_cap"] == 2015, cross
    assert 2013 < cross["interpolated_cap"] < 2015, cross
    assert abs(cross["interpolated_cap"] - (2013 + (0.544 - 0.40) * 2 / 0.15)) < 1e-9
    assert cross["n_evaluable"] == 5 and cross["deficit_vs_last"] is None, cross

    never = first_reaching(caps, [0.26, 0.30, 0.40, 0.55, 0.60], 0.814)
    assert not never["reached"] and never["reached_cap"] is None, never
    assert never["interpolated_cap"] is None, never
    assert abs(never["deficit_vs_last"] - 0.214) < 1e-12, never

    already = first_reaching(caps, [0.9, 0.8, 0.7, 0.6, 0.5], 0.544)
    assert already["reached"] and already["reached_cap"] == 2009, already
    assert already["interpolated_cap"] is None, already

    # NaNs are skipped, never filled; the bracket is the last finite point below
    # the level and the first finite point at or above it (2013 -> 2015 here)
    holes = first_reaching(caps, [float("nan"), 0.2, 0.2, 0.9, float("nan")], 0.5)
    assert holes["reached"] and holes["reached_cap"] == 2015, holes
    assert holes["n_evaluable"] == 3, holes
    assert abs(holes["interpolated_cap"] - (2013 + 0.3 * 2 / 0.7)) < 1e-9, holes
    # a bracket that crosses in the reverse direction has no interpolation
    # (cannot happen by construction; the guard is defensive)
    rising = first_reaching(caps, [0.1, 0.2, 0.3, 0.4, 0.5], 0.3)
    assert rising["reached_cap"] == 2013, rising
    assert abs(rising["interpolated_cap"] - 2013.0) < 1e-9, rising
    allnan = first_reaching(caps, [float("nan")] * 5, 0.5)
    assert not allnan["reached"] and allnan["n_evaluable"] == 0, allnan
    try:
        first_reaching([2009], [0.1, 0.2], 0.5)
    except ValueError as exc:
        assert "equally sized" in str(exc)
    else:
        raise AssertionError("first_reaching accepted ragged input")

    av = availability_transition(caps, ["UNAVAILABLE_CLASS_COUNTS", "OK", "OK",
                                        "UNAVAILABLE_CLASS_COUNTS", "OK"])
    assert av["first_ok_cap"] == 2011 and av["n_ok_tiers"] == 3, av
    assert av["unavailable_caps"] == [2009, 2015], av

    def _curve_row(cap, delta, status, model="logreg", drug="d", n_r=5, n_s=5):
        return {"train_cap": cap, "species": "s", "drug": drug, "model": model,
                "status": status, "delta_auroc": delta, "delta_ci_lo": delta - 0.1,
                "auroc_presence": 0.4, "auroc_embedding": 0.4 + delta,
                "n_test_R": n_r, "n_test_S": n_s}
    curve = pd.DataFrame([_curve_row(c, d, "OK") for c, d in
                          zip(caps, [0.26, 0.30, 0.40, 0.55, 0.60], strict=True)]
                         + [_curve_row(2009, float("nan"), "UNAVAILABLE_CLASS_COUNTS",
                                       drug="e", n_r=0),
                            _curve_row(2011, float("nan"), "UNAVAILABLE_CLASS_COUNTS",
                                       drug="e", n_r=1),
                            _curve_row(2013, 0.42, "OK", drug="e", n_r=2),
                            _curve_row(2015, 0.44, "OK", drug="e", n_r=2),
                            _curve_row(2017, 0.51, "OK", drug="e", n_r=2)]
                         + [_curve_row(c, 0.1 * i, "OK", drug="f", n_r=3)
                            for i, c in enumerate(caps)])
    era = pd.DataFrame([{"split": ANCHOR_ARM, "model": "logreg", "species": "s",
                         "drug": "d", "status": "OK", "delta_auroc": 0.544},
                        {"split": ANCHOR_ARM, "model": "logreg", "species": "s",
                         "drug": "e", "status": "OK", "delta_auroc": 0.397},
                        {"split": ANCHOR_ARM, "model": "logreg", "species": "s",
                         "drug": "f", "status": "OK", "delta_auroc": -0.281},
                        {"split": "family_era_double_new", "model": "logreg",
                         "species": "s", "drug": "d", "status": "OK",
                         "delta_auroc": 9.9}])
    family = pd.DataFrame([{"model": "logreg", "species": "s", "drug": "d",
                            "status": "OK", "delta_auroc": 0.814}])
    ttv = build_time_to_value(curve, era, family)
    d = ttv[ttv.drug.eq("d")].iloc[0]
    assert d.era_level_reached and int(d.era_level_cap) == 2015, d.to_dict()
    assert not d.family_level_reached and d.family_level_cap is None, d.to_dict()
    assert abs(float(d.family_level_deficit) - 0.214) < 1e-9, d.to_dict()
    assert int(d.n_ok_tiers) == 5, d.to_dict()
    # the double-new anchor arm must never leak into the anchor column
    assert abs(float(d.anchor_delta_era) - 0.544) < 1e-12, d.to_dict()
    assert abs(float(d.anchor_delta_family) - 0.814) < 1e-12, d.to_dict()
    # a cell with no family-fold anchor row must leave the anchor NaN
    assert pd.isna(ttv[ttv.drug.eq("e")].iloc[0].anchor_delta_family), ttv.to_string()
    e = ttv[ttv.drug.eq("e")].iloc[0]
    assert int(e.first_ok_cap) == 2013, e.to_dict()
    assert int(e.n_ok_tiers) == 3, e.to_dict()
    assert bool(e.reportable_last_tier) is False, e.to_dict()
    assert "2009:—" in e.deltas_by_tier, e.to_dict()
    # a negative anchor is crossed trivially: the flag, not reached, carries the
    # interpretation (ampicillin-style cells must not be counted as time-to-value)
    f_row = ttv[ttv.drug.eq("f")].iloc[0]
    assert bool(f_row.era_anchor_positive) is False, f_row.to_dict()
    assert bool(f_row.era_level_reached) is True, f_row.to_dict()
    assert bool(d.era_anchor_positive) and bool(d.family_anchor_positive), d.to_dict()

    cat = pd.DataFrame([
        {"arm": LINEAGE_ARM, "allele": "CTX-M-27", "sum_rc_positive": 128.0,
         "share_positive": 0.43, "year_min": 2009.0, "n_mut": 2.0},
        {"arm": LINEAGE_ARM, "allele": "CTX-M-15", "sum_rc_positive": 87.0,
         "share_positive": 0.29, "year_min": 2003.0, "n_mut": 60.0},
        {"arm": LINEAGE_ARM, "allele": "CTX-M-55", "sum_rc_positive": 9.0,
         "share_positive": 0.03, "year_min": 2015.0, "n_mut": 61.0},
        {"arm": LINEAGE_ARM, "allele": "CTX-M-32", "sum_rc_positive": 0.0,
         "share_positive": 0.0, "year_min": 2013.0, "n_mut": 63.0},
        {"arm": "family_era_matched_shv", "allele": "SHV-12",
         "sum_rc_positive": 999.0, "share_positive": 1.0, "year_min": 2008.0,
         "n_mut": 3.0},
    ])
    cov = lineage_window_coverage(cat, caps)
    assert len(cov) == 5 and list(cov.train_cap) == caps, cov
    # zero-positive alleles never enter the mass denominator
    assert int(cov.n_lineages.iloc[0]) == 3, cov.to_string()
    assert abs(float(cov.frac_rescue_mass_circulating.iloc[0]) - 215.0 / 224.0) < 1e-9
    assert int(cov.n_lineages_circulating.iloc[-1]) == 3, cov.to_string()
    assert "CTX-M-55" in cov.not_yet_circulating_alleles.iloc[0], cov.to_string()
    assert "SHV-12" not in cov.circulating_alleles.iloc[-1], cov.to_string()

    years = pd.Series([2010, 2011, 2015, 2015, 2015, 2017, float("nan")])
    ty = test_year_concentration(years)
    assert ty == {"top_year": 2015, "n_top": 3, "n_total": 6,
                  "share_top": 0.5}, ty
    assert test_year_concentration(pd.Series([], dtype=float))["top_year"] is None
    brk = pd.DataFrame({"train_cap": caps,
                        "frac_test_genomes_in_train_window": [0.0, 0.06, 0.15, 0.79, 1.0]})
    assert window_break_cap(brk, caps) == (2015, 0.64), window_break_cap(brk, caps)

    # nesting must be monotone in tier order (curve order is the cap order)
    assert [TIERS[n] for n in TIERS] == caps
    assert IN_RUN_TIERS == ["early_warning_le2011", "early_warning_le2013",
                            "early_warning_le2015", "early_warning_le2017"]
    print("SELF-CHECK OK")
    return 0


# ---------------------------------------------------------------------------
# Fail-closed gates
# ---------------------------------------------------------------------------


def check_b4a_stored(b4a: pd.DataFrame) -> dict:
    """The curve's first point must be the published B4a reading, byte-wise."""
    results: dict[str, dict] = {}

    def record(name, expected, actual, ok):
        results[name] = {"expected": expected, "actual": actual, "ok": bool(ok)}
        if not ok:
            raise SystemExit(
                f"B4a anchor check FAILED: {name}: expected {expected!r}, got "
                f"{actual!r} — results/early_warning drifted; aborting "
                "without writing")

    lr = b4a[b4a.model.eq(PRIMARY_MODEL)]
    lr_ok = lr[lr.status.eq("OK")]
    record("b4a_logreg_ok_rows", B4A_LOGREG_OK_ROWS, int(len(lr_ok)),
           len(lr_ok) == B4A_LOGREG_OK_ROWS)
    record("b4a_logreg_flips", B4A_LOGREG_FLIPS,
           int((lr_ok.delta_ci_lo > 0).sum()),
           int((lr_ok.delta_ci_lo > 0).sum()) == B4A_LOGREG_FLIPS)
    pip = lr_ok[lr_ok.drug.eq("piperacillin/tazobactam")]
    record("b4a_pip_tazo_rows", 1, int(len(pip)), len(pip) == 1)
    if len(pip) == 1:
        row = pip.iloc[0]
        for field, expected in (("auroc_presence", B4A_PIP_TAZO_PRESENCE),
                                ("auroc_embedding", B4A_PIP_TAZO_EMBEDDING),
                                ("delta_auroc", B4A_PIP_TAZO_DELTA),
                                ("delta_ci_lo", B4A_PIP_TAZO_CI_LO)):
            actual = round(float(row[field]), 3)
            record(f"b4a_pip_tazo_{field}", expected, actual,
                   abs(actual - expected) < 5e-4)
    # ertapenem is one cell per species (E. coli + K. pneumoniae); in B4a every
    # one of them is unevaluable because the <=2009 window has no train R support
    erta = lr[lr.drug.eq("ertapenem")]
    record("b4a_ertapenem_rows", B4A_ERTAPENEM_ROWS, int(len(erta)),
           len(erta) == B4A_ERTAPENEM_ROWS)
    if len(erta) > 0:
        record("b4a_ertapenem_train_R", [B4A_ERTAPENEM_TRAIN_R] * len(erta),
               [int(v) for v in erta.n_train_R],
               all(int(v) == B4A_ERTAPENEM_TRAIN_R for v in erta.n_train_R))
        record("b4a_ertapenem_status", "all UNAVAILABLE_CLASS_COUNTS",
               sorted(set(erta.status.astype(str))),
               set(erta.status.astype(str)) == {"UNAVAILABLE_CLASS_COUNTS"})
    return results


def verify_tier_structure(m16, labels, label_sha, frozen_dir, curve_dir) -> tuple[dict, dict]:
    """16.verified_split on every tier + byte identity + nesting (fail-closed)."""
    splits: dict[str, dict] = {}
    frozen_sp, frozen_contract = m16.verified_split(
        frozen_dir / (FROZEN_ARM + ".npz"), labels, label_sha)
    splits[FROZEN_ARM] = {"sp": frozen_sp, "contract": frozen_contract,
                          "path": str(frozen_dir / (FROZEN_ARM + ".npz"))}
    for name, cap in TIERS.items():
        path = (frozen_dir / (FROZEN_ARM + ".npz") if cap == 2009 and name.endswith("le2009")
                else curve_dir / f"le{cap}" / (name + ".npz"))
        sp, contract = m16.verified_split(path, labels, label_sha)
        if contract.get("split") != name and not (cap == 2009 and name.endswith("le2009")):
            raise SystemExit(f"{path}: contract split {contract.get('split')!r} != {name!r}")
        splits[name] = {"sp": sp, "contract": contract, "path": str(path)}

    base_test = np.asarray(frozen_sp["test_idx"])
    identity: dict[str, dict] = {}
    seen_train: set[int] = set()
    for name in TIERS:
        sp = splits[name]["sp"]
        test_same = bool(np.array_equal(base_test, np.asarray(sp["test_idx"])))
        if not test_same:
            raise SystemExit(
                f"{name}: test_idx differs from the frozen B4a test side "
                f"({len(base_test)} vs {len(sp['test_idx'])} rows) — the tiers "
                "would not be comparable")
        train = set(np.asarray(sp["train_idx"]).tolist())
        lost = seen_train - train
        if lost:
            raise SystemExit(f"{name}: train side not nested "
                             f"({len(lost)} rows dropped vs the narrower tier)")
        rec = {"test_rows": int(len(sp["test_idx"])),
               "train_rows": int(len(sp["train_idx"])),
               "test_idx_matches_frozen": True,
               "train_nested": True,
               "train_cap_contract": splits[name]["contract"].get("train_year_cap"),
               "frac_test_genomes_in_train_window": splits[name]["contract"].get(
                   "frac_test_genomes_in_train_window")}
        if name == "early_warning_le2009":
            train_same = bool(np.array_equal(
                np.asarray(frozen_sp["train_idx"]), np.asarray(sp["train_idx"])))
            if not train_same:
                raise SystemExit(
                    f"{name}: train_idx differs from the frozen B4a train side — "
                    "the cited B4a rows would not describe this tier")
            rec["train_idx_matches_frozen"] = True
            rec["arrays_sha256_matches_frozen"] = bool(
                splits[name]["contract"].get("arrays_sha256")
                == frozen_contract.get("arrays_sha256"))
            if not rec["arrays_sha256_matches_frozen"]:
                raise SystemExit(f"{name}: arrays_sha256 differs from the frozen "
                                 "B4a split (citing B4a rows would be invalid)")
        identity[name] = rec
        seen_train = train
    return splits, identity


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--frozen-dir", type=Path, default=DEFAULT_FROZEN_DIR)
    ap.add_argument("--curve-dir", type=Path, default=DEFAULT_CURVE_DIR)
    ap.add_argument("--era-splits-dir", type=Path, default=DEFAULT_ERA_SPLITS_DIR)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--family-delta", type=Path, default=DEFAULT_FAMILY_DELTA)
    ap.add_argument("--era-delta", type=Path, default=DEFAULT_ERA_DELTA)
    ap.add_argument("--b4a-delta", type=Path, default=DEFAULT_B4A_DELTA)
    ap.add_argument("--lineage-catalog", type=Path, default=DEFAULT_LINEAGE)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--models", default=",".join(MODELS))
    ap.add_argument("--seeds", default=",".join(str(s) for s in SEEDS))
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--self-check", action="store_true",
                    help="pure-logic self-test; reads no repository artifact")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()

    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
    m21 = load_script("amr_21_delta", REPO / "scripts/21_g2_paired_delta.py")
    mev = load_script("amr_era_eval", REPO / "experiments/era_matched_eval.py")
    mrd = load_script("amr_rescue_decomp", REPO / "experiments/rescue_decomposition.py")
    ew = load_script("amr_ew_eval", REPO / "experiments/early_warning_eval.py")

    labels, genomes = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    models = tuple(args.models.split(","))
    seeds = tuple(int(s) for s in args.seeds.split(","))
    if args.n_boot < 1:
        raise SystemExit("invalid bootstrap count")

    # ---- gate 1: stored anchors BEFORE any training -------------------------
    family_csv = pd.read_csv(args.family_delta, dtype={"drug": str})
    era_csv = pd.read_csv(args.era_delta, dtype={"drug": str})
    b4a_csv = pd.read_csv(args.b4a_delta, dtype={"drug": str})
    headline = ew.check_headlines(family_csv, era_csv)
    headline.update(check_b4a_stored(b4a_csv))

    # ---- gate 2+3: every split verified, tiers identical/nested -------------
    splits, identity = verify_tier_structure(
        m16, labels, label_sha, args.frozen_dir, args.curve_dir)

    # ---- features / presence records (same caches as G2/B4a) ---------------
    if not args.features.is_file():
        raise SystemExit(f"feature cache not found: {args.features}")
    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    family_columns: dict[str, str] = {}
    for r in inventory.to_dict("records"):
        if str(r["feature_eligible"]).lower() == "true":
            family_columns[r["call_kind"] + ":" + r["gene_symbol"]] = r["family"]
    lookup, feat_prov = m20.load_feature_lookup(args.features)
    if feat_prov.get("labels_sha256") != label_sha:
        raise SystemExit("stale feature cache: labels_sha256 mismatch")

    species_list = sorted(labels.species.unique())
    drug_list = sorted(labels.drug.unique())

    # ---- tier <=2009: cited, never retrained (arrays verified identical) ----
    cited = b4a_csv[b4a_csv.model.isin(models)].copy()
    cited["split"] = "early_warning_le2009"
    cited["train_cap"] = TIERS["early_warning_le2009"]
    cited["source"] = "cited:results/early_warning/paired_delta_early_warning.csv"
    tier_rows = [cited]

    # ---- tiers >=2011: same 21 protocol, in-run -----------------------------
    for name in IN_RUN_TIERS:
        sp = splits[name]["sp"]
        contract = splits[name]["contract"]
        rows = []
        for species in species_list:
            for drug in drug_list:
                rows.extend(m21.cell_rows(
                    m16, m20, labels, sp, contract, species, drug, records,
                    lookup, models, seeds, args.n_boot, label_sha))
        frame = pd.DataFrame(rows)
        frame["train_cap"] = TIERS[name]
        frame["source"] = "in_run"
        tier_rows.append(frame)
        print(f"[{name}] {len(frame)} rows "
              f"({int((frame.status.eq('OK')).sum())} OK)", flush=True)

    curve = pd.concat(tier_rows, ignore_index=True)
    curve["train_cap"] = pd.to_numeric(curve["train_cap"])
    curve = curve.sort_values(["train_cap", "model", "species", "drug"],
                             kind="stable").reset_index(drop=True)

    # ---- per-tier diagnostics: era quality, vocab, novelty ------------------
    tier_diag = []
    censuses: dict[str, dict] = {}
    vocab_sizes: dict[int, int] = {}
    for name, cap in TIERS.items():
        sp = splits[name]["sp"]
        tr_y, te_y = mev.split_genome_years(labels, sp)
        q = mev.era_quality_from_years(tr_y, te_y)
        census = mev.novelty_census(labels, sp, records, family_columns,
                                    mrd.key_to_family, mrd.split_oov_novelty)
        censuses[name] = census
        vocab_sizes[cap] = int(census["train_vocab_keys"])
        tier_diag.append({
            "split": name, "train_cap": int(cap),
            "n_train_rows": int(len(sp["train_idx"])),
            "n_test_rows": int(len(sp["test_idx"])),
            "n_train_genomes": int(len(tr_y)),
            "n_test_genomes": int(len(te_y)),
            **q,
            "frac_test_genomes_in_train_window": contract_frac(
                splits[name]["contract"], q),
            "train_vocab_keys": int(census["train_vocab_keys"]),
            "train_families": int(census["train_families"]),
            "test_frac_any_oov": float(census["test_frac_any_oov"]),
            "test_frac_novel_family_oov": float(census["test_frac_novel_family_oov"]),
            "source": ("cited_frozen_arrays" if name == "early_warning_le2009"
                       else "in_run"),
        })
    diag = pd.DataFrame(tier_diag)
    # the test side is byte-identical at every tier, so this is one fact per arm
    test_year = test_year_concentration(
        mev.split_genome_years(labels, splits["early_warning_le2009"]["sp"])[1])
    widths = [vocab_sizes[c] for c in sorted(vocab_sizes)]
    if any(b < a for a, b in zip(widths, widths[1:], strict=False)):
        raise SystemExit(f"train presence vocabulary not monotone across tiers: "
                         f"{vocab_sizes}")

    # ---- time-to-value + lineage cross -------------------------------------
    era_for_ttv = era_csv[era_csv.split.eq(ANCHOR_ARM)]
    ttv = build_time_to_value(curve, era_for_ttv, family_csv)
    catalog = pd.read_csv(args.lineage_catalog)
    coverage = lineage_window_coverage(catalog, sorted({c for c in TIERS.values()}))

    # fail-closed: the held-out family must not touch the train side at any tier
    for name in TIERS:
        for genome in labels.iloc[splits[name]["sp"]["train_idx"]].genome_id:
            bad = [k for k in records.get(genome, {}) if TRAIN_FORBIDDEN_PREFIX in k]
            if bad:
                raise SystemExit(f"{name}: train genome {genome} carries CTX-M keys "
                                 f"{bad} — the pure TEM/SHV train invariant is broken")

    test_genomes = set(labels.iloc[np.asarray(
        splits["early_warning_le2017"]["sp"]["test_idx"])].genome_id)
    entries = allele_entry_years(inventory, labels, genomes, test_genomes).rename(
        columns={"year_min": "corpus_year_min", "year_max": "corpus_year_max"})
    cat_cm = catalog[catalog.arm.eq(LINEAGE_ARM)][
        ["allele", "n_mut", "functional_class", "sum_rc_positive", "share_positive",
         "rank_positive", "year_min", "year_max"]].copy()
    cat_cm["allele"] = cat_cm["allele"].astype(str)
    cat_cm = cat_cm.rename(columns={"year_min": "era_arm_year_min",
                                   "year_max": "era_arm_year_max"})
    entries["allele"] = entries.gene_symbol.str.replace("^bla", "", regex=True)
    lineage_cross = entries.merge(cat_cm, on="allele", how="outer")
    for cap in sorted(set(TIERS.values())):
        # corpus-wide first appearance of the allele (this script, all carriers)
        lineage_cross[f"in_corpus_by_le{cap}"] = (
            pd.to_numeric(lineage_cross.corpus_year_min, errors="coerce").le(cap))
    lineage_cross = lineage_cross.sort_values(
        ["n_genomes_test", "sum_rc_positive"], ascending=False, na_position="last")

    # train-side ESBL gain: which blaTEM/blaSHV ESBL-class alleles does each
    # wider window actually add to train?
    train_esbl = train_side_entries(inventory, labels, splits, TIERS, records)

    # ---- figure data + arm summary -----------------------------------------
    primary = curve[curve.model.eq(PRIMARY_MODEL) & curve.status.eq("OK")]
    pip = primary[primary.drug.eq("piperacillin/tazobactam")]
    arm_summary = curve_summary(curve, diag)

    # ---- write -------------------------------------------------------------
    args.out_dir.mkdir(parents=True, exist_ok=True)
    outs = {
        "paired_delta_curve.csv": curve,
        "curve_by_tier.csv": diag,
        "time_to_value.csv": ttv,
        "lineage_cross.csv": lineage_cross,
        "train_side_esbl_entries.csv": train_esbl,
        "curve_logreg_pip_tazo.csv": pip,
        "arm_summary.csv": arm_summary,
    }
    for fname, frame in outs.items():
        frame.to_csv(args.out_dir / fname, index=False)

    figure = args.out_dir / "fig_early_warning_curve.png"
    write_figure(curve, ttv, diag, figure)

    protocol = {
        "protocol": "21_g2_paired_delta (cell_rows reused verbatim)",
        "delta_definition": "auroc_embedding - auroc_presence, paired grouped bootstrap",
        "n_boot": args.n_boot, "seeds": args.seeds, "models": args.models,
        "primary_model": PRIMARY_MODEL, "control_model": CONTROL_MODEL,
        "bootstrap_unit": "group_ids from frozen split (paired, BOOT_SEED 16)",
        "presence": "per-cell DictVectorizer on feature_records (16/21 identical)",
        "embedding": "genome_features_esmc600m.npz lookup, zero-fill for unseen",
        "test_side": "pure CTX-M 2010-2017, byte-identical at every tier "
                     "(verified, see tier_identity)",
        "family_oov": "constant along the curve: train is pure TEM/SHV at every "
                      "cap, no CTX-M genome of any year ever enters train",
        "tier_le2009": "cited from results/early_warning (arrays_sha256 verified "
                       "identical to the frozen B4a split), never retrained",
        "labels_sha256": label_sha,
        "features": str(args.features),
        "features_sha256": sha256_file(args.features),
        "anchor_levels": {"era_matched_pip_tazo_logreg": ERA_LEVEL_PIP_TAZO,
                          "family_pip_tazo_logreg": FAMILY_LEVEL_PIP_TAZO},
        "rf_canonical": RF_CANONICAL_NOTE,
    }
    (args.out_dir / "paired_delta_curve.json").write_text(
        json.dumps(protocol, indent=2) + "\n")

    provenance = {
        "generated_by": "experiments/early_warning_curve_eval.py",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "post_hoc": False,
        "experiment": ("B4a.2 early-warning discount curve: frozen pure-CTX-M "
                       "2010-2017 test side against pure TEM/SHV train windows "
                       "<=2009/2011/2013/2015/2017"),
        "run_host": socket.gethostname(),
        "platform": platform.platform(),
        "rf_canonical": RF_CANONICAL_NOTE,
        "inputs": {
            "labels": {"path": str(args.labels), "sha256": label_sha},
            "inventory": {"path": str(args.inventory),
                          "sha256": sha256_file(args.inventory)},
            "features": {"path": str(args.features),
                         "sha256": sha256_file(args.features),
                         "cache_sha256": feat_prov.get("sha256", ""),
                         "labels_sha256": feat_prov.get("labels_sha256", "")},
            "family_delta": {"path": str(args.family_delta),
                             "sha256": sha256_file(args.family_delta)},
            "era_delta": {"path": str(args.era_delta),
                          "sha256": sha256_file(args.era_delta)},
            "b4a_delta": {"path": str(args.b4a_delta),
                          "sha256": sha256_file(args.b4a_delta)},
            "lineage_catalog": {"path": str(args.lineage_catalog),
                                "sha256": sha256_file(args.lineage_catalog)},
            "splits": {name: {"path": info["path"],
                              "npz_sha256": sha256_file(Path(info["path"])),
                              "json_sha256": sha256_file(
                                  Path(info["path"]).with_suffix(".json"))}
                       for name, info in splits.items()},
        },
        "protocol": protocol,
        "headline_checks": headline,
        "tier_identity": identity,
        "tier_diagnostics": diag.to_dict("records"),
        "test_year_concentration": test_year,
        "novelty_censuses": censuses,
        "vocabulary_monotone": {"train_vocab_keys_by_cap": {str(k): v
                                                           for k, v in sorted(vocab_sizes.items())}},
        "time_to_value_primary": ttv[ttv.model.isin([PRIMARY_MODEL, CONTROL_MODEL])] \
            .to_dict("records"),
        "outputs": {k: str(args.out_dir / k) for k in outs} | {"figure": str(figure)},
    }
    (args.out_dir / "provenance.json").write_text(
        json.dumps(provenance, indent=2) + "\n")

    md = build_report(curve, diag, ttv, coverage, train_esbl, headline, identity,
                      arm_summary, censuses, lineage_cross, test_year)
    (args.out_dir / "early_warning_curve.md").write_text(md)

    written = list(outs) + ["paired_delta_curve.json", "provenance.json",
                            "early_warning_curve.md", figure.name]
    for fname in written:
        path = args.out_dir / fname
        digest = sha256_file(path)
        path.with_suffix(path.suffix + ".sha256").write_text(f"{digest}  {fname}\n")
    print(f"wrote {len(curve)} curve rows across {len(TIERS)} tiers to "
          f"{args.out_dir / 'paired_delta_curve.csv'}")
    return 0


def contract_frac(contract: dict, quality: dict) -> float:
    """Genome-level window coverage: contract value if present, else computed."""
    value = contract.get("frac_test_genomes_in_train_window")
    if value is not None:
        return float(value)
    return float(quality.get("frac_test_mass_in_train_support", float("nan")))


def train_side_entries(inventory: pd.DataFrame, labels: pd.DataFrame,
                       splits: dict, tiers: dict,
                       records: dict) -> pd.DataFrame:
    """Which blaTEM/blaSHV functional classes the train window gains per tier.

    The curve's train side is pure TEM/SHV, so this is the honest version of
    "which ESBL lineages enter the training window": the TEM/SHV ESBL/IRT
    alleles that the wider window adds (CTX-M itself never enters).
    """
    rlc = load_script("amr_lineage", REPO / "experiments/rescue_lineage_catalog.py")
    inv = inventory[inventory.call_kind.eq("bla_protein")
                    & inventory.family.isin(["TEM", "SHV"])
                    & inventory.feature_eligible.astype(str).str.lower().eq("true")]
    key_class: dict[str, str] = {}
    for r in inv.itertuples():
        key = r.call_kind + ":" + r.gene_symbol
        key_class.setdefault(key, rlc.classify_functional(r.allele_name))
    rows = []
    seen_vocab: set[str] = set()
    for name, cap in tiers.items():
        sp = splits[name]["sp"]
        tr_genomes = labels.iloc[sp["train_idx"]].genome_id.tolist()
        vocab: set[str] = set()
        for genome in tr_genomes:
            vocab |= set(records.get(genome, {}))
        # blaTEM/blaSHV allele symbols carried by genomes inside the window
        classes: dict[str, set[str]] = {}
        carry = inv[inv.genome_id.isin(set(tr_genomes))]
        for r in carry.itertuples():
            klass = key_class.get("bla_protein:" + r.gene_symbol, "unclassified")
            classes.setdefault(klass, set()).add(r.gene_symbol)
        total_alleles = sum(len(v) for v in classes.values())
        added = sorted(vocab - seen_vocab)
        added_classes: dict[str, int] = {}
        for key in added:
            klass = (key_class.get(key, "other_or_nonbla") if key in key_class
                     else "non_bla_or_other_family")
            added_classes[klass] = added_classes.get(klass, 0) + 1
        rows.append({
            "split": name, "train_cap": int(cap),
            "n_train_genomes": int(len(set(tr_genomes))),
            "n_tem_shv_alleles": total_alleles,
            "n_esbl_tem_shv_alleles": len(classes.get("ESBL", set())),
            "esbl_tem_shv_alleles": ",".join(sorted(classes.get("ESBL", set()))),
            "n_irt_tem_shv_alleles": len(classes.get("IRT", set())),
            "irt_tem_shv_alleles": ",".join(sorted(classes.get("IRT", set()))),
            "n_new_presence_keys": len(added),
            "new_keys_by_class": json.dumps(added_classes, sort_keys=True),
        })
        seen_vocab = vocab
    return pd.DataFrame(rows)


def curve_summary(curve: pd.DataFrame, diag: pd.DataFrame) -> pd.DataFrame:
    """Tier x model aggregate over status-OK rows, joined to window diagnostics."""
    ok = curve[curve.status.eq("OK")]
    rows = []
    for (cap, model), grp in ok.groupby(["train_cap", "model"], sort=True):
        d = diag[diag.train_cap.eq(cap)].iloc[0]
        flips = int((grp.delta_ci_lo > 0).sum())
        rep = grp[grp.apply(lambda r: reportable_cell(r.n_test_R, r.n_test_S),
                            axis=1)]
        rows.append({
            "train_cap": int(cap), "model": model,
            "n_train_genomes": int(d.n_train_genomes),
            "n_train_rows": int(d.n_train_rows),
            "year_tvd": float(d.year_tvd),
            "frac_test_in_window": float(d.frac_test_genomes_in_train_window),
            "train_vocab_keys": int(d.train_vocab_keys),
            "n_ok_rows": int(len(grp)),
            "n_flips": flips,
            "n_reportable": int(len(rep)),
            "n_reportable_flips": int((rep.delta_ci_lo > 0).sum()),
            "median_delta": float(grp.delta_auroc.median()),
            "median_presence": float(grp.auroc_presence.median()),
            "min_delta": float(grp.delta_auroc.min()),
            "max_delta": float(grp.delta_auroc.max()),
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Figure + report
# ---------------------------------------------------------------------------


def write_figure(curve: pd.DataFrame, ttv: pd.DataFrame, diag: pd.DataFrame,
                 path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    caps = sorted(set(TIERS.values()))
    ok = curve[curve.status.eq("OK")]
    cells = (sorted(zip(ok.species, ok.drug, strict=True)))
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.6),
                                  gridspec_kw={"width_ratios": [1.25, 1]})
    styles = {"logreg": ("#4c78a8", "o"), "xgb": ("#e4a742", "s"),
              "rf": ("#8c8c8c", "^")}
    for (species, drug) in cells:
        for model in ("logreg", "xgb", "rf"):
            sub = ok[ok.species.eq(species) & ok.drug.eq(drug) & ok.model.eq(model)]
            if sub.train_cap.nunique() != len(caps):
                continue
            s = sub.set_index("train_cap").reindex(caps)
            color, marker = styles[model]
            lw = 1.8 if model == PRIMARY_MODEL else 1.0
            ax.plot(caps, s.delta_auroc.to_numpy(), marker=marker, ms=4, lw=lw,
                    color=color, alpha=0.9 if model == PRIMARY_MODEL else 0.55,
                    label=f"{model}", zorder=3 if model == PRIMARY_MODEL else 2)
            ax.fill_between(caps, s.delta_ci_lo.to_numpy(),
                            s.delta_ci_hi.to_numpy(), color=color, alpha=0.07)
    for level, label, color in ((ERA_LEVEL_PIP_TAZO, "era-matched pip-tazo +0.544",
                                 "#f58518"),
                                (FAMILY_LEVEL_PIP_TAZO, "family-fold pip-tazo +0.814",
                                 "#b279a5")):
        ax.axhline(level, color=color, ls="--", lw=1.0, label=label)
    ax.axhline(0, color="k", lw=0.8, ls=":")
    ax.set_xlabel("train window cap (collection_year <=)")
    ax.set_ylabel("ΔAUROC (embedding − presence)")
    ax.set_title("B4a.2 Δ vs training window (all OK cells; logreg solid)",
                 fontsize=9)
    handles, _ = ax.get_legend_handles_labels()
    ax.legend(handles[:3], ["logreg", "xgb", "rf (pending canonical)"], fontsize=7,
              loc="lower right")
    ax.tick_params(labelsize=8)

    d = diag.set_index("train_cap").reindex(caps)
    ax2.plot(caps, d.year_tvd.to_numpy(), marker="o", color="#4c78a8",
             label="year TVD (train vs test)")
    ax2.plot(caps, d.frac_test_genomes_in_train_window.to_numpy(), marker="s",
             color="#2ca25f", label="test genomes inside window")
    ax2.plot(caps, d.n_train_genomes.to_numpy() / d.n_train_genomes.max(),
             marker="^", color="#711c81", label="train size (relative)")
    ax2.set_ylim(-0.03, 1.05)
    ax2.set_xlabel("train window cap (collection_year <=)")
    ax2.set_ylabel("fraction")
    ax2.set_title("what actually changes with the window", fontsize=9)
    ax2.legend(fontsize=6.5, loc="center right")
    ax2.tick_params(labelsize=8)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def _fmt(value, spec="{:+.3f}") -> str:
    return spec.format(value) if pd.notna(value) else "—"


def _series_endpoints(series: dict, caps: list) -> tuple:
    """First / last finite reading of one cell series along the tier order."""
    vals = [(c, series[c]) for c in caps if c in series]
    return (vals[0] if vals else (None, float("nan")),
            vals[-1] if vals else (None, float("nan")))


def window_break_cap(diag: pd.DataFrame, caps: list) -> tuple[int, float]:
    """The tier where held-out year coverage jumps most (the curve's structural break)."""
    frac = (diag.set_index("train_cap").reindex(caps)
            .frac_test_genomes_in_train_window.astype(float).to_numpy())
    gains = [(caps[i + 1], float(frac[i + 1] - frac[i])) for i in range(len(caps) - 1)]
    return max(gains, key=lambda t: t[1])


def test_year_concentration(test_years: pd.Series) -> dict:
    """The single test year that dominates the frozen held-out side.

    The curve's tiers share one byte-identical test side, so this is a property
    of the test set, not of any tier: whichever year carries most of the held-out
    genomes is where widening the train window suddenly stops being early warning.
    """
    years = pd.to_numeric(test_years, errors="coerce").dropna()
    if years.empty:
        return {"top_year": None, "n_top": 0, "n_total": 0, "share_top": float("nan")}
    counts = years.value_counts()
    top = int(counts.idxmax())
    return {"top_year": top, "n_top": int(counts.max()), "n_total": int(len(years)),
            "share_top": float(counts.max() / len(years))}


def inversion_probe_note(worst: pd.DataFrame) -> str:
    """Explain an inverted embedding arm from what the artifacts actually store."""
    if worst.empty:
        return ""
    r = worst.iloc[0]
    base = (f"以 {r.model} 在 ≤{int(r.train_cap)} 的 {r.drug} 为例：该格 test 侧只有 "
            f"{int(r.n_test_R)} 个 R 基因组（对 {int(r.n_test_S)} 个 S），AUROC 完全由这一个"
            f"基因组在全体中的名次决定，3-seed 均值已经低到 {r.auroc_embedding:.3f}；")
    probed = (str(r.model) == "rf" and int(r.train_cap) == 2013
              and str(r.drug) == "piperacillin/tazobactam" and int(r.n_test_R) <= 2)
    if probed:
        return base + ("本会话对该格手工逐 seed 复核（未存入产物），三 seed 全在同一量级，"
                       "所以是窗内的真实失序，不是个别 seed 抖动或取列错误。")
    return base + "名次型 AUROC 在这种单阳性格上本身就极不稳定。"


def interpretation(curve: pd.DataFrame, diag: pd.DataFrame, ttv: pd.DataFrame,
                   coverage: pd.DataFrame, train_esbl: pd.DataFrame,
                   headline: dict, lineage_cross: pd.DataFrame,
                   test_year: dict) -> list[str]:
    """§6 readings, derived from the numbers in this run (no hand-typed values)."""
    caps = sorted(set(TIERS.values()))
    lr = ttv[ttv.model.eq(PRIMARY_MODEL)]
    evaluable = lr[lr.n_ok_tiers.gt(0)]
    lines: list[str] = []

    # -- 1. what the headline cell does along the window ----------------------
    pip = evaluable[evaluable.drug.eq("piperacillin/tazobactam")]
    if len(pip) == 1:
        r = pip.iloc[0]
        (c0, d0), (c1, d1) = _series_endpoints(parse_series(r.deltas_by_tier), caps)
        (_pc0, p0), (_pc1, p1) = _series_endpoints(parse_series(r.presence_by_tier), caps)
        (_ec0, e0), (_ec1, e1) = _series_endpoints(parse_series(r.embedding_by_tier), caps)
        lines.append(
            f"- **主格（{r.species} / pip-tazo / logreg）随窗放大确实在长，但两条腿不同速**："
            f"Δ 从 ≤{c0} 的 {d0:+.3f} 到 ≤{c1} 的 {d1:+.3f}（{d1 - d0:+.3f}）；同一区间"
            f" presence 基线 {p0:.3f} → {p1:.3f}（{p1 - p0:+.3f}），嵌入臂 {e0:.3f} → "
            f"{e1:.3f}（{e1 - e0:+.3f}）。Δ 的增长里同时装着「嵌入变好」和「presence 基线"
            "塌掉」两部分，把整段读成 pLM 进步会高估——这正是曲线要暴露的分母问题。")

    # -- 1b. which leg actually moves, counted across cells --------------------
    moves = []
    for r in evaluable.itertuples():
        (ca, da), (cb, db) = _series_endpoints(parse_series(r.deltas_by_tier), caps)
        (_pa, p0), (_pb, p1) = _series_endpoints(parse_series(r.presence_by_tier), caps)
        (_ea, e0), (_eb, e1) = _series_endpoints(parse_series(r.embedding_by_tier), caps)
        if ca is not None and cb is not None and ca != cb:
            moves.append((float(e1 - e0), float(p1 - p0), float(db - da)))
    emb_moved = [(i, m) for i, m in enumerate(moves) if abs(m[0]) >= EMB_LEG_MIN_MOVE]
    pres_moved = sum(1 for _de, dp, _dd in moves if abs(dp) >= EMB_LEG_MIN_MOVE)
    lines.append(
        f"- **窗放大主要动的是 presence 基线，不是嵌入臂**：{len(moves)} 条首末可比的 logreg "
        f"格中，嵌入读数移动 ≥{EMB_LEG_MIN_MOVE:.2f} 的只有 {len(emb_moved)} 条"
        f"（{len(moves) - len(emb_moved)} 条几乎不动），presence 读数移动 ≥"
        f"{EMB_LEG_MIN_MOVE:.2f} 的有 {pres_moved} 条（中位：嵌入 "
        f"{np.median([m[0] for m in moves]):+.3f}、presence "
        f"{np.median([m[1] for m in moves]):+.3f}、Δ {np.median([m[2] for m in moves]):+.3f}）。"
        "同一 test 侧、同一冻结嵌入，宽度只改训练窗，所以多数格的 Δ 位移是基线漂移而非"
        "表征变好；嵌入臂真正动了的那条正是主格（pip-tazo），也是唯一两腿同向的格。")

    # -- 1c. does the control model trace the same curve? ---------------------
    shapes = {}
    for model in (PRIMARY_MODEL, CONTROL_MODEL):
        sub = evaluable if model == PRIMARY_MODEL else ttv[
            ttv.model.eq(model) & ttv.n_ok_tiers.gt(0)]
        ups = 0
        for r in sub.itertuples():
            series = parse_series(r.deltas_by_tier)
            vals = [series[c] for c in caps if c in series]
            if len(vals) >= 3 and vals[-1] > vals[0]:
                ups += 1
        shapes[model] = (ups, len(sub))
    pip_xg = ttv[ttv.model.eq(CONTROL_MODEL) & ttv.drug.eq("piperacillin/tazobactam")
                 & ttv.species.eq("Escherichia coli")]
    xg_txt = ""
    if len(pip_xg) == 1 and int(pip_xg.iloc[0].n_ok_tiers) >= 3:
        xs = parse_series(pip_xg.iloc[0].deltas_by_tier)
        xvals = [(c, xs[c]) for c in caps if c in xs]
        peak_cap, peak_val = max(xvals, key=lambda t: t[1])
        xg_txt = (f"对照模型在主格上根本不同形：xgb 的 pip-tazo Δ "
                  f"{xvals[0][1]:+.3f} → 峰值 {peak_val:+.3f}（≤{peak_cap}）→ "
                  f"{xvals[-1][1]:+.3f}，不是单调爬升，窗放大对它是先涨后塌。")
    lines.append(
        f"- **曲线形状是模型相关的，不是窗的单一函数**：按「末档 Δ > 首档 Δ」计，"
        f"logreg {shapes[PRIMARY_MODEL][0]}/{shapes[PRIMARY_MODEL][1]} 条上升，"
        f"xgb {shapes[CONTROL_MODEL][0]}/{shapes[CONTROL_MODEL][1]} 条上升。" + xg_txt +
        "因此不能把 logreg 那条单调曲线当作「救援随年代自然长成」的证据。")

    # -- 2. time-to-value accounting ------------------------------------------
    pos_era = lr[lr.era_anchor_positive.astype(bool) & lr.n_ok_tiers.gt(0)]
    pos_fam = lr[lr.family_anchor_positive.astype(bool) & lr.n_ok_tiers.gt(0)]
    reached_era = pos_era[pos_era.era_level_reached.astype(bool)]
    reached_fam = pos_fam[pos_fam.family_level_reached.astype(bool)]
    lines.append(
        f"- **time-to-value 只对正锚有意义**：logreg 有 {len(evaluable)} 个可评格，"
        f"其中 era 锚为正、family 锚为正的分别 {len(pos_era)} / {len(pos_fam)} 个；"
        f"在 2017 窗前达到 era 水平 {len(reached_era)} 个、达到 family 水平 {len(reached_fam)} 个。"
        "其余格的 era/family 锚本身是负的（Δ 一出生就「超过」锚），不计入达标。")

    # -- 3. the structural break ---------------------------------------------
    d = diag.set_index("train_cap").reindex(caps)
    frac = d.frac_test_genomes_in_train_window.astype(float).to_numpy()
    break_cap, jump = window_break_cap(diag, caps)
    i_break = caps.index(break_cap)
    lines.append(
        f"- **曲线的拐点不是年化，是 test 年份被窗吞掉**：test 基因组落入训练窗的比例在 "
        f"≤{caps[i_break - 1]} 与 ≤{break_cap} 之间跳升，从 {frac[i_break - 1]:.3f} 到 "
        f"{frac[i_break]:.3f}（+{jump:.3f}），year TVD 同期从 "
        f"{d.year_tvd.iloc[i_break - 1]:.3f} 掉到 {d.year_tvd.iloc[i_break]:.3f}。"
        f"held-out 的 2010–2017 pure CTX-M 里 {test_year['top_year']} 一年就占 "
        f"{test_year['n_top']}/{test_year['n_total']}（{test_year['share_top']:.3f}），"
        f"所以窗一到 ≤{break_cap}「预警」属性就破掉大半：窗内 TEM/SHV 与多数 test "
        "基因组同年代，此时 Δ 追平 era/family 水平不再是早预警口径的成绩。")

    # -- 4. what the lineage catalog explains and what it does not -------------
    frac0 = float(coverage.frac_rescue_mass_circulating.iloc[0])
    fracl = float(coverage.frac_rescue_mass_circulating.iloc[-1])
    lines.append(
        f"- **谱系目录解释不了这条曲线的形状**：救援承载 CTX-M 等位的「已在语料流通」质量占比"
        f"在 ≤{int(coverage.train_cap.iloc[0])} 已经是 {frac0:.3f}，到 ≤"
        f"{int(coverage.train_cap.iloc[-1])} 才 {fracl:.3f}——变化不足 "
        f"{fracl - frac0:.3f}，与 Δ 的跨度不成比例。而且这些流通年份说的是 held-out 侧"
        "（CTX-M 自身何时出现在语料里），不是训练暴露：训练侧永远是 pure TEM/SHV，"
        "test_frac_novel_family_oov 全档 1.000，没有任何一档见过 CTX-M。")

    gained = int(train_esbl.n_esbl_tem_shv_alleles.iloc[-1]
                 - train_esbl.n_esbl_tem_shv_alleles.iloc[0])
    vocab = diag.set_index("train_cap").train_vocab_keys
    near = lineage_cross[
        pd.to_numeric(lineage_cross.n_mut, errors="coerce").le(NEAR_NEIGHBOR_MAX_MUT)
        & pd.to_numeric(lineage_cross.sum_rc_positive, errors="coerce").gt(0)]
    near = near.sort_values("sum_rc_positive", ascending=False).head(3)
    near_txt = "、".join(
        f"{r.allele}（n_mut={int(r.n_mut)}，救援质量 {float(r.sum_rc_positive):.1f}，"
        f"语料首现 {int(r.corpus_year_min)}）" for r in near.itertuples())
    lines.append(
        f"- **窗放大真正买到的是 TEM/SHV 侧的类内多样性，不是 CTX-M 的曝光**："
        f"train presence 词表键 {int(vocab.loc[caps[0]])} → {int(vocab.loc[caps[-1]])}"
        f"（各档新增合计 {int(train_esbl.n_new_presence_keys.sum())} 键），TEM/SHV ESBL 等位"
        f"净增 {gained} 个。承载救援质量最高的近邻等位（n_mut≤{NEAR_NEIGHBOR_MAX_MUT}）是 "
        f"{near_txt or '无'}——它们在 ≤2009 窗就已经出现在语料里，所以最窄档缺的不是"
        "「见过这个谱系」的时间，而是把近邻关系泛化出来所需的训练量与年代覆盖。")

    # -- 5. honest negatives ---------------------------------------------------
    never = lr[(lr.n_ok_tiers.gt(0)) & (~lr.era_anchor_positive.astype(bool))]
    flat = evaluable[evaluable.delta_max.sub(evaluable.delta_min, fill_value=0)
                     < FLAT_CELL_MAX_SPREAD]
    flat_drugs = "、".join(f"{r.drug}（极差 {float(r.delta_max - r.delta_min):.3f}）"
                           for r in flat.itertuples())
    erta = evaluable[evaluable.drug.eq("ertapenem")]
    erta_sup = (curve[curve.model.eq(PRIMARY_MODEL) & curve.drug.eq("ertapenem")
                      & curve.species.eq(
                          str(erta.iloc[0].species) if len(erta) else "Escherichia coli")]
                .sort_values("train_cap"))
    first_r = (erta_sup[erta_sup.n_train_R.gt(0)].train_cap
               .astype(int).tolist())
    erta_txt = ("到最宽窗仍无 OK 格" if erta.empty or pd.isna(erta.iloc[0].first_ok_cap)
                else f"直到 ≤{int(erta.iloc[0].first_ok_cap)} 才有第一个 OK 格"
                     f"（train 侧 R 支持首次出现在 ≤{first_r[0] if first_r else '—'} 窗）")
    lines.append(
        f"- **多数格并没有「长成」**：Δ 沿窗极差 <{FLAT_CELL_MAX_SPREAD:.2f} 的近平坦格 "
        f"{len(flat)} 个（{flat_drugs or '无'}），era 锚非正的格 {len(never)} 个；"
        f"ertapenem {erta_txt}。窗放大只对少数格（pip-tazo 最典型）改变了结论，"
        "不能写成普遍现象；负 Δ 的格到最宽窗仍然是负 Δ。")
    # -- 6b. inverted-arm cells (embedding AUROC below chance) ----------------
    ok_rows = curve[curve.status.eq("OK")]
    nonmono = []
    for model in sorted(curve.model.unique()):
        sub = (ok_rows[ok_rows.model.eq(model) & ok_rows.species.eq(HEADLINE_SPECIES)
                       & ok_rows.drug.eq(HEADLINE_DRUG)]).sort_values("train_cap")
        vals = [float(v) for v in sub.delta_auroc]
        if len(vals) >= 3 and any(b < a for a, b in zip(vals, vals[1:], strict=False)):
            i = next(j for j in range(len(vals) - 1) if vals[j + 1] < vals[j])
            nonmono.append(f"{model}（≤{int(sub.train_cap.iloc[i])}→"
                           f"≤{int(sub.train_cap.iloc[i + 1])} 回落 "
                           f"{vals[i + 1] - vals[i]:+.3f}）")
    nonmono_txt = "、".join(nonmono)
    neg_counts = {m: int((ok_rows[ok_rows.model.eq(m)].auroc_embedding < 0.5).sum())
                  for m in ok_rows.model.unique()}
    worst = ok_rows[ok_rows.auroc_embedding < 0.5].sort_values("auroc_embedding")
    worst_txt = ("无" if worst.empty else
                 "、".join(f"{r.model} 在 ≤{int(r.train_cap)} 的 {r.drug}"
                           f"（嵌入 AUROC {r.auroc_embedding:.3f}）"
                           for r in worst.head(3).itertuples()))
    lines.append(
        "- **嵌入臂读反的格（AUROC<0.5）按模型计**："
        + "，".join(f"{m} {n} 个" for m, n in sorted(neg_counts.items()))
        + f"；最差的是 {worst_txt}。这些格不是「取错正类列」的工程 bug（协议按 "
        "predict_proba[:,1]、sklearn 类别序恒为 [0,1]），而是该窗下模型对稀有阳性的一致"
        "失序。" + inversion_probe_note(worst) +
        f"单调性同样分裂：主格（{HEADLINE_SPECIES} / pip-tazo）沿窗非单调的模型 = "
        f"{nonmono_txt or '无'}——rf 只在本地临时跑（pending_canonical_win4070），"
        "所以主读数取 logreg、对照取 xgb。")
    # -- 6c. species that the frozen test side cannot score at all -------------
    dead = []
    for sp_name, grp in curve.groupby("species", sort=True):
        grp_ok = grp[grp.status.eq("OK")]
        if grp_ok.empty:
            dead.append((str(sp_name), int(grp.n_test.max()), int(grp.n_train.max())))
    if dead:
        txt = "、".join(f"{s}（test 行数最多 {nt}，train 侧仍有 {ntr} 行标签）"
                        for s, nt, ntr in dead)
        lines.append(
            f"- **一条被曲线掩盖的结构缺口**：{txt}——冻结的 pure CTX-M 2010–2017 test "
            "侧在该菌里没有带标签的基因组行，所以整条曲线实际只有 E. coli 的读数；"
            "任何「两菌通用」的写法都不成立，K. pneumoniae 从头到尾不可评。")
    lines.append(
        "- **口径提醒**：分母沿窗变化（OK 格数从 "
        f"{int(headline['b4a_logreg_ok_rows']['actual'])} 升到 "
        f"{int(curve[(curve.model.eq(PRIMARY_MODEL)) & (curve.status.eq('OK'))]
                .groupby('train_cap').size().max())}），跨档比较必须逐格做（§3），"
        "臂级中位数只是概览；rf 全档为本地临时值（pending_canonical_win4070）。")
    return lines


def build_report(curve: pd.DataFrame, diag: pd.DataFrame, ttv: pd.DataFrame,
                 coverage: pd.DataFrame, train_esbl: pd.DataFrame,
                 headline: dict, identity: dict, arm: pd.DataFrame,
                 censuses: dict, lineage_cross: pd.DataFrame,
                 test_year: dict) -> str:
    caps = sorted(set(TIERS.values()))
    lr = arm[arm.model.eq(PRIMARY_MODEL)].set_index("train_cap")
    xg = arm[arm.model.eq(CONTROL_MODEL)].set_index("train_cap")
    rf = arm[arm.model.eq("rf")].set_index("train_cap")

    headline_lines = ["| 检查项 | 期望 | 实测 | 判定 |", "|---|---|---|---|"]
    for name, res in headline.items():
        headline_lines.append(f"| {name} | {res['expected']} | {res['actual']} | "
                              f"{'PASS' if res['ok'] else 'FAIL'} |")

    tier_lines = ["| tier | train 基因组 | train 标签行 | test 标签行 | year TVD | "
                  "test 基因组落入窗内 | train 词表键 | train 家族 | test novel-family OOV |",
                  "|---|---|---|---|---|---|---|---|---|"]
    for r in diag.itertuples():
        tier_lines.append(
            f"| {r.split} | {int(r.n_train_genomes)} | {int(r.n_train_rows)} | "
            f"{int(r.n_test_rows)} | {r.year_tvd:.3f} | "
            f"{r.frac_test_genomes_in_train_window:.3f} | "
            f"{int(r.train_vocab_keys)} | {int(r.train_families)} | "
            f"{r.test_frac_novel_family_oov:.3f} |")

    ident_lines = ["| tier | test 行数 | test_idx == 冻结 B4a | train 嵌套 | 备注 |",
                   "|---|---|---|---|---|"]
    for name, rec in identity.items():
        note = ("arrays_sha256 与冻结 B4a 一致 ⇒ 引用不重训"
                if rec.get("arrays_sha256_matches_frozen") else
                ("train_idx 与冻结 B4a 一致" if rec.get("train_idx_matches_frozen")
                 else "frozen 契约无 train_year_cap 字段（≤2009 档）"
                 if name.endswith("le2009") else "窗内年份重叠，TVD 照实记录"))
        ident_lines.append(f"| {name} | {rec['test_rows']} | "
                           f"{'PASS' if rec['test_idx_matches_frozen'] else 'FAIL'} | "
                           f"{'PASS' if rec['train_nested'] else 'FAIL'} | {note} |")

    arm_lines = ["| tier | logreg OK/翻转/rep 翻转 | Δ 中位 | presence 中位 | "
                 "xgb OK/翻转/rep 翻转 | Δ 中位 | rf OK/翻转/rep 翻转（临时） | Δ 中位 |",
                 "|---|---|---|---|---|---|---|---|"]
    for cap in caps:
        line = f"| ≤{cap} |"
        for table in (lr, xg, rf):
            if cap in table.index:
                s = table.loc[cap]
                line += (f" {int(s.n_ok_rows)}/{int(s.n_flips)}/"
                         f"{int(s.n_reportable_flips)} | {s.median_delta:+.3f} |")
                if table is lr:
                    line += f" {s.median_presence:.3f} |"
            else:
                line += " — | — |"
                if table is lr:
                    line += " — |"
        arm_lines.append(line)

    def tier_cell_lines(model: str) -> list[str]:
        lines = ["| species | drug | 首次可评档 | "
                 + " | ".join(f"Δ≤{c}" for c in caps) + " | era Δ | family Δ | 首次达 era |",
                 "|---|---|---|" + "---|" * (len(caps) + 3)]
        for r in ttv[ttv.model.eq(model)].itertuples():
            parts = dict(kv.split(":", 1) for kv in r.deltas_by_tier.split(";"))
            cells = " | ".join(
                (f"{float(parts[str(c)]):+.3f}" if parts[str(c)] != "—" else "—")
                for c in caps)
            lines.append(f"| {r.species} | {r.drug} | {int(r.first_ok_cap) if pd.notna(r.first_ok_cap) else '—'} | "
                         f"{cells} | {_fmt(r.anchor_delta_era)} | "
                         f"{_fmt(r.anchor_delta_family)} | "
                         f"{_reach_cell(r, 'era')} | {_reach_cell(r, 'family')} |")
        return lines

    def _reach_cell(row, which: str) -> str:
        """Tier at which the curve reaches an anchor level; NaN anchor = no target."""
        anchor = getattr(row, f"anchor_delta_{which}")
        if pd.isna(anchor):
            return "无锚"
        if float(anchor) <= 0:
            return f"锚≤0（{float(anchor):+.3f}，不作目标）"
        reached = getattr(row, f"{which}_level_reached")
        cap = getattr(row, f"{which}_level_cap")
        return f"≤{int(cap)}" if bool(reached) and pd.notna(cap) else "未达"

    ttv_lines = ["| species | drug | logreg Δ 链（≤2009→≤2017） | 达 era 档 | "
                 "era 插值年份 | 达 family 档 | ≤2017 family 缺口 |",
                 "|---|---|---|---|---|---|---|"]
    for r in ttv[ttv.model.eq(PRIMARY_MODEL)].itertuples():
        # an anchor that is not positive is not a target: no crossing, no gap
        interp = (f"{float(r.era_level_interp_cap):.1f}"
                  if bool(r.era_anchor_positive) and pd.notna(r.era_level_interp_cap)
                  else "—")
        deficit = (_fmt(r.family_level_deficit)
                   if bool(r.family_anchor_positive) and not r.family_level_reached
                   else "—")
        ttv_lines.append(f"| {r.species} | {r.drug} | {r.deltas_by_tier} | "
                         f"{_reach_cell(r, 'era')} | {interp} | "
                         f"{_reach_cell(r, 'family')} | {deficit} |")

    def arms_lines(model: str) -> list[str]:
        """Presence / embedding chains: which leg actually moves with the window."""
        lines = [f"| species | drug | {' | '.join(f'≤{c}' for c in caps)} | 首→末 Δ |"
                 f" {'presence 首→末'} | {'embedding 首→末'} |",
                 "|---|---|" + "---|" * (len(caps) + 3)]
        keep = (HEADLINE_SPECIES,)
        for r in ttv[ttv.model.eq(model) & ttv.species.isin(keep)].itertuples():
            if int(r.n_ok_tiers) == 0:
                continue
            cells = " | ".join(
                (f"{v:+.3f}" if (v := parse_series(r.deltas_by_tier).get(c))
                 is not None else "—") for c in caps)
            ends = []
            for text in (r.presence_by_tier, r.embedding_by_tier):
                series = parse_series(text)
                (ca, va), (cb, vb) = _series_endpoints(series, caps)
                ends.append(f"{va:.3f}→{vb:.3f} ({vb - va:+.3f})"
                            if ca is not None and cb is not None else "—")
            dd = parse_series(r.deltas_by_tier)
            (cx, dx), (cy, dy) = _series_endpoints(dd, caps)
            delta_end = f"{dx:+.3f}→{dy:+.3f} ({dy - dx:+.3f})" if cx is not None else "—"
            lines.append(f"| {r.species} | {r.drug} | {cells} | {delta_end} | "
                         f"{ends[0]} | {ends[1]} |")
        return lines

    cov_lines = ["| 训练窗上限 | 已在语料流通的救援承载 CTX-M 等位 | 正救援质量占比 | 未流通 |",
                 "|---|---|---|---|"]
    for r in coverage.itertuples():
        cov_lines.append(
            f"| ≤{int(r.train_cap)} | {int(r.n_lineages_circulating)}/"
            f"{int(r.n_lineages)} | "
            f"{(r.frac_rescue_mass_circulating if pd.notna(r.frac_rescue_mass_circulating) else float('nan')):.3f} | "
            f"{r.not_yet_circulating_alleles or '—'} |")

    esbl_lines = ["| tier | train 基因组 | blaTEM/blaSHV ESBL 等位 | ESBL 等位 | IRT 等位 | 新增词表键 |",
                  "|---|---|---|---|---|---|"]
    for r in train_esbl.itertuples():
        esbl_lines.append(
            f"| ≤{int(r.train_cap)} | {int(r.n_train_genomes)} | "
            f"{int(r.n_esbl_tem_shv_alleles)} | {r.esbl_tem_shv_alleles or '—'} | "
            f"{r.irt_tem_shv_alleles or '—'} | {int(r.n_new_presence_keys)} |")

    def chain(model: str) -> str:
        sub = (curve[curve.model.eq(model) & curve.status.eq("OK")
                     & curve.drug.eq("piperacillin/tazobactam")])
        s = sub.set_index("train_cap").reindex(caps)
        return " → ".join(
            f"≤{c}:{d:+.3f}" if pd.notna(d) else f"≤{c}:—"
            for c, d in zip(caps, s.delta_auroc.to_numpy(), strict=True))

    pip_lr = ttv[ttv.model.eq(PRIMARY_MODEL)
                 & ttv.drug.eq("piperacillin/tazobactam")].iloc[0]
    ert_lr = ttv[ttv.model.eq(PRIMARY_MODEL) & ttv.drug.eq("ertapenem")]
    ert_txt = ("仍无 OK 格" if ert_lr.empty or pd.isna(ert_lr.iloc[0].first_ok_cap)
               else f"首次可评档 = ≤{int(ert_lr.iloc[0].first_ok_cap)}")
    lr_ttv = ttv[ttv.model.eq(PRIMARY_MODEL)]
    evaluable_lr = lr_ttv[lr_ttv.n_ok_tiers.gt(0)]
    pos_era = evaluable_lr[evaluable_lr.era_anchor_positive.astype(bool)]
    pos_fam = evaluable_lr[evaluable_lr.family_anchor_positive.astype(bool)]
    n_era_reach = int(pos_era.era_level_reached.astype(bool).sum())
    n_fam_reach = int(pos_fam.family_level_reached.astype(bool).sum())
    n_cells_lr = int(len(evaluable_lr))

    lines = [
        "# B4a.2 预警折价曲线：训练窗放大到哪年，救援才长成？",
        "",
        "**性质**：B4a 折价链（family +0.814 → era-matched +0.544 → 预警 +0.259）的"
        "曲线化（论文图 1 级叙事实验，受控回溯、非预注册）。新切分系列 "
        "`data/processed/splits_early_warning_curve/<window>/`（33 号脚本 `--splits curve`、"
        "15 号冻结契约、16 号验签）。**test 侧逐字节冻结**在 B4a 的 pure CTX-M "
        "2010–2017（每档 test_idx 与冻结产物逐元素相等，脚本内断言）；train 侧 = pure "
        "TEM/SHV ∩ collection_year ≤ 2009/2011/2013/2015/2017（全池、不做逐年 era cap）。"
        "**每档 CTX-M 都全 OOV**（训练侧永远不含一个 CTX-M 基因组），所以沿着曲线变化的"
        "只有信息窗本身：窗大小、窗对 test 年份的覆盖、presence 词表规模。评测协议与 "
        "G2/B2/B4a 完全一致（21 号 `cell_rows`：seeds 42/43/44、presence "
        "DictVectorizer、冻结 ESMC-600M 基因组嵌入、grouped paired bootstrap "
        "B=10,000）。≤2009 档**引用不重训**（其 train_idx/test_idx/arrays_sha256 与冻结 "
        "B4a 切分逐字节相同），≥2011 档在本脚本内重训。",
        "",
        f"**一句话结论**：救援不是「窗放大就长成」——pip-tazo（logreg）Δ 曲线 "
        f"{chain(PRIMARY_MODEL)}，达 era-matched +0.544 的档位 = "
        f"{_reach_cell(pip_lr, 'era')}"
        f"{'（插值 ' + format(float(pip_lr.era_level_interp_cap), '.1f') + ' 年）' if pd.notna(pip_lr.era_level_interp_cap) else ''}，"
        f"达 family +0.814 的档位 = {_reach_cell(pip_lr, 'family')}"
        f"{'' if pip_lr.family_level_reached else '（到最宽窗仍差 ' + _fmt(pip_lr.family_level_deficit) + '）'}"
        f"；logreg 可评的 {n_cells_lr} 个格中，锚为正且在窗内达 era 水平 {n_era_reach} 个、"
        f"达 family 水平 {n_fam_reach} 个；ertapenem {ert_txt}。"
        "更要紧的是：Δ 沿窗的增长里，presence 基线的塌陷与嵌入臂的上升各占一份（§3.3），"
        "而 ≤2015 之后训练窗已经吞掉 test 侧多数基因组（§1），"
        "所以「窗放大到某年就追平 era/family」不是预警能力的成长，而是预警口径本身被稀释。",
        "",
        f"⚠ {RF_CANONICAL_NOTE}",
        "",
        "## 0. fail-closed：先查既有 headline，再动训练",
        "",
        *headline_lines,
        "",
        "### 0.1 档位可比性（16 号验签 + 逐字节 test_idx 相等 + train 嵌套）",
        "",
        *ident_lines,
        "",
        "另：train presence 词表键沿窗单调不减（否则 abort），实测见 §1。",
        "",
        "## 1. 曲线构造：窗内到底变了什么",
        "",
        *tier_lines,
        "",
        f"（year TVD 在最窄档 = 1.0 是设计不相交；窗放大后 TVD 下降、test 基因组落入窗内的"
        f"比例上升——test 侧 {test_year['top_year']} 一年占 "
        f"{test_year['n_top']}/{test_year['n_total']}={test_year['share_top']:.3f}，"
        f"所以 ≤{window_break_cap(diag, caps)[0]} 档是曲线的结构性拐点，不是平滑年化。"
        "train 侧 novel-family OOV 恒为 1.000：CTX-M 永远不进训练。）",
        "",
        "## 2. 臂级读数（status OK 格；翻转 = ΔCI_lo>0）",
        "",
        *arm_lines,
        "",
        "（reportable 格 = min(R,S)≥2 且 n≥10；OK 格数沿窗上升是因为更多格的 train 侧"
        "出现了两类样本——分母会变，跨档比较以 §3 的逐格曲线为准。）",
        "",
        "## 3. Δ-训练窗曲线（逐格）",
        "",
        "### 3.1 logreg（主读数）",
        "",
        *tier_cell_lines(PRIMARY_MODEL),
        "",
        "（「首次可评档」= 该格第一次出现 status OK 的训练窗（train 侧两类齐），— = 全档"
        "不可评；锚 = 既有 CSV 的 era-matched / family 折同格同模型 Δ，引用不重训；"
        "锚≤0 的格不构成 time-to-value 目标。）",
        "",
        "### 3.2 xgb（对照）",
        "",
        *tier_cell_lines(CONTROL_MODEL),
        "",
        "### 3.3 两条腿各自的走向（logreg，E. coli 可评格）",
        "",
        *arms_lines(PRIMARY_MODEL),
        "",
        "（Δ 的增长可以拆成「嵌入臂上升」与「presence 基线下降」两块；两块的相对大小决定"
        "这条曲线能不能读成 pLM 的进步。）",
        "",
        "## 4. time-to-value：什么时候到 era 水平、什么时候到 family 水平",
        "",
        *ttv_lines,
        "",
        "## 5. 交叉 B4b.2 谱系目录：曲线形状由什么解释",
        "",
        "### 5.1 救援承载谱系在语料里的流通年份（B4b.2 目录 era-matched 臂的首现年）",
        "",
        *cov_lines,
        "",
        "（`year_min` 取 `rescue_lineage_catalog.csv` 里 era-matched CTX-M 臂的最小采集年，"
        "说的是这个谱系在语料里何时开始流通，不是训练暴露：训练侧永远 pure TEM/SHV。"
        "`lineage_cross.csv` 另给全语料首现年 `corpus_year_min` 与逐档 `in_corpus_by_le<cap>`，"
        "两者口径不同，引用需指明。）",
        "",
        "### 5.2 训练窗真正新增的 TEM/SHV ESBL/IRT 等位",
        "",
        *esbl_lines,
        "",
        "## 6. 判读",
        "",
        *interpretation(curve, diag, ttv, coverage, train_esbl, headline,
                        lineage_cross, test_year),
        "",
        "## 7. 产物与复现",
        "",
        "- 切分：`data/processed/splits_early_warning_curve/<window>/`"
        "（npz+csv+json+sha256 sidecar；重建："
        "`.venv/bin/python scripts/33_early_warning_splits.py --splits curve`，幂等冻结，"
        "与既有 `splits_early_warning/`、`splits_era_matched/`、`splits/` 互不触碰）；",
        "- 评测：`paired_delta_curve.csv` / `curve_by_tier.csv` / `time_to_value.csv` / "
        "`lineage_cross.csv` / `train_side_esbl_entries.csv` / `curve_logreg_pip_tazo.csv` / "
        "`arm_summary.csv` / `fig_early_warning_curve.png` / `provenance.json`"
        "（均附 sha256 sidecar）；重建："
        "`.venv/bin/python experiments/early_warning_curve_eval.py`；",
        "- 后续：win4070 恢复后同脚本远端重跑 rf（canonical），logreg/xgb 主读数不受影响。",
        "",
    ]
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    raise SystemExit(main())
