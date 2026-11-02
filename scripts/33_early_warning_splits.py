#!/usr/bin/env python3
"""Freeze the B4a early-warning split (retrospective CTX-M alert simulation).

Question: at a hypothetical warning date of 2010, with only pre-2010
information available, could frozen embeddings still separate CTX-M carriers?
The split enforces that information set literally:

  train = pure TEM/SHV genomes with collection_year <= 2009
          (missing years excluded; co-carriers excluded; NO CTX-M genome of
          any year may enter the train side),
  test  = pure CTX-M genomes with collection_year in [2010, 2017] (the CTX-M
          epidemic window used by the frozen family fold; co-carriers excluded
          so the family-OOV contrast stays clean like family_era_matched).

Train/test year supports are disjoint BY DESIGN -- the temporal gap is the
experiment -- so the 32-style per-year era cap does not apply (recorded as
such in the contract; an optional --train-cap downsamples train to the first
N genome_id's for sensitivity runs, default off = use the full pre-2010
information set). Year-marginal TVD is therefore 1.0 and is reported, not
minimized.

Written to a NEW directory (default data/processed/splits_early_warning/) in
the exact 15_make_splits freeze style used by scripts/32_era_matched_splits.py
(npz + csv + json contract with arrays_sha256/labels_sha256 plus sha256
sidecars). Nothing under data/processed/splits/ or splits_era_matched/ is
touched; existing outputs are compared BEFORE any write (freeze() aborts on
contract or index drift).

B4a.2 time-to-value series (``--splits curve``): the same recipe parameterized
by the train-year cap (CURVE_YEAR_CAPS: le2009/le2011/le2013/le2015/le2017).
Every tier keeps the SAME frozen test as ``early_warning`` (pure CTX-M,
2010-2017, byte-identical test_idx across tiers — asserted here against the
frozen npz before anything is written); only the train window grows (pure
TEM/SHV, year <= cap, full pool, no era cap). For caps >= 2010 the train/test
year supports OVERLAP by design (the expansion is the experiment); year TVD is
recorded, not minimized, and the train side NEVER gains a CTX-M genome, so the
family-OOV condition is identical at every tier. Curve tiers land in a second
new directory (default data/processed/splits_early_warning_curve/<window>/,
one sub-directory per tier); the frozen ``early_warning`` builder and its
contract stay untouched, so re-running the default command byte-reproduces the
B4a artifact.

Fail-closed invariants checked before freezing:
  - both sides non-empty;
  - train collection_year max <= cap (cap = 2009 for the frozen B4a artifact;
    no sample newer than the window, no missing year);
  - test collection_year within [2010, 2017], identical test_idx on every tier
    and identical to the frozen B4a test side (cross-checked against
    splits_early_warning/early_warning.npz when that artifact is present);
  - no train genome carries CTX-M (every tier: the held-out family never
    enters train, so family-OOV is constant along the curve);
  - train/test genome sets disjoint;
  - pure-CTX-M test pool size recorded (co-carrier fallback rejected here:
     the pure pool is large enough, so no dilution is needed).

Pure-logic helpers (family predicates, year filters, TVD, guard checks) are
exercised by tests/test_early_warning.py via the ``--self-check`` subprocess
(test_era_matched precedent; no importlib load, test_ci_hygiene whitelist
untouched, no gitignored artifact read).

Usage (repo root):
  .venv/bin/python scripts/33_early_warning_splits.py                    # frozen B4a split
  .venv/bin/python scripts/33_early_warning_splits.py --splits curve     # B4a.2 tiers
  .venv/bin/python scripts/33_early_warning_splits.py --self-check
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import arrays_sha256, sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_OUT_DIR = REPO / "data/processed/splits_early_warning"
DEFAULT_CURVE_OUT_DIR = REPO / "data/processed/splits_early_warning_curve"

TRAIN_YEAR_MAX = 2009
TEST_YEAR_LO = 2010
TEST_YEAR_HI = 2017
REQUESTED_SEED = 42  # run-config fingerprint only; the split is deterministic
SPLIT_NAME = "early_warning"
# B4a.2 time-to-value series: curve tier name -> train-window label -> cap.
# ``early_warning`` (cap 2009) stays the frozen B4a artifact written to
# DEFAULT_OUT_DIR with its original contract; the le* tiers are new and are
# written to DEFAULT_CURVE_OUT_DIR/<window>/<name>.<ext>.
CURVE_WINDOWS = {
    "early_warning_le2009": 2009,
    "early_warning_le2011": 2011,
    "early_warning_le2013": 2013,
    "early_warning_le2015": 2015,
    "early_warning_le2017": 2017,
}
CURVE_ALIAS = "curve"


def curve_window(name: str) -> str:
    """Directory label for a curve tier (``early_warning_le2013`` -> ``le2013``)."""
    window = name.rsplit("_", 1)[-1]
    if not window.startswith("le") or not window[2:].isdigit():
        raise ValueError(f"not a curve tier name: {name}")
    return window


def resolve_splits(spec: str) -> list[str]:
    """``curve`` expands to the five B4a.2 tiers; anything else is a name list."""
    names: list[str] = []
    for raw in spec.split(","):
        name = raw.strip()
        if not name:
            continue
        if name == CURVE_ALIAS:
            names.extend(CURVE_WINDOWS)
        else:
            names.append(name)
    if len(set(names)) != len(names):
        raise ValueError(f"duplicate split names: {names}")
    return names


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def train_mask(fsets: pd.Series, years: pd.Series, cap: int = TRAIN_YEAR_MAX) -> pd.Series:
    """Pure TEM/SHV AND year <= cap (missing year -> False via comparison)."""
    m32 = load_module("amr_32_era_splits",
                      REPO / "scripts/32_era_matched_splits.py")
    return fsets.map(m32.train_candidate) & years.le(cap)


def test_mask(fsets: pd.Series, years: pd.Series) -> pd.Series:
    """Pure CTX-M AND year in [2010, 2017]."""
    m32 = load_module("amr_32_era_splits",
                      REPO / "scripts/32_era_matched_splits.py")
    return (fsets.map(m32.test_candidate_pure)
            & years.ge(TEST_YEAR_LO) & years.le(TEST_YEAR_HI))


def select_train_cap(frame: pd.DataFrame, cap: int) -> pd.DataFrame:
    """Deterministic sensitivity downsampling: genome_id ascending, first cap."""
    if cap <= 0:
        raise ValueError("train cap must be positive")
    if cap >= len(frame):
        return frame
    order = frame.genome_id.argsort(kind="stable").to_numpy()[:cap]
    return frame.iloc[order]


def guard_invariants(tr_final: pd.DataFrame, te_final: pd.DataFrame,
                     fsets: pd.Series, cap: int = TRAIN_YEAR_MAX) -> dict:
    """Fail-closed early-warning invariants; raises on any violation.

    ``cap`` is the train-window year: the train side may not contain any
    sample newer than the window, and may NEVER contain a CTX-M genome (that
    is what keeps family-OOV constant along the whole time-to-value curve).
    """
    if cap < TRAIN_YEAR_MAX:
        raise ValueError(
            f"train cap {cap} is below the frozen warning window "
            f"(cap >= {TRAIN_YEAR_MAX} only)")
    if cap > TEST_YEAR_HI:
        raise ValueError(
            f"train cap {cap} is past the {TEST_YEAR_HI} CTX-M epidemic window")
    tr_years = pd.to_numeric(tr_final.collection_year, errors="coerce")
    te_years = pd.to_numeric(te_final.collection_year, errors="coerce")
    if tr_final.empty or te_final.empty:
        raise ValueError("early-warning split leaves an empty side")
    if tr_years.isna().any():
        raise ValueError("train side contains missing collection years")
    if int(tr_years.max()) > cap:
        raise ValueError(
            f"train side leaks post-{cap} samples "
            f"(max year {int(tr_years.max())})")
    if te_years.isna().any():
        raise ValueError("test side contains missing collection years")
    if not (te_years.min() >= TEST_YEAR_LO and te_years.max() <= TEST_YEAR_HI):
        raise ValueError(
            f"test years outside [{TEST_YEAR_LO}, {TEST_YEAR_HI}]: "
            f"{int(te_years.min())}..{int(te_years.max())}")
    tr_f = fsets.loc[tr_final.index]
    if any("CTX-M" in f for f in tr_f):
        raise ValueError("train side carries CTX-M")
    overlap = set(tr_final.genome_id) & set(te_final.genome_id)
    if overlap:
        raise ValueError(f"train/test genome overlap: {sorted(overlap)[:5]}")
    return {
        "train_year_cap": int(cap),
        "train_year_max": int(tr_years.max()),
        "test_year_min": int(te_years.min()),
        "test_year_max": int(te_years.max()),
        "train_has_ctxm": False,
        "genome_overlap": 0,
    }


def check_test_identity(arrays: dict, base_npz: Path | None,
                        train_must_match: bool = False) -> dict:
    """Every curve tier must carry the byte-identical frozen B4a test side.

    ``train_must_match`` additionally pins the train side (used by the le2009
    tier, whose window IS the frozen B4a information set — its arrays must be
    identical to the published artifact, not merely contract-compatible).
    Returns the comparison record (``checked`` False only when the frozen
    artifact is absent, which is recorded so it cannot be mistaken for a pass).
    """
    if base_npz is None or not base_npz.is_file():
        return {"checked": False,
                "reference": str(base_npz) if base_npz is not None else None,
                "note": "frozen early_warning.npz absent; run the default "
                        "builder first — tier identity unverified"}
    with np.load(base_npz, allow_pickle=False) as saved:
        base_test = np.asarray(saved["test_idx"])
        base_train = np.asarray(saved["train_idx"]) if train_must_match else None
    same = bool(np.array_equal(base_test, np.asarray(arrays["test_idx"])))
    if not same:
        raise ValueError(
            f"curve tier test_idx differs from the frozen B4a test side "
            f"({len(base_test)} vs {len(arrays['test_idx'])} rows)")
    out = {"checked": True, "reference": str(base_npz),
           "test_rows": int(len(base_test)),
           "test_idx_matches_frozen": True}
    if train_must_match:
        same_tr = bool(np.array_equal(base_train, np.asarray(arrays["train_idx"])))
        if not same_tr:
            raise ValueError(
                f"le2009 train_idx differs from the frozen B4a train side "
                f"({len(base_train)} vs {len(arrays['train_idx'])} rows)")
        out["train_rows"] = int(len(base_train))
        out["train_idx_matches_frozen"] = True
    return out


def build_early_warning(labels, genomes, args, m15, label_sha):
    m32 = load_module("amr_32_era_splits",
                      REPO / "scripts/32_era_matched_splits.py")
    dev = genomes[genomes.holdout_reason.eq("")].reset_index(drop=True)
    fsets = dev.families.map(m32.family_of)
    years = pd.to_numeric(dev.collection_year, errors="coerce")
    tr_cand = dev[train_mask(fsets, years)]
    te_cand = dev[test_mask(fsets, years)]
    if tr_cand.empty:
        raise ValueError("no pure TEM/SHV train candidates with year <= 2009")
    if te_cand.empty:
        raise ValueError("no pure CTX-M test candidates in 2010-2017")
    tr_final = tr_cand
    if args.train_cap:
        tr_final = select_train_cap(tr_cand, int(args.train_cap))
    if tr_final.empty or te_cand.empty:
        raise ValueError("early-warning selection leaves an empty side")
    invariants = guard_invariants(tr_final, te_cand, fsets)

    assignment = {g: "excluded" for g in genomes.genome_id}
    assignment.update({g: "train" for g in tr_final.genome_id})
    assignment.update({g: "test" for g in te_cand.genome_id})
    arrays, index = m32.build_arrays(labels, genomes, assignment, label_sha)
    m15.validate_arrays(labels, arrays)

    tr_years = pd.to_numeric(tr_final.collection_year, errors="coerce")
    te_years = pd.to_numeric(te_cand.collection_year, errors="coerce")
    contract = {
        "schema_version": 2,
        "split": SPLIT_NAME,
        "sample_unit": "genome_id x drug",
        "labels_sha256": str(arrays["labels_sha256"]),
        "group_key": "genome_id",
        "purpose": "early_warning_ctxm_retrospective",
        "holdout_policy": "exclude all nonempty holdout_reason",
        "family_policy": (
            "train = pure TEM/SHV (fset nonempty subset of {TEM,SHV}; "
            "co-carriers excluded; NO CTX-M genome of any year); test = pure "
            "CTX-M only (fset == {CTX-M}; co-carriers excluded, same clean "
            "family-OOV criterion as family_era_matched)"),
        "era_policy": (
            f"train collection_year <= {TRAIN_YEAR_MAX} (missing years "
            f"excluded); test collection_year in [{TEST_YEAR_LO}, "
            f"{TEST_YEAR_HI}]; supports disjoint by design — the temporal "
            "gap is the experiment (warning-time information set)"),
        "train_year_max": int(invariants["train_year_max"]),
        "test_year_min": int(invariants["test_year_min"]),
        "test_year_max": int(invariants["test_year_max"]),
        "train_has_ctxm": invariants["train_has_ctxm"],
        "genome_overlap": invariants["genome_overlap"],
        "era_cap": (
            "per-year era cap N/A (disjoint supports by design); "
            f"--train-cap={int(args.train_cap) if args.train_cap else 0} "
            "(0 = full pre-2010 information set)"),
        "train_cap": int(args.train_cap) if args.train_cap else 0,
        "per_year_counts": {
            "train_candidate": {
                str(int(y)): int(n) for y, n in sorted(
                    pd.to_numeric(tr_cand.collection_year, errors="coerce")
                    .value_counts().items())},
            "train_final": {
                str(int(y)): int(n) for y, n in sorted(
                    tr_years.value_counts().items())},
            "test": {
                str(int(y)): int(n) for y, n in sorted(
                    te_years.value_counts().items())},
        },
        "year_tvd": {
            "train_vs_test": m32.year_tvd(tr_final.collection_year,
                                          te_cand.collection_year),
        },
        "n_train_candidate": int(len(tr_cand)),
        "n_train_final": int(len(tr_final)),
        "n_test_final": int(len(te_cand)),
        "requested_seed": int(args.seed),
        "test_fraction_genomes": float(len(te_cand) / len(dev)),
        "arrays_sha256": arrays_sha256(arrays),
    }
    summary = {
        "n_train_candidate": int(len(tr_cand)),
        "n_train_final": int(len(tr_final)),
        "n_test_final": int(len(te_cand)),
        "train_year_max": int(invariants["train_year_max"]),
        "test_year_min": int(invariants["test_year_min"]),
        "test_year_max": int(invariants["test_year_max"]),
        "year_tvd_final": contract["year_tvd"]["train_vs_test"],
    }
    return arrays, index, contract, summary


def test_mass_in_window(te_years: pd.Series, cap: int) -> float:
    """Fraction of test genomes collected inside the train window (year <= cap).

    This is the mechanical driver the curve reads against: at cap 2009 it is
    0.0 (disjoint supports), and it grows as the window covers the years that
    actually carry the held-out CTX-M test mass.
    """
    y = pd.to_numeric(te_years, errors="coerce").dropna()
    if y.empty:
        return float("nan")
    return float(y.le(cap).mean())


def build_curve_split(labels, genomes, args, m15, label_sha, name, cap):
    """One B4a.2 time-to-value tier: frozen test, train window extended to ``cap``."""
    m32 = load_module("amr_32_era_splits",
                      REPO / "scripts/32_era_matched_splits.py")
    if name == SPLIT_NAME or name not in CURVE_WINDOWS:
        raise ValueError(f"not a curve tier: {name}")
    dev = genomes[genomes.holdout_reason.eq("")].reset_index(drop=True)
    fsets = dev.families.map(m32.family_of)
    years = pd.to_numeric(dev.collection_year, errors="coerce")
    tr_cand = dev[train_mask(fsets, years, cap)]
    te_cand = dev[test_mask(fsets, years)]
    if tr_cand.empty:
        raise ValueError(f"no pure TEM/SHV train candidates with year <= {cap}")
    if te_cand.empty:
        raise ValueError("no pure CTX-M test candidates in 2010-2017")
    tr_final = tr_cand
    if args.train_cap:
        tr_final = select_train_cap(tr_cand, int(args.train_cap))
    if tr_final.empty:
        raise ValueError(f"{name}: train cap leaves an empty side")
    invariants = guard_invariants(tr_final, te_cand, fsets, cap)

    assignment = {g: "excluded" for g in genomes.genome_id}
    assignment.update({g: "train" for g in tr_final.genome_id})
    assignment.update({g: "test" for g in te_cand.genome_id})
    arrays, index = m32.build_arrays(labels, genomes, assignment, label_sha)
    m15.validate_arrays(labels, arrays)
    identity = check_test_identity(arrays, args.base_split,
                                  train_must_match=(cap == TRAIN_YEAR_MAX))

    tr_years = pd.to_numeric(tr_final.collection_year, errors="coerce")
    te_years = pd.to_numeric(te_cand.collection_year, errors="coerce")
    disjoint = cap < TEST_YEAR_LO
    contract = {
        "schema_version": 2,
        "split": name,
        "sample_unit": "genome_id x drug",
        "labels_sha256": str(arrays["labels_sha256"]),
        "group_key": "genome_id",
        "purpose": "early_warning_curve_time_to_value",
        "holdout_policy": "exclude all nonempty holdout_reason",
        "family_policy": (
            "train = pure TEM/SHV (fset nonempty subset of {TEM,SHV}; "
            "co-carriers excluded; NO CTX-M genome of any year); test = pure "
            "CTX-M only (fset == {CTX-M}; co-carriers excluded, same clean "
            "family-OOV criterion as family_era_matched) — identical at every "
            "tier, so family-OOV is constant along the curve"),
        "era_policy": (
            f"train collection_year <= {cap} (missing years excluded; full "
            "pool, no per-year era cap); test collection_year in "
            f"[{TEST_YEAR_LO}, {TEST_YEAR_HI}] byte-identical to the frozen "
            "early_warning split; "
            + ("supports disjoint by design — the temporal gap is the "
               "experiment (warning-time information set)"
               if disjoint else
               "train/test year supports OVERLAP by design — the expanding "
               "information window is the experiment; year TVD recorded, not "
               "minimized")),
        "train_year_cap": int(cap),
        "train_year_max": int(invariants["train_year_max"]),
        "test_year_min": int(invariants["test_year_min"]),
        "test_year_max": int(invariants["test_year_max"]),
        "train_has_ctxm": invariants["train_has_ctxm"],
        "genome_overlap": invariants["genome_overlap"],
        "era_cap": (
            "per-year era cap N/A (train window is the manipulated axis; "
            "32-style shared-support caps would delete the effect being "
            "measured); "
            f"--train-cap={int(args.train_cap) if args.train_cap else 0} "
            "(0 = full information set up to the cap)"),
        "train_cap": int(args.train_cap) if args.train_cap else 0,
        "base_split": str(args.base_split),
        "test_identity": identity,
        "frac_test_genomes_in_train_window": test_mass_in_window(te_years, cap),
        "per_year_counts": {
            "train_candidate": {
                str(int(y)): int(n) for y, n in sorted(
                    pd.to_numeric(tr_cand.collection_year, errors="coerce")
                    .value_counts().items())},
            "train_final": {
                str(int(y)): int(n) for y, n in sorted(
                    tr_years.value_counts().items())},
            "test": {
                str(int(y)): int(n) for y, n in sorted(
                    te_years.value_counts().items())},
        },
        "year_tvd": {
            "train_vs_test": m32.year_tvd(tr_final.collection_year,
                                          te_cand.collection_year),
        },
        "n_train_candidate": int(len(tr_cand)),
        "n_train_final": int(len(tr_final)),
        "n_test_final": int(len(te_cand)),
        "requested_seed": int(args.seed),
        "test_fraction_genomes": float(len(te_cand) / len(dev)),
        "arrays_sha256": arrays_sha256(arrays),
    }
    summary = {
        "train_year_cap": int(cap),
        "n_train_candidate": int(len(tr_cand)),
        "n_train_final": int(len(tr_final)),
        "n_test_final": int(len(te_cand)),
        "train_year_max": int(invariants["train_year_max"]),
        "test_year_min": int(invariants["test_year_min"]),
        "test_year_max": int(invariants["test_year_max"]),
        "year_tvd_final": contract["year_tvd"]["train_vs_test"],
        "frac_test_genomes_in_train_window": contract[
            "frac_test_genomes_in_train_window"],
        "test_idx_matches_frozen": identity.get("test_idx_matches_frozen", False),
    }
    return arrays, index, contract, summary


def _bind_tier(name: str, cap: int):
    """Freeze the (name, cap) pair into a 32-style builder signature."""
    def build(labels, genomes, args, m15, label_sha):
        return build_curve_split(labels, genomes, args, m15, label_sha, name, cap)
    return build


def nested_train_sides(ready: dict) -> dict:
    """Curve tiers must nest: a wider window never drops a train genome row."""
    seen: set[int] = set()
    out: dict[str, dict] = {}
    for name in sorted(CURVE_WINDOWS, key=lambda n: CURVE_WINDOWS[n]):
        if name not in ready:
            continue
        tr = set(np.asarray(ready[name][0]["train_idx"]).tolist())
        lost = seen - tr
        if lost:
            raise ValueError(
                f"{name}: train side is not a superset of the narrower tier "
                f"({len(lost)} label rows dropped — windows must nest)")
        out[name] = {"n_train_idx": len(tr), "added_vs_previous": len(tr) - len(seen)}
        seen = tr
    return out


def write_sidecars(paths: list[Path]) -> None:
    for path in paths:
        digest = sha256_file(path)
        path.with_suffix(path.suffix + ".sha256").write_text(
            f"{digest}  {path.name}\n")


def self_check() -> int:
    """Pure-logic assertions on synthetic inputs; no artifact is read."""
    m32 = load_module("amr_32_era_splits",
                      REPO / "scripts/32_era_matched_splits.py")

    # family predicates come from 32 (shared with the era-matched recipe)
    assert m32.train_candidate(frozenset({"TEM"}))
    assert not m32.train_candidate(frozenset({"TEM", "CTX-M"}))
    assert m32.test_candidate_pure(frozenset({"CTX-M"}))
    assert not m32.test_candidate_pure(frozenset({"CTX-M", "TEM"}))

    # year masks: missing year excluded, bounds respected
    fsets = pd.Series([frozenset({"TEM"}), frozenset({"SHV"}),
                       frozenset({"CTX-M"}), frozenset({"TEM"})])
    years = pd.Series([2009, 2010, 2015, float("nan")])
    trm = train_mask(fsets, years)
    assert trm.tolist() == [True, False, False, False], trm.tolist()
    tem = test_mask(fsets, years)
    # only the pure-CTX-M@2015 row qualifies (TEM@2009/SHV@2010/TEM@nan do not)
    assert tem.tolist() == [False, False, True, False], tem.tolist()
    tem2 = test_mask(pd.Series([frozenset({"CTX-M"})]), pd.Series([2017]))
    assert tem2.tolist() == [True]
    tem3 = test_mask(pd.Series([frozenset({"CTX-M"})]), pd.Series([2018]))
    assert tem3.tolist() == [False]
    tem4 = test_mask(pd.Series([frozenset({"CTX-M"})]), pd.Series([2009]))
    assert tem4.tolist() == [False]

    # deterministic train cap
    frame = pd.DataFrame({"genome_id": ["g3", "g1", "g9", "g2"],
                          "collection_year": ["2008"] * 4})
    capped = select_train_cap(frame, 2)
    assert sorted(capped.genome_id) == ["g1", "g2"], capped.genome_id.tolist()
    assert len(select_train_cap(frame, 10)) == 4
    try:
        select_train_cap(frame, 0)
    except ValueError as exc:
        assert "positive" in str(exc)
    else:
        raise AssertionError("select_train_cap accepted cap=0")

    # guard invariants: happy path + each violation
    def _mk(year_tr, year_te, tr_fam="TEM", overlap=False):
        tr = pd.DataFrame({"genome_id": ["t1"] if not overlap else ["t1", "x"],
                           "collection_year": [year_tr]})
        te = pd.DataFrame({"genome_id": ["e1"] if not overlap else ["e1", "x"],
                           "collection_year": [year_te]})
        fsets = pd.Series([frozenset({tr_fam}), frozenset({tr_fam})]
                          if not overlap else
                          [frozenset({tr_fam}), frozenset({tr_fam}),
                           frozenset({tr_fam})])
        return tr, te, fsets

    tr, te, fs = _mk(2009, 2015)
    inv = guard_invariants(tr, te, fs.iloc[:1])
    assert inv == {"train_year_cap": 2009, "train_year_max": 2009,
                   "test_year_min": 2015, "test_year_max": 2015,
                   "train_has_ctxm": False, "genome_overlap": 0}, inv

    tr, te, fs = _mk(2010, 2015)
    try:
        guard_invariants(tr, te, fs.iloc[:1])
    except ValueError as exc:
        assert "leaks post-2009" in str(exc)
    else:
        raise AssertionError("guard accepted 2010 train sample")

    tr, te, fs = _mk(2009, 2018)
    try:
        guard_invariants(tr, te, fs.iloc[:1])
    except ValueError as exc:
        assert "outside" in str(exc)
    else:
        raise AssertionError("guard accepted 2018 test sample")

    tr, te, fs = _mk(2009, 2015, tr_fam="CTX-M")
    try:
        guard_invariants(tr, te, fs.iloc[:1])
    except ValueError as exc:
        assert "CTX-M" in str(exc)
    else:
        raise AssertionError("guard accepted CTX-M train genome")

    tr, te, fs = _mk(2009, 2015)
    tr = pd.DataFrame({"genome_id": ["t1"], "collection_year": [None]})
    try:
        guard_invariants(tr, te, pd.Series([frozenset({"TEM"})]))
    except ValueError as exc:
        assert "missing" in str(exc)
    else:
        raise AssertionError("guard accepted missing train year")

    # disjoint-support TVD is 1.0 by construction
    tvd = m32.year_tvd(pd.Series(["2009"] * 3), pd.Series(["2015"] * 2))
    assert abs(tvd - 1.0) < 1e-12, tvd

    # ---- B4a.2 curve tiers: naming, cap parameterization, nesting, identity --
    assert curve_window("early_warning_le2013") == "le2013"
    try:
        curve_window("early_warning")
    except ValueError as exc:
        assert "curve tier" in str(exc)
    else:
        raise AssertionError("curve_window accepted the frozen split name")
    assert sorted(CURVE_WINDOWS.values()) == [2009, 2011, 2013, 2015, 2017]
    assert resolve_splits("curve") == list(CURVE_WINDOWS)
    assert resolve_splits(" early_warning , curve ") == ["early_warning",
                                                        *CURVE_WINDOWS]
    try:
        resolve_splits("early_warning,early_warning")
    except ValueError as exc:
        assert "duplicate" in str(exc)
    else:
        raise AssertionError("resolve_splits accepted duplicate names")

    # train_mask honours the cap: SHV@2010 joins at cap 2011, never at 2009
    trm_2011 = train_mask(fsets, years, 2011)
    assert trm_2011.tolist() == [True, True, False, False], trm_2011.tolist()
    assert train_mask(fsets, years).tolist() == trm.tolist()
    # the test mask never depends on the cap -> the test side is frozen
    tem_2011 = test_mask(fsets, years)
    assert tem_2011.tolist() == tem.tolist()

    # guard invariants are cap-aware
    tr, te, fs = _mk(2011, 2015)
    inv = guard_invariants(tr, te, fs.iloc[:1], 2011)
    assert inv["train_year_cap"] == 2011 and inv["train_year_max"] == 2011, inv
    try:
        guard_invariants(tr, te, fs.iloc[:1], 2009)
    except ValueError as exc:
        assert "leaks post-2009" in str(exc)
    else:
        raise AssertionError("guard ignored the 2009 cap for a 2011 sample")
    for bad_cap, needle in ((2008, "below the frozen warning window"),
                            (2018, "past the")):
        try:
            guard_invariants(tr, te, fs.iloc[:1], bad_cap)
        except ValueError as exc:
            assert needle in str(exc), (bad_cap, exc)
        else:
            raise AssertionError(f"guard accepted cap={bad_cap}")

    # test mass inside the window is the curve's mechanical x-axis companion
    mass = test_mass_in_window(pd.Series([2009.0, 2010.0, 2011.0, 2012.0]), 2011)
    assert abs(mass - 0.75) < 1e-12, mass
    assert test_mass_in_window(pd.Series([2015.0]), 2009) == 0.0
    assert pd.isna(test_mass_in_window(pd.Series([float("nan")]), 2011))

    # windows must nest: superset ok, a dropped row aborts
    def _tier(train_idx):
        return ({"train_idx": np.asarray(train_idx, dtype=np.int64)}, None, None)
    ready = {"early_warning_le2011": _tier([1, 2, 3]),
             "early_warning_le2013": _tier([1, 2, 3, 4, 5]),
             "early_warning_le2009": _tier([1, 2])}
    nest = nested_train_sides(ready)
    assert [n for n in nest] == ["early_warning_le2009", "early_warning_le2011",
                                 "early_warning_le2013"], list(nest)
    assert nest["early_warning_le2011"]["added_vs_previous"] == 1, nest
    assert nest["early_warning_le2013"]["n_train_idx"] == 5, nest
    broken = {"early_warning_le2009": _tier([1, 2, 9]),
              "early_warning_le2011": _tier([1, 2])}
    try:
        nested_train_sides(broken)
    except ValueError as exc:
        assert "not a superset" in str(exc)
    else:
        raise AssertionError("nesting check accepted a shrinking train side")

    # tier test side must equal the frozen test side byte-for-byte
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp) / "early_warning.npz"
        np.savez(base, test_idx=np.asarray([7, 8, 9], dtype=np.int64),
                 train_idx=np.asarray([0], dtype=np.int64))
        ok = check_test_identity({"test_idx": np.asarray([7, 8, 9], dtype=np.int64)},
                                base)
        assert ok["checked"] and ok["test_idx_matches_frozen"] and ok["test_rows"] == 3, ok
        assert check_test_identity(
            {"test_idx": np.asarray([7, 8, 9], dtype=np.int64)},
            Path(tmp) / "absent.npz")["checked"] is False
        try:
            check_test_identity({"test_idx": np.asarray([7, 8], dtype=np.int64)}, base)
        except ValueError as exc:
            assert "differs from the frozen" in str(exc)
        else:
            raise AssertionError("identity check accepted a different test side")
        # le2009 additionally pins the train side to the published artifact
        pinned = {"test_idx": np.asarray([7, 8, 9], dtype=np.int64),
                  "train_idx": np.asarray([0], dtype=np.int64)}
        ok_tr = check_test_identity(pinned, base, train_must_match=True)
        assert ok_tr["train_idx_matches_frozen"] and ok_tr["train_rows"] == 1, ok_tr
        try:
            check_test_identity({**pinned, "train_idx": np.asarray([5], dtype=np.int64)},
                                base, train_must_match=True)
        except ValueError as exc:
            assert "le2009 train_idx differs" in str(exc)
        else:
            raise AssertionError("identity check accepted a different train side")
    print("SELF-CHECK OK")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR,
                    help="frozen B4a split directory (only for --splits "
                         "early_warning; re-running byte-verifies the artifact)")
    ap.add_argument("--curve-out-dir", type=Path, default=DEFAULT_CURVE_OUT_DIR,
                    help="root for the B4a.2 time-to-value tiers; each tier "
                         "lands in <root>/<window>/<name>.<ext>")
    ap.add_argument("--base-split", type=Path,
                    default=DEFAULT_OUT_DIR / (SPLIT_NAME + ".npz"),
                    help="frozen early_warning npz used for the tier "
                         "test-side identity check (missing = recorded "
                         "as unverified, never as a pass)")
    ap.add_argument("--splits", default=SPLIT_NAME,
                    help="comma-separated split names, or 'curve' for the "
                         "five B4a.2 time-to-value tiers "
                         "(early_warning_le2009/le2011/le2013/le2015/le2017)")
    ap.add_argument("--train-cap", type=int, default=0,
                    help="optional sensitivity cap on train genomes "
                         "(0 = full information set up to the window cap; "
                         "era cap N/A: the window is the manipulated axis)")
    ap.add_argument("--seed", type=int, default=REQUESTED_SEED,
                    help="run-config fingerprint only; the split is deterministic")
    ap.add_argument("--self-check", action="store_true",
                    help="pure-logic self-test; reads no repository artifact")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()

    m15 = load_module("amr_15_splits", REPO / "scripts/15_make_splits.py")
    labels, genomes = m15.load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    builders = {SPLIT_NAME: build_early_warning,
                **{name: _bind_tier(name, cap)
                   for name, cap in CURVE_WINDOWS.items()}}
    names = resolve_splits(args.splits)
    if not names:
        raise ValueError("no splits requested")
    unknown = set(names) - set(builders)
    if unknown:
        raise ValueError(f"unknown splits: {sorted(unknown)}")
    if args.curve_out_dir.resolve() == args.out_dir.resolve():
        raise ValueError(
            "curve tiers must not be written into the frozen split directory")

    ready, status = {}, {}
    for name in names:
        try:
            arrays, index, contract, summary = builders[name](
                labels, genomes, args, m15, label_sha)
            ready[name] = (arrays, index, contract)
            status[name] = {"status": "READY",
                            **{k: len(arrays[k + "_idx"])
                               for k in ("train", "test", "excluded")},
                            **summary}
        except (ValueError, FileNotFoundError) as exc:
            status[name] = {"status": "UNAVAILABLE", "reason": str(exc)}
            raise ValueError(f"{name}: {exc}") from exc

    nesting = nested_train_sides(ready)
    for name, counts in nesting.items():
        status[name]["nesting"] = counts

    # The frozen artifact and the curve tiers live in different directories;
    # availability.json is written per directory, listing only that directory.
    targets: dict[Path, list[str]] = {}
    for name in ready:
        tdir = (args.out_dir if name == SPLIT_NAME
                else args.curve_out_dir / curve_window(name))
        targets.setdefault(tdir, []).append(name)
    for tdir, tnames in targets.items():
        for name in tnames:
            arrays, index, contract = ready[name]
            m15.freeze(tdir, name, arrays, index, contract)
            write_sidecars([tdir / (name + suffix)
                            for suffix in (".npz", ".csv", ".json")])
        tdir.mkdir(parents=True, exist_ok=True)
        report: dict = {}
        if any(name != SPLIT_NAME for name in tnames):
            # tier reports carry the frozen-artifact reference they were checked
            # against; the frozen directory's availability.json stays as frozen
            report["base_split"] = str(args.base_split)
            report["base_split_npz_sha256"] = (
                sha256_file(args.base_split) if args.base_split.is_file() else None)
        report["labels_sha256"] = label_sha
        report["splits"] = {name: status[name] for name in tnames}
        (tdir / "availability.json").write_text(json.dumps(report, indent=2) + "\n")
        print(json.dumps(report, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
