#!/usr/bin/env python3
"""Freeze era-controlled family-extrapolation splits (Task B2 controlled experiment).

The frozen ``family`` split holds out pure CTX-M genomes against a pure TEM/SHV
train, but its train spans 1996-2022 (incl. missing years) while its test stops
at 2017 -- era drift is entangled with family novelty, so its rescue evidence is
post-hoc only (results/rescue_decomposition). These two NEW splits manipulate
the two axes independently; nothing under data/processed/splits/ is touched and
both are written to a new directory (default
data/processed/splits_era_matched/) in the exact 15_make_splits freeze style
(npz + csv + json contract with arrays_sha256/labels_sha256, plus sha256
sidecars):

family_era_matched  -- family novelty WITH era controlled. Train = pure
TEM/SHV genomes whose collection_year lies in the shared support window
[era_lo, era_hi] (derived as the intersection of both candidate pools'
non-missing year ranges; here 2003-2017), additionally capped per year at
ceil(year_cap_ratio x n_test(year)) so no train year carries more than
year_cap_ratio times the test mass of that year (deterministic genome_id
order; ratio default 5.0, recorded in the contract together with the full
per-year counts and the year-marginal TVD before/after). Test = pure CTX-M
genomes in the same window. Missing-year and out-of-window genomes are
excluded, so test years are a subset of train years and vice versa (no
temporal extrapolation on either side).

family_era_double_new -- family novelty AND era extrapolation together. Train
= pure TEM/SHV genomes with collection_year <= 2017; test = genomes carrying
CTX-M (families contains CTX-M) with collection_year >= 2018. Pure CTX-M has
zero post-2017 genomes, so the test side necessarily keeps co-carriages
(recorded in the contract as a dilution caveat, never presented as a clean
family holdout). Missing years stay excluded and an empty side fails.

Same fail-closed discipline as the four frozen splits: existing outputs are
compared BEFORE any write (freeze() aborts on contract or index drift), the
labels file is fingerprinted via labels_sha256, validate_arrays runs before
freezing, KPC case-reserved genomes (nonempty holdout_reason) never enter
development sides. Changed data/config requires a new --out-dir.

Pure-logic helpers (family side assignment, window derivation, per-year cap
selection, year TVD) are exercised by tests/test_era_matched.py via the
``--self-check`` subprocess (rescue_decomposition precedent; no importlib
load, test_ci_hygiene whitelist untouched, no gitignored artifact read).

Usage (repo root): .venv/bin/python scripts/32_era_matched_splits.py
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import arrays_sha256, sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_OUT_DIR = REPO / "data/processed/splits_era_matched"

TRAIN_FAMILIES = frozenset({"TEM", "SHV"})
HOLDOUT_FAMILY = "CTX-M"
YEAR_CAP_RATIO = 5.0
REQUESTED_SEED = 42  # run-config fingerprint only; both splits are deterministic


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def family_of(families: str) -> frozenset[str]:
    """Genome-level ``families`` cell -> family set (empty cell -> empty set)."""
    return frozenset(s for s in str(families).split(";") if s)


def train_candidate(fset: frozenset[str]) -> bool:
    """Pure TEM/SHV: nonempty and a subset of {TEM, SHV} (co-carriers excluded)."""
    return bool(fset) and fset <= TRAIN_FAMILIES


def test_candidate_pure(fset: frozenset[str]) -> bool:
    """Pure CTX-M only (the frozen family split's test criterion)."""
    return fset == frozenset({HOLDOUT_FAMILY})


def test_candidate_carrier(fset: frozenset[str]) -> bool:
    """Any CTX-M carrier (co-carriages retained; double-new dilution caveat)."""
    return HOLDOUT_FAMILY in fset


def derive_window(train_years: pd.Series, test_years: pd.Series) -> tuple[int, int]:
    """Shared era support = intersection of both pools' non-missing year ranges."""
    tr = pd.to_numeric(train_years, errors="coerce").dropna()
    te = pd.to_numeric(test_years, errors="coerce").dropna()
    if tr.empty or te.empty:
        raise ValueError("era window needs non-missing years on both candidate pools")
    lo = int(max(tr.min(), te.min()))
    hi = int(min(tr.max(), te.max()))
    if lo > hi:
        raise ValueError(f"no shared year window between candidates: {lo}..{hi}")
    return lo, hi


def per_year_caps(test_years: pd.Series, ratio: float, window: tuple[int, int]
                  ) -> dict[int, int]:
    """Train cap per year: ceil(ratio x test mass of that year), inside window."""
    if ratio <= 0:
        raise ValueError("year cap ratio must be positive")
    years = pd.to_numeric(test_years, errors="coerce")
    counts = years[(years >= window[0]) & (years <= window[1])].value_counts()
    return {int(y): int(math.ceil(ratio * int(n))) for y, n in sorted(counts.items())}


def cap_train_indices(frame: pd.DataFrame, year_col: str, caps: dict[int, int]
                      ) -> list[int]:
    """Deterministic per-year downsampling: genome_id ascending, first cap(y).

    frame must already be restricted to the era window; positions returned are
    positions WITHIN frame (not label-row indices).
    """
    keep: list[int] = []
    years = pd.to_numeric(frame[year_col], errors="coerce")
    for year, group in frame.groupby(years, sort=True):
        cap = caps.get(int(year))
        if cap is None or cap <= 0:
            continue
        order = np.argsort(group.genome_id.to_numpy(), kind="stable")
        keep.extend(group.index.to_numpy()[order[:cap]].tolist())
    return sorted(keep)


def year_tvd(years_a: pd.Series, years_b: pd.Series) -> float:
    """Total variation distance of the collection-year marginals (nan rows dropped)."""
    a = pd.to_numeric(years_a, errors="coerce").dropna()
    b = pd.to_numeric(years_b, errors="coerce").dropna()
    if a.empty or b.empty:
        return float("nan")
    support = sorted(set(a.unique()) | set(b.unique()))
    pa = a.value_counts().reindex(support, fill_value=0).to_numpy(dtype=float) / len(a)
    pb = b.value_counts().reindex(support, fill_value=0).to_numpy(dtype=float) / len(b)
    return float(0.5 * np.abs(pa - pb).sum())


def build_arrays(labels: pd.DataFrame, genomes: pd.DataFrame, assignment: dict[str, str],
                 label_sha: str) -> tuple[dict, pd.DataFrame]:
    """15_make_splits array layout: per-side label-row indices + group_ids + SHA."""
    arrays = {side + "_idx": np.flatnonzero(labels.genome_id.map(assignment).eq(side))
              for side in ("train", "test", "excluded")}
    arrays["group_ids"] = np.array([str(g) for g in labels.genome_id])
    arrays["labels_sha256"] = np.str_(label_sha)
    index = genomes.copy()
    index["split"] = index.genome_id.map(assignment)
    index["group_id"] = index.genome_id
    return arrays, index


def build_family_era_matched(labels, genomes, args, m15, label_sha):
    dev = genomes[genomes.holdout_reason.eq("")].reset_index(drop=True)
    fsets = dev.families.map(family_of)
    years = pd.to_numeric(dev.collection_year, errors="coerce")
    tr_cand = dev[fsets.map(train_candidate)]
    te_cand = dev[fsets.map(test_candidate_pure)]
    window = derive_window(tr_cand.collection_year, te_cand.collection_year)
    tr_win = tr_cand[(years.loc[tr_cand.index] >= window[0])
                     & (years.loc[tr_cand.index] <= window[1])]
    te_win = te_cand[(years.loc[te_cand.index] >= window[0])
                     & (years.loc[te_cand.index] <= window[1])]
    if tr_win.empty or te_win.empty:
        raise ValueError("era window leaves an empty side")
    caps = per_year_caps(te_win.collection_year, args.year_cap_ratio, window)
    keep_positions = cap_train_indices(tr_win.reset_index(drop=True),
                                       "collection_year", caps)
    tr_final = tr_win.iloc[keep_positions]
    if tr_final.empty or te_win.empty:
        raise ValueError("era-matched selection leaves an empty side")
    tr_years = pd.to_numeric(tr_final.collection_year, errors="coerce")
    te_years = pd.to_numeric(te_win.collection_year, errors="coerce")
    if not set(te_years.unique()) <= set(tr_years.unique()):
        raise ValueError("era-matched test years escape the capped train support")
    if not set(tr_years.unique()) <= set(te_years.unique()):
        raise ValueError("era-matched capped train years escape the test support")

    assignment = {g: "excluded" for g in genomes.genome_id}
    assignment.update({g: "train" for g in tr_final.genome_id})
    assignment.update({g: "test" for g in te_win.genome_id})
    arrays, index = build_arrays(labels, genomes, assignment, label_sha)
    m15.validate_arrays(labels, arrays)

    contract = {
        "schema_version": 2,
        "split": "family_era_matched",
        "sample_unit": "genome_id x drug",
        "labels_sha256": str(arrays["labels_sha256"]),
        "group_key": "genome_id",
        "purpose": "era_matched_family_extrapolation",
        "holdout_policy": "exclude all nonempty holdout_reason",
        "family_policy": ("pure TEM/SHV train vs pure CTX-M test; exclude "
                          "co-carriers (frozen family criterion)"),
        "era_window": [int(window[0]), int(window[1])],
        "era_window_policy": ("intersection of both candidates' non-missing "
                              "collection-year ranges; missing years excluded"),
        "year_cap_ratio": float(args.year_cap_ratio),
        "year_cap_policy": ("per-year train cap = ceil(ratio x n_test(year)); "
                            "within-year selection = genome_id ascending"),
        "per_year_counts": {
            "train_candidate_in_window": {
                str(int(y)): int(n) for y, n in sorted(
                    pd.to_numeric(tr_win.collection_year, errors="coerce")
                    .value_counts().items())},
            "train_final": {
                str(int(y)): int(n) for y, n in sorted(
                    pd.to_numeric(tr_final.collection_year, errors="coerce")
                    .value_counts().items())},
            "test": {str(int(y)): int(n) for y, n in sorted(te_years.value_counts().items())},
        },
        "year_tvd": {
            "train_candidate_vs_test": year_tvd(tr_win.collection_year, te_win.collection_year),
            "train_final_vs_test": year_tvd(tr_final.collection_year, te_win.collection_year),
        },
        "requested_seed": int(args.seed),
        "test_fraction_genomes": float(len(te_win) / len(dev)),
        "arrays_sha256": arrays_sha256(arrays),
    }
    return arrays, index, contract, {
        "n_train_candidate": int(len(tr_cand)),
        "n_test_candidate": int(len(te_cand)),
        "n_train_final": int(len(tr_final)),
        "n_test_final": int(len(te_win)),
        "era_window": [int(window[0]), int(window[1])],
        "year_tvd_final": contract["year_tvd"]["train_final_vs_test"],
    }


def build_family_era_double_new(labels, genomes, args, m15, label_sha):
    dev = genomes[genomes.holdout_reason.eq("")].reset_index(drop=True)
    fsets = dev.families.map(family_of)
    years = pd.to_numeric(dev.collection_year, errors="coerce")
    tr_final = dev[fsets.map(train_candidate) & years.le(2017)]
    te_final = dev[fsets.map(test_candidate_carrier) & years.ge(2018)]
    if tr_final.empty:
        raise ValueError("double-new train empty (pure TEM/SHV <= 2017)")
    if te_final.empty:
        raise ValueError("double-new test empty (CTX-M carriers >= 2018)")
    tr_years = pd.to_numeric(tr_final.collection_year, errors="coerce")
    te_years = pd.to_numeric(te_final.collection_year, errors="coerce")
    if not (tr_years.max() < te_years.min()):
        raise ValueError("double-new test is not strictly after the train era")

    assignment = {g: "excluded" for g in genomes.genome_id}
    assignment.update({g: "train" for g in tr_final.genome_id})
    assignment.update({g: "test" for g in te_final.genome_id})
    arrays, index = build_arrays(labels, genomes, assignment, label_sha)
    m15.validate_arrays(labels, arrays)

    purity = int(sum(1 for f in fsets.loc[te_final.index] if f == frozenset({HOLDOUT_FAMILY})))
    contract = {
        "schema_version": 2,
        "split": "family_era_double_new",
        "sample_unit": "genome_id x drug",
        "labels_sha256": str(arrays["labels_sha256"]),
        "group_key": "genome_id",
        "purpose": "family_and_era_extrapolation",
        "holdout_policy": "exclude all nonempty holdout_reason",
        "family_policy": ("train = pure TEM/SHV (co-carriers excluded); test = any "
                          "CTX-M carrier (co-carriages RETAINED: pure CTX-M has 0 "
                          "post-2017 genomes, so this arm is a diluted family-OOV "
                          "contrast, never a clean holdout)"),
        "train_year_max": int(tr_years.max()),
        "test_year_min": int(te_years.min()),
        "era_policy": ("train collection_year <= 2017, test collection_year >= 2018, "
                       "missing years excluded (strict temporal extrapolation)"),
        "test_pure_ctxm_genomes": purity,
        "test_co_carrier_genomes": int(len(te_final) - purity),
        "year_tvd": {"train_vs_test": year_tvd(tr_final.collection_year, te_final.collection_year)},
        "requested_seed": int(args.seed),
        "test_fraction_genomes": float(len(te_final) / len(dev)),
        "arrays_sha256": arrays_sha256(arrays),
    }
    return arrays, index, contract, {
        "n_train_final": int(len(tr_final)),
        "n_test_final": int(len(te_final)),
        "n_test_pure": purity,
        "train_year_max": int(tr_years.max()),
        "test_year_min": int(te_years.min()),
    }


def write_sidecars(paths: list[Path]) -> None:
    for path in paths:
        digest = sha256_file(path)
        path.with_suffix(path.suffix + ".sha256").write_text(f"{digest}  {path.name}\n")


def self_check() -> int:
    """Pure-logic assertions on synthetic inputs; no artifact is read."""
    assert train_candidate(frozenset({"TEM"}))
    assert train_candidate(frozenset({"TEM", "SHV"}))
    assert not train_candidate(frozenset())
    assert not train_candidate(frozenset({"TEM", "CTX-M"}))
    assert test_candidate_pure(frozenset({"CTX-M"}))
    assert not test_candidate_pure(frozenset({"CTX-M", "TEM"}))
    assert test_candidate_carrier(frozenset({"CTX-M", "TEM"}))
    assert not test_candidate_carrier(frozenset({"TEM"}))

    tr_years = pd.Series(["2005", "2010", "2015", "2015", ""])
    te_years = pd.Series(["2008", "2015"])
    assert derive_window(tr_years, te_years) == (2008, 2015)
    try:
        derive_window(pd.Series(["2000"]), pd.Series(["2010"]))
    except ValueError as exc:
        assert "no shared year window" in str(exc)
    else:
        raise AssertionError("derive_window accepted disjoint windows")

    caps = per_year_caps(pd.Series(["2008", "2015", "2015", "2015"]), ratio=2.0,
                         window=(2008, 2015))
    assert caps == {2008: 2, 2015: 6}, caps

    frame = pd.DataFrame({
        "genome_id": ["g3", "g1", "g9", "g2", "g8", "g7"],
        "collection_year": ["2008", "2008", "2008", "2015", "2015", "2015"],
    })
    kept = cap_train_indices(frame, "collection_year", {2008: 2, 2015: 2})
    kept_ids = sorted(frame.loc[kept].genome_id)
    assert kept_ids == ["g1", "g2", "g3", "g7"], kept_ids  # genome_id order, first cap
    assert cap_train_indices(frame, "collection_year", {2015: 2}) == [3, 5]

    tvd_same = year_tvd(pd.Series(["2015"] * 5), pd.Series(["2015"] * 3))
    assert abs(tvd_same - 0.0) < 1e-12, tvd_same
    tvd_disjoint = year_tvd(pd.Series(["2015", "2015"]), pd.Series(["2010", "2010"]))
    assert abs(tvd_disjoint - 1.0) < 1e-12, tvd_disjoint
    tvd_half = year_tvd(pd.Series(["2015"] * 3 + ["2010"]), pd.Series(["2015", "2010"]))
    # train shares {2010: .25, 2015: .75}, test {2010: .5, 2015: .5} -> TVD .25
    assert abs(tvd_half - 0.25) < 1e-12, tvd_half
    assert math.isnan(year_tvd(pd.Series(["", ""]), pd.Series(["2015"])))
    print("SELF-CHECK OK")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--splits", default="family_era_matched,family_era_double_new")
    ap.add_argument("--year-cap-ratio", type=float, default=YEAR_CAP_RATIO)
    ap.add_argument("--seed", type=int, default=REQUESTED_SEED,
                    help="run-config fingerprint only; both splits are deterministic")
    ap.add_argument("--self-check", action="store_true",
                    help="pure-logic self-test; reads no repository artifact")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()

    m15 = load_module("amr_15_splits", REPO / "scripts/15_make_splits.py")

    labels, genomes = m15.load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    builders = {
        "family_era_matched": build_family_era_matched,
        "family_era_double_new": build_family_era_double_new,
    }
    names = args.splits.split(",")
    if set(names) - set(builders):
        raise ValueError(f"unknown splits: {sorted(set(names) - set(builders))}")

    ready, status = {}, {}
    for name in names:
        try:
            arrays, index, contract, summary = builders[name](
                labels, genomes, args, m15, label_sha)
            ready[name] = (arrays, index, contract)
            status[name] = {"status": "READY",
                            **{k: len(arrays[k + "_idx"]) for k in ("train", "test", "excluded")},
                            **summary}
        except (ValueError, FileNotFoundError) as exc:
            status[name] = {"status": "UNAVAILABLE", "reason": str(exc)}
            raise ValueError(f"{name}: {exc}") from exc

    for name, (arrays, index, contract) in ready.items():
        m15.freeze(args.out_dir, name, arrays, index, contract)
        write_sidecars([args.out_dir / (name + suffix)
                        for suffix in (".npz", ".csv", ".json")])
    args.out_dir.mkdir(parents=True, exist_ok=True)
    report = {"labels_sha256": label_sha, "splits": status}
    (args.out_dir / "availability.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
