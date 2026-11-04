#!/usr/bin/env python3
"""H2 extension: era-matched single-symbol holdouts for the UNUSED feasible
symbols of the non-bla spaces (phase C of the rescue-law generalization test).

scripts/40 froze five arms (sul1, sul2, dfrA14, aac(3)-IIe, qnrS1) out of the 35
feasible cells of ``results/rescue_law_generalization/feasibility_matrix.csv``;
13 remaining symbols (14 space x symbol combinations, 23 feasible cells) were
left unrun. This script freezes exactly those, so the H2 mechanism claim ("the
held family must still carry within-family observed variation") can be tested as
a *quantitative* dose-response instead of a five-point anecdote.

Nothing here is reimplemented: the recipe is scripts/40's ``build_arm`` (which in
turn calls scripts/32's ``build_family_era_holdout`` + scripts/15's ``freeze``),
so the only difference from the five frozen arms is which symbol plays the role
of "family". The arm list is *derived from the frozen feasibility matrix* (every
(space, symbol) with >=1 feasible cell that is not already frozen in the v1
splits directory), never typed by hand.

Reuse instead of re-derivation (the extractable universe must stay byte-identical
to the one the ESMC-600M pool was built on), checked fail-closed before any
split is written:

  * the v1 ``labels_<space>_extractable_genome_drug.csv`` is copied read-only
    into ``results/rescue_law_generalization_v2/`` and the two copies plus the
    ``labels_sha256`` recorded inside the scripts/39 pool npz must all agree;
  * the v1 pool npz and gene inventory are only ever opened for reading;
  * the five frozen v1 arms are excluded by name, and their availability json is
    read to prove the exclusion matches the actual frozen symbols.

Symbols that cannot support an era-matched pure-carrier split (no shared-year
support, empty side after the cap) are recorded as ``NOT_FEASIBLE`` with the
builder's own exception text and skipped; no partial split is ever published.

Outputs (default ``results/rescue_law_generalization_v2``):
  splits/<space>_era_matched_<symbol>.{npz,csv,json} + .sha256 (15号 contract,
  schema_version 2), ``labels_<space>_extractable_genome_drug.csv`` copies with
  .sha256 sidecars, ``splits/availability_<space>.json`` (+ .sha256) carrying the
  per-arm status/counts, and ``splits/arm_plan_v2.json`` (+ .sha256) carrying the
  derived arm plan and the fail-closed input attestations.

Usage (repo root):
  .venv/bin/python scripts/41_nonbla_holdout_splits_v2.py --space sul_dfr
  .venv/bin/python scripts/41_nonbla_holdout_splits_v2.py            # all spaces
  pure logic only:  .venv/bin/python scripts/41_nonbla_holdout_splits_v2.py --self-check
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import sha256_file  # noqa: E402

V1 = REPO / "results/rescue_law_generalization"
V2 = REPO / "results/rescue_law_generalization_v2"
DEFAULT_V1_SPLITS = V1 / "splits"
DEFAULT_OUT_DIR = V2 / "splits"
SPACES = ("sul_dfr", "amg", "fq")
YEAR_CAP_RATIO = 5.0  # same cap scripts/40 used for the five frozen arms


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_40():
    return load_module("amr_40_holdout", REPO / "scripts/40_nonbla_holdout_splits.py")


def arm_plan(feasibility: pd.DataFrame, frozen: set[tuple[str, str]]) -> list[dict]:
    """(space, symbol) pairs with >=1 feasible cell that are not already frozen."""
    feas = feasibility[feasibility["cell_feasible"].astype(str).eq("True")]
    out: list[dict] = []
    for (space, symbol), sub in feas.groupby(["space", "holdout_symbol"], sort=True):
        if (str(space), str(symbol)) in frozen:
            continue
        out.append({"space": str(space), "holdout_symbol": str(symbol),
                    "n_feasible_cells": int(len(sub)),
                    "feasible_cells": sorted(f"{r.species} x {r.drug}"
                                             for r in sub.itertuples())})
    return out


def frozen_arms(v1_splits: Path) -> set[tuple[str, str]]:
    """(space, symbol) actually frozen by scripts/40, read from its availability json."""
    frozen: set[tuple[str, str]] = set()
    for space in SPACES:
        path = v1_splits / f"availability_{space}.json"
        if not path.is_file():
            raise SystemExit(f"missing v1 availability json: {path}")
        avail = json.loads(path.read_text())
        if avail.get("space") != space:
            raise SystemExit(f"{path.name}: space field says {avail.get('space')!r}")
        for held, s in avail.get("splits", {}).items():
            if s.get("status") != "READY":
                continue
            if s.get("split") != f"{space}_era_matched_{_safe(held)}":
                raise SystemExit(f"{path.name}: split name drift for {held!r}")
            frozen.add((space, str(held)))
    return frozen


def _safe(symbol: str) -> str:
    return load_40().safe_symbol(symbol)


def verify_label_copy(v1_labels: Path, pool_npz: Path, out_labels: Path) -> dict:
    """Copy the frozen extractable label table and attest the three shas agree."""
    if not v1_labels.is_file():
        raise SystemExit(f"missing v1 extractable label table: {v1_labels}")
    if not pool_npz.is_file():
        raise SystemExit(f"missing scripts/39 pool: {pool_npz}")
    with np.load(pool_npz, allow_pickle=False) as data:
        if "labels_sha256" not in data.files:
            raise SystemExit(f"pool {pool_npz.name} records no labels_sha256")
        pool_sha = str(data["labels_sha256"])
    src_sha = sha256_file(v1_labels)
    if pool_sha != src_sha:
        raise SystemExit(
            f"stale pool for {pool_npz.name}: labels_sha256 {pool_sha[:12]} != "
            f"extractable label table {src_sha[:12]}; re-run scripts/39 pool first")
    out_labels.parent.mkdir(parents=True, exist_ok=True)
    if out_labels.exists() and sha256_file(out_labels) != src_sha:
        raise SystemExit(f"{out_labels} exists and differs from {v1_labels}; "
                         "refusing to overwrite either")
    if not out_labels.exists():
        shutil.copyfile(v1_labels, out_labels)
    copy_sha = sha256_file(out_labels)
    if copy_sha != src_sha:
        raise SystemExit(f"label copy drifted: {copy_sha[:12]} != {src_sha[:12]}")
    sidecar = out_labels.with_suffix(out_labels.suffix + ".sha256")
    if not sidecar.exists():
        sidecar.write_text(f"{copy_sha}  {out_labels.name}\n")
    return {"space_labels_v1": str(v1_labels), "labels_sha256_v1": src_sha,
            "labels_sha256_pool": pool_sha, "labels_copy": str(out_labels),
            "labels_sha256_copy": copy_sha, "labels_copy_sidecar": str(sidecar)}


def build_space(space: str, arms: list[dict], out_dir: Path, labels: Path,
                year_cap_ratio: float) -> dict:
    """Freeze every planned arm of one space; NOT_FEASIBLE is recorded, never hidden."""
    m40 = load_40()
    m32 = load_module("amr_32_era_v2", REPO / "scripts/32_era_matched_splits.py")
    names = m40.split_names(space, [a["holdout_symbol"] for a in arms])
    report = {"generated_by": "scripts/41_nonbla_holdout_splits_v2.py", "space": space,
              "labels_file": str(labels), "labels_sha256": sha256_file(labels),
              "year_cap_ratio": year_cap_ratio, "splits": {}}
    for arm in arms:
        held = arm["holdout_symbol"]
        split = names[held]
        try:
            info = m40.build_arm(space, held, labels, out_dir, split, year_cap_ratio)
        except ValueError as exc:
            info = {"split": split, "holdout_symbol": held, "space": space,
                    "status": "NOT_FEASIBLE", "reason": str(exc),
                    "n_feasible_cells_v1": arm["n_feasible_cells"]}
        else:
            info["n_feasible_cells_v1"] = arm["n_feasible_cells"]
            info["feasible_cells_v1"] = arm["feasible_cells"]
        report["splits"][held] = info
    out_json = out_dir / f"availability_{space}.json"
    out_json.write_text(json.dumps(report, indent=2) + "\n")
    m32.write_sidecars([out_json])
    return report


def self_check() -> int:
    """Pure-logic assertions on synthetic inputs; reads no repository artifact."""
    feas = pd.DataFrame([
        {"space": "amg", "holdout_symbol": "sul2", "drug": "gentamicin",
         "species": "Escherichia coli", "cell_feasible": True},
        {"space": "amg", "holdout_symbol": "aadA1", "drug": "amikacin",
         "species": "Klebsiella pneumoniae", "cell_feasible": True},
        {"space": "amg", "holdout_symbol": "aadA1", "drug": "gentamicin",
         "species": "Escherichia coli", "cell_feasible": "True"},
        {"space": "amg", "holdout_symbol": "armA", "drug": "gentamicin",
         "species": "Klebsiella pneumoniae", "cell_feasible": False},
        {"space": "fq", "holdout_symbol": "sul2", "drug": "ciprofloxacin",
         "species": "Escherichia coli", "cell_feasible": True},
    ])
    plan = arm_plan(feas, {("amg", "sul2")})
    assert [(p["space"], p["holdout_symbol"], p["n_feasible_cells"]) for p in plan] == [
        ("amg", "aadA1", 2), ("fq", "sul2", 1)], plan
    assert plan[0]["feasible_cells"] == ["Escherichia coli x gentamicin",
                                        "Klebsiella pneumoniae x amikacin"], plan
    # an all-infeasible symbol never enters the plan
    assert ("amg", "armA") not in {(p["space"], p["holdout_symbol"]) for p in plan}

    import tempfile

    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        labels = root / "labels.csv"
        labels.write_text("genome_id,species,drug,sir,collection_year,families,"
                          "holdout_reason,n_records,n_resolved,testing_standards\n"
                          "g1,Escherichia coli,gentamicin,R,2010,aadA1,,1,1,CLSI\n")
        labels_sha = sha256_file(labels)
        pool = root / "pool.npz"
        np.savez(pool, ids=np.array(["g1"], dtype=np.str_),
                 labels_sha256=np.str_(labels_sha))
        out = root / "v2" / "labels.csv"
        att = verify_label_copy(labels, pool, out)
        assert att["labels_sha256_copy"] == att["labels_sha256_v1"] == att["labels_sha256_pool"]
        assert out.is_file() and out.read_text() == labels.read_text()
        assert Path(att["labels_copy_sidecar"]).is_file()
        # a re-run with an existing identical copy is a no-op, not a rewrite error
        assert verify_label_copy(labels, pool, out)["labels_sha256_copy"] == labels_sha
        # pool built on different labels aborts before anything is frozen
        other = root / "other.csv"
        other.write_text(labels.read_text() + "g2,Escherichia coli,gentamicin,S,2011,aadA1,,1,1,CLSI\n")
        try:
            verify_label_copy(other, pool, root / "v2" / "other.csv")
        except SystemExit as exc:
            assert "stale pool" in str(exc), exc
        else:
            raise AssertionError("verify_label_copy accepted a stale pool")
        # a diverging copy on disk aborts instead of overwriting
        diverged = root / "v2" / "labels.csv"
        diverged.write_text("tampered\n")
        try:
            verify_label_copy(labels, pool, diverged)
        except SystemExit as exc:
            assert "refusing to overwrite" in str(exc), exc
        else:
            raise AssertionError("verify_label_copy overwrote a diverged copy")
        # missing inputs abort
        try:
            verify_label_copy(root / "none.csv", pool, root / "x.csv")
        except SystemExit as exc:
            assert "missing v1 extractable" in str(exc), exc
        else:
            raise AssertionError("verify_label_copy accepted a missing label table")
    print("SELF-CHECK OK")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--space", default="all", choices=("all",) + SPACES)
    ap.add_argument("--arms", default="",
                    help="override the derived arm plan: comma-separated symbols "
                         "of --space (only valid with --space != all)")
    ap.add_argument("--feasibility", type=Path, default=V1 / "feasibility_matrix.csv")
    ap.add_argument("--v1-splits", type=Path, default=DEFAULT_V1_SPLITS)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--year-cap-ratio", type=float, default=YEAR_CAP_RATIO)
    ap.add_argument("--self-check", action="store_true",
                    help="pure-logic self-test; reads no repository artifact")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()
    if args.arms and args.space == "all":
        raise SystemExit("--arms override requires an explicit --space")

    feas = pd.read_csv(args.feasibility)
    frozen = frozen_arms(args.v1_splits)
    plan = arm_plan(feas, frozen)
    if args.arms:
        wanted = {a.strip() for a in args.arms.split(",") if a.strip()}
        plan = [p for p in plan if p["space"] == args.space and p["holdout_symbol"] in wanted]
        missing = wanted - {p["holdout_symbol"] for p in plan}
        if missing:
            raise SystemExit("--arms not in the derived plan (not feasible, already "
                             "frozen, or not a symbol of this space): " + str(sorted(missing)))
    if args.space != "all":
        plan = [p for p in plan if p["space"] == args.space]
    if not plan:
        raise SystemExit("derived arm plan is empty; nothing to freeze")

    by_space: dict[str, list[dict]] = {}
    for p in plan:
        by_space.setdefault(p["space"], []).append(p)

    attestations: dict[str, dict] = {}
    reports: dict[str, dict] = {}
    for space, arms in sorted(by_space.items()):
        pool = V1 / "embeddings" / f"genome_features_nonbla_{space}_esmc600m.npz"
        v1_labels = V1 / f"labels_{space}_extractable_genome_drug.csv"
        labels = args.out_dir.parent / v1_labels.name
        attestations[space] = verify_label_copy(v1_labels, pool, labels)
        print(f"[41] {space}: label table attested "
              f"{attestations[space]['labels_sha256_copy'][:12]} "
              f"({len(arms)} planned arms)")
        reports[space] = build_space(space, arms, args.out_dir, labels,
                                     args.year_cap_ratio)

    plan_json = args.out_dir / "arm_plan_v2.json"
    plan_json.write_text(json.dumps({
        "generated_by": "scripts/41_nonbla_holdout_splits_v2.py",
        "derived_from": str(args.feasibility),
        "feasibility_sha256": sha256_file(args.feasibility),
        "excluded_already_frozen_v1": sorted(f"{s}|{h}" for s, h in frozen),
        "label_attestations": attestations,
        "arm_plan": plan,
        "splits": {sp: {h: s["status"] for h, s in r["splits"].items()}
                   for sp, r in reports.items()},
    }, indent=2) + "\n")
    plan_json.with_suffix(plan_json.suffix + ".sha256").write_text(
        f"{sha256_file(plan_json)}  {plan_json.name}\n")

    n_ready = sum(1 for r in reports.values() for s in r["splits"].values()
                  if s["status"] == "READY")
    n_skip = sum(1 for r in reports.values() for s in r["splits"].values()
                 if s["status"] != "READY")
    for space, rep in sorted(reports.items()):
        for held, s in rep["splits"].items():
            if s["status"] == "READY":
                print(f"[41] {held}: train={s['n_train_rows']} test={s['n_test_rows']} "
                      f"window={s['era_window']} tvd={s['year_tvd_final']:.3f} "
                      f"pure_carriers={s['holdout_pure_genomes']} -> {s['split']}")
            else:
                print(f"[41] {held}: NOT_FEASIBLE ({s['reason']})")
    print(f"[41] READY {n_ready} / NOT_FEASIBLE {n_skip} -> {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
