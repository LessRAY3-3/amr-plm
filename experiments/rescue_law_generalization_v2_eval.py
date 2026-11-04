#!/usr/bin/env python3
"""H2 extension: run the FROZEN non-bla rescue-law protocol on the 14 arms that
scripts/41 just froze (the previously unrun feasible symbols).

This is a thin driver, not a second protocol. The whole evaluation — the fail-closed
headline anchors (bla B2/B3 + scripts/38 cross-check), the per-split verification
through 16.verified_split, the feature-cache labels_sha256 attestation, the 21号
``cell_rows`` (3-seed presence vs ESMC-600M paired grouped bootstrap, B=10,000),
the novelty census, the era-quality table and the flip / reportable /
train_fragile / credible_flip + arm-verdict annotations — is executed by
``experiments/rescue_law_generalization_eval.py`` itself. This script only:

  1. discovers the arm registry from scripts/41's ``availability_<space>.json``
     (status READY only) and fails closed if any discovered name collides with a
     split already frozen under results/rescue_law_generalization/splits (the five
     canonical arms are cited elsewhere and must never be recomputed here);
  2. rebinds the v1 module's per-space registry to the v2 label copies (attested
     byte-identical to the v1 extractable tables by scripts/41) and the untouched
     v1 scripts/39 feature caches, and rebinds the output file names to
     ``*_v2`` so nothing under results/rescue_law_generalization/ is rewritten;
  3. delegates to the v1 ``main()`` and then writes an attestation json saying
     exactly which module globals were rebound and which artifacts were read.

Everything therefore lands in ``results/rescue_law_generalization_v2/``:
  paired_delta_nonbla_v2.csv / .json, cross_domain_replication_v2.csv,
  era_matching_quality_nonbla_v2.csv, novelty_census_nonbla_v2.json,
  provenance_generalization_v2.json (+ .sha256 sidecars) and
  eval_attestation_v2.json (+ .sha256).

Usage (repo root):
  .venv/bin/python experiments/rescue_law_generalization_v2_eval.py
  .venv/bin/python experiments/rescue_law_generalization_v2_eval.py --models logreg,rf,xgb
  pure logic only:  .venv/bin/python experiments/rescue_law_generalization_v2_eval.py --self-check
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import sha256_file  # noqa: E402

V1 = REPO / "results/rescue_law_generalization"
V2 = REPO / "results/rescue_law_generalization_v2"
V1_SPLITS = V1 / "splits"
DEFAULT_SPLITS_DIR = V2 / "splits"
SPACES = ("sul_dfr", "amg", "fq")


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def v1_frozen_splits(v1_splits: Path) -> list[str]:
    return sorted(p.stem for p in Path(v1_splits).glob("*_era_matched_*.npz"))


def discover_arms(splits_dir: Path, forbidden: list[str],
                  spaces: tuple[str, ...] = SPACES) -> dict[str, list[str]]:
    """space -> READY split names from scripts/41 availability jsons, fail-closed."""
    splits_dir = Path(splits_dir)
    registry: dict[str, list[str]] = {}
    for space in spaces:
        path = splits_dir / f"availability_{space}.json"
        if not path.is_file():
            raise SystemExit(f"missing scripts/41 availability json: {path}")
        rep = json.loads(path.read_text())
        if rep.get("space") != space:
            raise SystemExit(f"{path.name}: space field says {rep.get('space')!r}")
        labels = rep.get("labels_file", "")
        labels_sha = rep.get("labels_sha256", "")
        if not labels or not Path(labels).is_file():
            raise SystemExit(f"{path.name}: label table missing on disk: {labels!r}")
        if sha256_file(Path(labels)) != labels_sha:
            raise SystemExit(f"{path.name}: labels_sha256 drift for {labels}")
        ready = [s["split"] for s in rep["splits"].values() if s.get("status") == "READY"]
        not_feasible = sorted(h for h, s in rep["splits"].items()
                              if s.get("status") != "READY")
        overlap = sorted(set(ready) & set(forbidden))
        if overlap:
            raise SystemExit(f"{path.name}: re-frozen canonical arm(s) {overlap}; "
                             "the five v1 arms are cited, never recomputed")
        for name in ready:
            for suffix in (".npz", ".csv", ".json"):
                if not (splits_dir / (name + suffix)).is_file():
                    raise SystemExit(f"{path.name}: incomplete frozen split {name}{suffix}")
        registry[space] = sorted(ready)
        if not_feasible:
            print(f"[v2-eval] {space}: NOT_FEASIBLE recorded for {not_feasible}")
    if not any(registry.values()):
        raise SystemExit("no READY arms discovered; run scripts/41 first")
    return registry


def rebind(module, registry: dict[str, list[str]], labels_dir: Path):
    """Point the v1 module at the v2 splits/labels, keeping the v1 caches read-only."""
    spaces = {}
    for space, splits in registry.items():
        base = module.SPACES[space]
        spaces[space] = {
            "labels": str(labels_dir / Path(base["labels"]).name),
            "features": str(base["features"]),
            "splits": list(splits),
        }
    module.SPACES = spaces
    module.ALL_ARMS = [s for splits in registry.values() for s in splits]
    for attr, name in (("OUT_DELTA", "paired_delta_nonbla_v2.csv"),
                       ("OUT_DELTA_JSON", "paired_delta_nonbla_v2.json"),
                       ("OUT_REPLICATION", "cross_domain_replication_v2.csv"),
                       ("OUT_ERA_Q", "era_matching_quality_nonbla_v2.csv"),
                       ("OUT_CENSUS", "novelty_census_nonbla_v2.json"),
                       ("OUT_PROV", "provenance_generalization_v2.json")):
        setattr(module, attr, Path(name))
    return module.ALL_ARMS


def attest(out_dir: Path, v1_splits: Path, registry: dict[str, list[str]],
           arms: list[str], module) -> Path:
    """Record what this driver rebound, read and wrote (v1 defaults are the inputs)."""
    out = out_dir / "eval_attestation_v2.json"
    payload = {
        "generated_by": "experiments/rescue_law_generalization_v2_eval.py",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "delegated_protocol": str(REPO / "experiments/rescue_law_generalization_eval.py"),
        "delegated_protocol_sha256": sha256_file(
            REPO / "experiments/rescue_law_generalization_eval.py"),
        "arm_registry": registry,
        "arms_evaluated": arms,
        "canonical_v1_splits_excluded": v1_frozen_splits(v1_splits),
        "rebound": {
            "SPACES": {s: {"labels": c["labels"], "features": c["features"],
                           "splits": c["splits"]}
                       for s, c in module.SPACES.items()},
            "output_names": {a: str(getattr(module, a)) for a in
                             ("OUT_DELTA", "OUT_DELTA_JSON", "OUT_REPLICATION",
                              "OUT_ERA_Q", "OUT_CENSUS", "OUT_PROV")},
        },
        "read_only_v1_inputs": {
            "gene_inventory": str(module.DEFAULT_INVENTORY),
            "cross_check": str(module.DEFAULT_CROSS_CHECK),
            "feasibility_matrix": str(module.DEFAULT_FEASIBILITY),
            "multi_family_replication": str(module.DEFAULT_MULTI_FAMILY_REPL),
            "cited_delta": str(module.DEFAULT_CITED_DELTA),
            "feature_caches": [str(module.SPACES[s]["features"]) for s in module.SPACES],
        },
        "write_scope": str(out_dir),
        "red_lines": {"git_commit_push": "not performed",
                      "experiments_log_md": "not written",
                      "v1_artifacts": "read-only; every output name carries *_v2"},
    }
    out.write_text(json.dumps(payload, indent=2) + "\n")
    out.with_suffix(out.suffix + ".sha256").write_text(
        f"{sha256_file(out)}  {out.name}\n")
    return out


def self_check() -> int:
    """Pure-logic checks on synthetic files; reads no repository artifact."""
    import tempfile

    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        sdir = root / "splits"
        sdir.mkdir()
        (root / "labels_amg_extractable_genome_drug.csv").write_text("genome_id\n"
                                                                    "g1\n")
        import hashlib
        sha = hashlib.sha256((root / "labels_amg_extractable_genome_drug.csv")
                             .read_bytes()).hexdigest()
        (sdir / "availability_amg.json").write_text(json.dumps({
            "space": "amg",
            "labels_file": str(root / "labels_amg_extractable_genome_drug.csv"),
            "labels_sha256": sha,
            "splits": {"aadA1": {"split": "amg_era_matched_aada1", "status": "READY"},
                       "armA": {"split": "amg_era_matched_arma",
                                "status": "NOT_FEASIBLE", "reason": "empty side"}}}))
        for suffix in (".npz", ".csv", ".json"):
            (sdir / ("amg_era_matched_aada1" + suffix)).write_text("x")
        reg = discover_arms(sdir, ["amg_era_matched_aac-3-iie"], ("amg",))
        assert reg == {"amg": ["amg_era_matched_aada1"]}, reg
        # a re-frozen canonical arm aborts
        (sdir / "availability_amg.json").write_text(json.dumps({
            "space": "amg",
            "labels_file": str(root / "labels_amg_extractable_genome_drug.csv"),
            "labels_sha256": sha,
            "splits": {"aac(3)-IIe": {"split": "amg_era_matched_aac-3-iie",
                                      "status": "READY"}}}))
        try:
            discover_arms(sdir, ["amg_era_matched_aac-3-iie"], ("amg",))
        except SystemExit as exc:
            assert "re-frozen canonical arm" in str(exc), exc
        else:
            raise AssertionError("discover_arms accepted a canonical re-freeze")
        # labels drift aborts
        (sdir / "availability_amg.json").write_text(json.dumps({
            "space": "amg",
            "labels_file": str(root / "labels_amg_extractable_genome_drug.csv"),
            "labels_sha256": "0" * 64,
            "splits": {}}))
        try:
            discover_arms(sdir, [], ("amg",))
        except SystemExit as exc:
            assert "labels_sha256 drift" in str(exc), exc
        else:
            raise AssertionError("discover_arms accepted a drifted label table")

        # rebinding: v2 names, v2 labels, v1 feature caches untouched
        class Fake:
            SPACES = {"amg": {"labels": V1 / "labels_amg_extractable_genome_drug.csv",
                              "features": V1 / "embeddings/x.npz",
                              "splits": ["amg_era_matched_aac-3-iie"]}}
            ALL_ARMS: list[str] = []
            OUT_DELTA = V1 / "paired_delta_nonbla.csv"

        fake = Fake()
        arms = rebind(fake, {"amg": ["amg_era_matched_aada1"]}, root)
        assert arms == ["amg_era_matched_aada1"], arms
        assert fake.ALL_ARMS == ["amg_era_matched_aada1"]
        assert str(fake.SPACES["amg"]["labels"]).startswith(str(root))
        assert str(fake.SPACES["amg"]["features"]).startswith(str(V1))
        assert fake.OUT_DELTA.name == "paired_delta_nonbla_v2.csv"
        assert V1.name in str(fake.SPACES["amg"]["features"])
    print("SELF-CHECK OK")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="v2 driver for the frozen non-bla rescue eval (14 new arms)")
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--labels-dir", type=Path, default=V2)
    ap.add_argument("--v1-splits", type=Path, default=V1_SPLITS)
    ap.add_argument("--out-dir", type=Path, default=V2)
    ap.add_argument("--models", default="logreg")
    ap.add_argument("--seeds", default="42,43,44")
    ap.add_argument("--n-boot", type=int, default=10_000)
    ap.add_argument("--self-check", action="store_true",
                    help="pure-logic self-test; reads no repository artifact")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()
    if args.out_dir == V1:
        raise SystemExit("refusing to write into the v1 artifact directory")

    registry = discover_arms(args.splits_dir, v1_frozen_splits(args.v1_splits))
    module = load_module("rescue_law_generalization_eval_v2",
                         REPO / "experiments/rescue_law_generalization_eval.py")
    arms = rebind(module, registry, args.labels_dir)
    print("[v2-eval] delegating to rescue_law_generalization_eval.py for "
          f"{len(arms)} arm(s): {arms}")
    rc = module.main(["--arms", ",".join(arms), "--models", args.models,
                      "--seeds", args.seeds, "--n-boot", str(args.n_boot),
                      "--splits-dir", str(args.splits_dir),
                      "--out-dir", str(args.out_dir)])
    path = attest(args.out_dir, args.v1_splits, registry, arms, module)
    print("[v2-eval] attestation -> " + str(path))
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
