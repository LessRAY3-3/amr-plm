#!/usr/bin/env python3
"""H2 generalization: era-matched single-family holdouts OUTSIDE the bla circle.

This is the non-bla twin of ``scripts/32_era_matched_splits.py``. The recipe is
not reimplemented — it is *imported and called* (``build_family_era_holdout``,
``write_sidecars``, plus 15号 ``load_labels``/``validate_arrays``/``freeze``), so
the only thing that changes between the bla arms and these is which gene
symbols play the role of "family":

  bla arms  : family = TEM / SHV / CTX-M, holdout = one unseen bla family
  here      : family = the AMRFinder Element symbol inside one drug space
              (sul1 / sul2 / dfrA14 / qnrS1 / aac(3)-IIe ...), holdout = one
              unseen symbol of that space

Consequences that are declared in the contract rather than hidden:
  * purity is enforced WITHIN the space (the labels table's ``families`` column
    is that space's symbol set), so co-carriage outside the space is allowed —
    which makes the presence baseline here strictly stronger than in the bla
    arms, where non-bla genes were invisible to the feature vocabulary at all;
  * the genome universe is pre-filtered to genomes the embedding cache can
    actually represent (``n_proteins_used > 0`` in the 39号 pool), because an
    unextractable carrier would enter the embedding side as a zero vector and
    silently dilute the comparison; the drop count is recorded in
    ``availability_<space>.json``;
  * a held symbol whose observed proteins are near-identical across genomes
    gives the embedding channel almost no within-family variation to work with.
    That is a property of the biology, not a bug, and is reported per arm.

Outputs (default ``results/rescue_law_generalization/splits``):
  <space>_era_matched_<symbol>.npz/.csv/.json + .sha256 sidecars (15号 freeze
  contract, schema_version 2), the filtered label table frozen from
  ``../labels_<space>_extractable_genome_drug.csv``, and
  ``availability_<space>.json`` with per-arm counts, era window and year TVD.

Usage (repo root):
  .venv/bin/python scripts/40_nonbla_holdout_splits.py --space sul_dfr \
      --arms sul2,sul1,dfrA14
  pure logic only:  .venv/bin/python scripts/40_nonbla_holdout_splits.py --self-check
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import sha256_file  # noqa: E402

OUT_DIR = REPO / "results/rescue_law_generalization"
DEFAULT_SPLITS_DIR = OUT_DIR / "splits"
YEAR_CAP_RATIO = 5.0
REQUESTED_SEED = 42
SPACE_LABELS = {"sul_dfr": "labels_sul_dfr_genome_drug.csv",
                "amg": "labels_amg_genome_drug.csv",
                "fq": "labels_fq_genome_drug.csv"}


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_m15():
    return load_module("amr_15_splits", REPO / "scripts/15_make_splits.py")


def safe_symbol(symbol: str) -> str:
    """Filesystem-safe split-name fragment for an AMRFinder symbol.

    Symbols carry apostrophes, parentheses, primes and slashes
    (``aac(6')-Ib-cr5``); every non-alphanumeric run collapses to one ``-``.
    That is NOT guaranteed unique (``aac(6')-Ib`` and ``aac(6)-Ib`` collapse the
    same way), so ``split_names`` checks the mapping before anything is written.
    """
    out = re.sub(r"[^A-Za-z0-9]+", "-", str(symbol)).strip("-").lower()
    return out or "na"


def split_names(space: str, symbols: list[str]) -> dict[str, str]:
    """holdout symbol -> split name, aborting on any name collision."""
    names = {s: f"{space}_era_matched_{safe_symbol(s)}" for s in symbols}
    seen: dict[str, str] = {}
    for symbol, name in names.items():
        if name in seen:
            raise ValueError(f"split-name collision: {symbol!r} and {seen[name]!r} "
                             f"both map to {name!r}; choose different arms")
        seen[name] = symbol
    return names


def usable_genomes(pool_npz: Path) -> set[str]:
    """Genomes the embedding cache can actually represent (n_proteins_used>0)."""
    with np.load(pool_npz, allow_pickle=False) as data:
        ids = data["ids"].astype(str)
        used = data["n_proteins_used"].astype(int)
        if "has_space" not in data:
            raise ValueError(f"pool cache {pool_npz} lacks the has_space flag")
    return {str(g) for g, n in zip(ids, used, strict=True) if n > 0}


def filter_labels(labels_path: Path, usable: set[str], out_path: Path) -> dict:
    """Drop label rows whose genome has no usable in-space protein, and say so."""
    labels, _genomes = load_m15().load_labels(labels_path)
    keep = labels[labels.genome_id.isin(usable)]
    if keep.empty:
        raise ValueError(f"no usable-protein label rows in {labels_path}")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    keep.to_csv(out_path, index=False)
    dropped = sorted(set(labels.genome_id) - set(keep.genome_id))
    return {"labels_in": str(labels_path), "rows_in": int(len(labels)),
            "rows_out": int(len(keep)), "genomes_in": int(labels.genome_id.nunique()),
            "genomes_out": int(keep.genome_id.nunique()),
            "genomes_dropped_unusable": len(dropped),
            "dropped_examples": dropped[:10],
            "out": str(out_path), "out_sha256": sha256_file(out_path)}


def in_space_symbols(space: str) -> list[str]:
    """Every feature-eligible symbol of the space (38号 selector, verbatim)."""
    m38 = load_module("amr_38_space", REPO / "scripts/38_nonbla_space.py")
    inv = pd.read_csv(OUT_DIR / "gene_inventory_nonbla.csv", dtype=str,
                      keep_default_na=False)
    return sorted({str(s) for s in m38.space_symbols(inv, space).gene_symbol})


def build_arm(space: str, held: str, labels_path: Path, out_dir: Path,
              split: str, year_cap_ratio: float = YEAR_CAP_RATIO) -> dict:
    """Freeze one era-matched single-symbol holdout, reusing the 32号 builder."""
    m15 = load_m15()
    m32 = load_module("amr_32_era", REPO / "scripts/32_era_matched_splits.py")
    train_pool = in_space_symbols(space)
    if held not in train_pool:
        raise ValueError(f"{held} is not an in-space symbol of {space}")
    train_families = frozenset(s for s in train_pool if s != held)
    labels, genomes = m15.load_labels(labels_path)
    label_sha = sha256_file(labels_path)
    cfg = {
        "split": split,
        "train_families": train_families,
        "holdout": held,
        "purpose": "nonbla_rescue_law_generalization",
        "family_policy": (
            f"space={space}; family = AMRFinder Element symbol (the non-bla analogue "
            f"of a bla family); train = genomes whose in-space symbol set is a "
            f"nonempty subset of the other {len(train_families)} in-space symbols "
            "(co-carriage OUTSIDE the space is not excluded, which strengthens the "
            "presence baseline relative to the bla arms); test = genomes whose "
            "in-space symbol set is exactly the held symbol; genome universe "
            "pre-filtered to carriers with >=1 usable observed in-space protein in "
            "the embedding cache (see availability json)"),
    }
    args = argparse.Namespace(year_cap_ratio=year_cap_ratio, seed=REQUESTED_SEED)
    arrays, index, contract, summary = m32.build_family_era_holdout(
        labels, genomes, args, m15, label_sha, cfg)
    contract["nonbla_space"] = space
    contract["family_key"] = "AMRFinder Element symbol (non-bla family analogue)"
    contract["train_family_count"] = int(len(train_families))
    contract["labels_file"] = str(labels_path)
    out_dir.mkdir(parents=True, exist_ok=True)
    m15.freeze(out_dir, split, arrays, index, contract)
    m32.write_sidecars([out_dir / (split + s) for s in (".npz", ".csv", ".json")])
    return {"split": split, "holdout_symbol": held, "space": space,
            "status": "READY",
            "n_train_rows": int(len(arrays["train_idx"])),
            "n_test_rows": int(len(arrays["test_idx"])),
            "n_excluded_rows": int(len(arrays["excluded_idx"])),
            "n_train_families": int(len(train_families)),
            "npz_sha256": sha256_file(out_dir / (split + ".npz")),
            "json_sha256": sha256_file(out_dir / (split + ".json")),
            **summary}


def self_check() -> int:
    """Pure-logic assertions on synthetic inputs; no repository artifact read."""
    assert safe_symbol("dfrA14") == "dfra14"
    assert safe_symbol("sul1") == "sul1"
    assert safe_symbol("aac(6')-Ib-cr5") == "aac-6-ib-cr5", safe_symbol("aac(6')-Ib-cr5")
    assert safe_symbol("aph(3'')-Ib") == "aph-3-ib", safe_symbol("aph(3'')-Ib")
    assert safe_symbol("***") == "na"

    names = split_names("sul_dfr", ["sul2", "sul1", "dfrA14"])
    assert names == {"sul2": "sul_dfr_era_matched_sul2",
                     "sul1": "sul_dfr_era_matched_sul1",
                     "dfrA14": "sul_dfr_era_matched_dfra14"}, names
    # punctuation-only differences that collapse to the same name must abort
    try:
        split_names("amg", ["aac(6')-Ib", "aac(6'')-Ib"])
    except ValueError as exc:
        assert "collision" in str(exc), exc
    else:
        raise AssertionError("split_names accepted a colliding pair")

    import tempfile

    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        pool = root / "pool.npz"
        np.savez(pool, ids=np.array(["g1", "g2", "g3"], dtype=np.str_),
                 n_proteins_used=np.array([2, 0, 1], dtype=np.int32),
                 has_space=np.array([1, 1, 1], dtype=np.int8))
        assert usable_genomes(pool) == {"g1", "g3"}
        bad = root / "bad.npz"
        np.savez(bad, ids=np.array(["g1"], dtype=np.str_),
                 n_proteins_used=np.array([1], dtype=np.int32))
        try:
            usable_genomes(bad)
        except ValueError as exc:
            assert "has_space" in str(exc)
        else:
            raise AssertionError("usable_genomes accepted a flagless cache")

        labels_csv = root / "labels.csv"
        labels_csv.write_text(
            "genome_id,species,drug,sir,collection_year,families,holdout_reason,"
            "n_records,n_resolved,testing_standards\n"
            "g1,Escherichia coli,trimethoprim/sulfamethoxazole,R,2010,sul1,,"
            "1,1,CLSI\n"
            "g2,Escherichia coli,trimethoprim/sulfamethoxazole,S,2011,sul1,,"
            "1,1,CLSI\n"
            "g3,Klebsiella pneumoniae,trimethoprim/sulfamethoxazole,R,2012,sul2,,"
            "1,1,CLSI\n")
        out = root / "filtered.csv"
        info = filter_labels(labels_csv, {"g1", "g3"}, out)
        assert info["rows_in"] == 3 and info["rows_out"] == 2, info
        assert info["genomes_dropped_unusable"] == 1, info
        assert out.is_file() and len(out.read_text().splitlines()) == 3, out
        try:
            filter_labels(labels_csv, {"nobody"}, root / "empty.csv")
        except ValueError as exc:
            assert "no usable-protein" in str(exc)
        else:
            raise AssertionError("filter_labels accepted an empty universe")
    print("SELF-CHECK OK")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--space", default="sul_dfr", choices=list(SPACE_LABELS))
    ap.add_argument("--arms", default="sul2,sul1,dfrA14",
                    help="comma-separated held symbols of --space")
    ap.add_argument("--labels", type=Path, default=None,
                    help="space label table (default: the 38号 output)")
    ap.add_argument("--pool-npz", type=Path, default=None,
                    help="space genome pool (default: the 39号 output)")
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--year-cap-ratio", type=float, default=YEAR_CAP_RATIO)
    ap.add_argument("--self-check", action="store_true",
                    help="pure-logic self-test; reads no repository artifact")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()

    arms = [a for a in args.arms.split(",") if a]
    names = split_names(args.space, arms)
    labels_in = args.labels or (OUT_DIR / SPACE_LABELS[args.space])
    pool = args.pool_npz or (OUT_DIR / "embeddings"
                             / f"genome_features_nonbla_{args.space}_esmc600m.npz")
    info = filter_labels(labels_in, usable_genomes(pool),
                         OUT_DIR / f"labels_{args.space}_extractable_genome_drug.csv")
    filtered = Path(info["out"])
    report = {"generated_by": "scripts/40_nonbla_holdout_splits.py",
              "space": args.space, "label_filter": info,
              "year_cap_ratio": args.year_cap_ratio,
              "pool_npz": str(pool), "pool_npz_sha256": sha256_file(pool),
              "splits": {}}
    for held in arms:
        report["splits"][held] = build_arm(args.space, held, filtered, args.out_dir,
                                           names[held], args.year_cap_ratio)
    out_json = args.out_dir / f"availability_{args.space}.json"
    out_json.write_text(json.dumps(report, indent=2) + "\n")
    sha_out = sha256_file(out_json)
    out_json.with_suffix(out_json.suffix + ".sha256").write_text(
        f"{sha_out}  {out_json.name}\n")
    print(json.dumps({k: v for k, v in report.items() if k != "splits"}, indent=2))
    for held, s in report["splits"].items():
        print(f"[40] {held}: train={s['n_train_rows']} test={s['n_test_rows']} "
              f"window={s['era_window']} tvd={s['year_tvd_final']:.3f} "
              f"pure_carriers={s['holdout_pure_genomes']} -> {s['split']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
