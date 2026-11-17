#!/usr/bin/env python3
"""ft03 multitask three-seed statistics against matched presence baselines.

Consumes one accepted ft03 run tree (see ``experiments/ft03_acceptance.py``) and
turns it into the G4-grade numbers the queue needs, **without training anything**:

* per cell (``species|drug``) of the 17 G1 PASS heads: three-seed per-seed AUROC,
  three-seed mean +/- sample std (ddof=1), three-seed mean-probability ensemble
  AUROC, and the paired delta (ensemble pLM - ensemble presence);
* the presence arm is refit here with the historical matched protocol
  (``16_kmer_baseline`` features / ``DictVectorizer`` fit on the cell's outer
  training rows, ``logreg`` / ``rf`` / ``xgb`` x seeds 42/43/44), always on the
  **ft model's own test population** so both arms score exactly the same genomes;
* the paired delta carries a B=10,000 percentile interval computed twice:
  resampling the frozen split units (genome_id, or cluster_id for genome_clonal;
  primary) and frozen ANI99 components
  (sensitivity). Both are reported with their effective replicate count;
* cells whose metrics say ``SINGLE_CLASS_TEST`` / ``NO_DATA`` / ``UNAVAILABLE_TRAIN``
  / ``NO_ALLELES`` stay in the output as ``not_evaluable`` rows: the denominator is
  never trimmed to the cells that happened to be measurable;
* the two CASE_ONLY ``ceftazidime/avibactam`` heads feed the RQ5 joint audit only;
  they are emitted as descriptive rows marked ``graded=false`` and never enter the
  G4 cell count;
* RQ5 is rebuilt on the four historical denominators (all test genomes, exclusion
  carriers, both-labelled, both-labelled carriers). The pre-G4 "21 common strains"
  claim came from the intersection of the last two; the intersection size is
  recomputed from these artifacts and compared to that history, never assumed;
* cost is the per-seed child-process wall clock of the queue records, reported as
  wall clock only (not GPU time, not energy), with gaps kept as ``UNAVAILABLE``.

The interval is an exploratory 95% percentile interval, **not** a formal TOST
test: ``formal_tost=false``, no p values, no equivalence wording, no batch-wide
conclusion and no G2/G4 gate is claimed here.

Usage (repo root):

    .venv/bin/python experiments/ft03_statistics.py --fold random \
        --seed-artifacts 42=results/ft03/s42 --seed-artifacts 43=results/ft03/s43 \
        --seed-artifacts 44=results/ft03/s44 \
        --acceptance results/ft03_acceptance_20261115/random \
        --seed-runs results/ft03_acceptance_20261115/random/seed_runs.tsv \
        --out results/ft03_statistics_20261115/random
"""
from __future__ import annotations

import argparse
import importlib.metadata
import json
import math
import os
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(REPO / "scripts"))

import ft03_acceptance as acceptance  # noqa: E402  (shared pins + artifact audits)
from g4_repaired_statistics import interval_verdict  # noqa: E402  (same verdict rule)

SEEDS = acceptance.SEEDS
MODELS = ("logreg", "rf", "xgb")
FOLDS = acceptance.FOLDS
N_BOOT = 10_000
BOOT_SEED = 42
MARGIN = 0.01


def primary_bootstrap_unit(fold, group_key):
    """Keep clones intact; never silently change a fold's frozen resampling unit."""
    if fold not in FOLDS:
        raise ValueError(f"unknown bootstrap fold: {fold}")
    expected = "cluster_id" if fold == "genome_clonal" else "genome_id"
    if group_key != expected:
        raise ValueError(f"{fold}: primary bootstrap unit must stay {expected}, got {group_key}")
    return expected


def bootstrap_group_specs(fold, group_key, groups, ani99_groups):
    """Return the actual frozen group arrays, with unambiguous unit names."""
    unit = primary_bootstrap_unit(fold, group_key)
    if not len(groups) or len(groups) != len(ani99_groups):
        raise ValueError("bootstrap group arrays must cover the same nonempty population")
    return ((unit, groups), ("ani99", ani99_groups))


PREDICTION_SOURCES = ("run", "repeat_a")
TASK_PAIR_RE = re.compile(r"(?P<species>.+)\|(?P<drug>.+)$")
WALL_RE = re.compile(r"^=+\s*END\s+(?P<label>.*?)\s+rc=(?P<rc>-?\d+)\s+"
                     r"wall=(?P<wall>\d+)s")
SEED_RE = re.compile(r"(?:^|[_\s])(?:s|seed)(?P<seed>\d+)", re.IGNORECASE)
JOINT_TEMPLATE = "joint_cazavi_meropenem_{fold}.csv"
JOINT_COLUMNS = ("outer_fold", "seed", "species", "genome_id", "group_id",
                 "carries_excluded_allele", "p_cazavi", "p_meropenem",
                 "y_cazavi", "y_meropenem")
JOINT_THRESHOLD = 0.5
KW = "Klebsiella pneumoniae"
EC = "Escherichia coli"
RQ5_SPECIES = (EC, KW)
PANELS = ("all_test", "exclusion_carriers", "both_labelled", "both_labelled_carriers")
# Pre-G4 history this rebuild is compared against (docs/m4_continuation_results_2026-11-09.md):
# 334 carriers, 46 both-labelled test genomes, 21 in their intersection, three-seed
# predictions 1/0/0 and 0/21 observed. Recorded as a comparison, never as an assertion
# unless --require-historical-rq5 is passed.
HISTORICAL_RQ5 = {
    KW: {"n_carriers": 334, "n_both_labelled": 46, "n_common": 21,
         "pred_RS_per_seed": [1, 0, 0], "observed_RS_common": 0},
}
UNEVALUABLE_STATUSES = ("SINGLE_CLASS_TEST", "NO_DATA", "UNAVAILABLE_TRAIN", "NO_ALLELES")


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------


def sha(path) -> str:
    return acceptance.sha(path)


def package_version(name: str):
    """Installed version, or ``None`` when a declared dependency is absent."""
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return None


def prepare_out(path: Path) -> Path:
    """Create the output directory; a non-empty one is never overwritten."""
    path = Path(path)
    if path.exists():
        if not path.is_dir():
            raise ValueError(f"output path exists and is not a directory: {path}")
        if any(path.iterdir()):
            raise ValueError(f"refusing to overwrite a non-empty output directory: {path}")
    path.mkdir(parents=True, exist_ok=True)
    return path


def load_ani99_mapping(path: Path) -> dict:
    """genome -> frozen ANI99 component, with the provenance digest re-checked."""
    path = Path(path)
    prov_path = path.with_name("genome99_cluster.provenance.json")
    if not path.is_file() or not prov_path.is_file():
        raise ValueError(f"frozen ANI99 mapping missing: {path}")
    if sha(path) != json.loads(prov_path.read_text())["outputs"]["cluster"]["sha256"]:
        raise ValueError("frozen ANI99 mapping changed")
    mapping = {}
    for line in path.read_text().splitlines():
        group, genome = line.split("\t")
        if genome in mapping:
            raise ValueError(f"duplicate ANI99 cluster member: {genome}")
        mapping[genome] = group
    return mapping


def seed_mean_std(values) -> tuple:
    """Mean and sample std (ddof=1); a non-finite input is never smoothed over."""
    import numpy as np
    arr = np.asarray([float(v) for v in values], dtype=np.float64)
    if not arr.size or not np.isfinite(arr).all():
        raise ValueError("non-finite per-seed AUROC")
    return float(arr.mean()), (float(arr.std(ddof=1)) if arr.size > 1 else float("nan"))


def cell_of(label: str) -> tuple:
    match = TASK_PAIR_RE.match(str(label))
    if not match:
        raise ValueError(f"cell label must be 'species|drug', got {label!r}")
    return (match.group("species"), acceptance.canonical_drug(match.group("drug")))


def row_float(row, key, required=True):
    text = str(row.get(key, "")).strip()
    if not text or text.lower() in ("nan", "none"):
        if required:
            raise ValueError(f"missing numeric field {key}")
        return None
    value = float(text)
    if not math.isfinite(value):
        raise ValueError(f"non-finite {key}")
    return value


def parse_bool(value) -> bool:
    token = str(value).strip().lower()
    if token in ("true", "1"):
        return True
    if token in ("false", "0"):
        return False
    raise ValueError(f"bad boolean {value!r}")


# ---------------------------------------------------------------------------
# Acceptance bundle audit
# ---------------------------------------------------------------------------


def verify_acceptance(bundle: Path, fold: str, model: str, seeds=SEEDS) -> dict:
    """The reload acceptance must cover every seed and pass its own gate."""
    bundle = Path(bundle)
    summary_path = bundle / "summary.json"
    contract_path = bundle / "contract.json"
    missing = [str(p) for p in (summary_path, contract_path) if not p.is_file()]
    if missing:
        raise ValueError(f"acceptance bundle incomplete: {missing}")
    summary = json.loads(summary_path.read_text())
    contract = json.loads(contract_path.read_text())
    if str(summary.get("status")) != acceptance.ACCEPTED:
        raise ValueError(f"acceptance status {summary.get('status')!r}: the run is not "
                         "accepted, no statistic may be computed")
    if contract.get("fold") != fold or contract.get("model") != model:
        raise ValueError("acceptance bundle belongs to another fold/model")
    if [int(s) for s in contract.get("seeds", [])] != list(seeds):
        raise ValueError(f"acceptance seeds {contract.get('seeds')} != {list(seeds)}")
    per_seed = {}
    for seed in seeds:
        path = bundle / f"s{seed}" / "acceptance.json"
        if not path.is_file():
            raise ValueError(f"missing per-seed acceptance: {path}")
        record = json.loads(path.read_text())
        repeated = record.get("repeat_comparison") or {}
        if not record.get("repeat_passed") or not repeated.get("passed"):
            raise ValueError(f"seed {seed}: repeat gate not passed")
        if float(repeated.get("max_abs", math.inf)) > acceptance.ATOL:
            raise ValueError(f"seed {seed}: repeat max_abs {repeated.get('max_abs')} > "
                             f"{acceptance.ATOL}")
        if float(repeated.get("rtol", 0.0)) != acceptance.RTOL:
            raise ValueError(f"seed {seed}: repeat rtol {repeated.get('rtol')} != 0")
        preds_path = bundle / f"s{seed}" / "repeat_a" / "predictions.csv"
        if not preds_path.is_file():
            raise ValueError(f"seed {seed}: repeat_a predictions missing")
        declared = (record.get("predictions_sha256") or {}).get("repeat_a")
        if declared is not None and sha(preds_path) != declared:
            raise ValueError(f"seed {seed}: repeat_a predictions changed after acceptance")
        per_seed[seed] = {
            "repeat_max_abs": float(repeated.get("max_abs")),
            "repeat_passed": bool(record.get("repeat_passed")),
            "drift_max_abs": max(
                float((record.get("drift_vs_original") or {}).get("repeat_a", {})
                      .get("max_abs", math.nan)),
                float((record.get("drift_vs_original") or {}).get("repeat_b", {})
                      .get("max_abs", math.nan))),
            "repeat_a_sha256": sha(preds_path),
            "repeat_a_path": str(preds_path),
        }
    return {"status": summary["status"], "summary": summary, "contract": contract,
            "seeds": per_seed, "bundle": str(bundle),
            "bundle_shas": {p.name: sha(p) for p in sorted(bundle.glob("*.json"))}}


# ---------------------------------------------------------------------------
# RQ5 four-denominator audit
# ---------------------------------------------------------------------------


def load_joint(path: Path, fold: str, seed: int, genome_species: dict) -> tuple:
    """One seed's CAZ-AVI x meropenem joint table, reconciled to the genome species."""
    rows = acceptance.read_rows(path)
    if not rows:
        raise ValueError(f"{path}: empty joint table")
    missing = [c for c in JOINT_COLUMNS if c not in rows[0]]
    if missing:
        raise ValueError(f"{path}: missing joint columns {missing}")
    kept, dropped = [], []
    seen = set()
    for row in rows:
        if str(row["outer_fold"]) != fold or str(row["seed"]) != str(seed):
            raise ValueError(f"{path}: outer_fold/seed mismatch")
        genome, species = str(row["genome_id"]), str(row["species"])
        if genome not in genome_species:
            raise ValueError(f"{path}: no species mapping for genome {genome}")
        if species != genome_species[genome]:
            dropped.append(genome)
            continue
        if genome in seen:
            raise ValueError(f"{path}: duplicate joint row for {genome}")
        seen.add(genome)
        kept.append({"genome_id": genome, "species": species,
                     "carries_excluded_allele": parse_bool(row["carries_excluded_allele"]),
                     "p_cazavi": row_float(row, "p_cazavi"),
                     "p_meropenem": row_float(row, "p_meropenem"),
                     "y_cazavi": row_float(row, "y_cazavi", required=False),
                     "y_meropenem": row_float(row, "y_meropenem", required=False)})
    return kept, dropped


def rq5_panels(rows, species: str, seed: int) -> dict:
    """The four historical denominators of one species and one seed."""
    group = sorted([r for r in rows if r["species"] == species],
                   key=lambda r: r["genome_id"])
    carriers = [r for r in group if r["carries_excluded_allele"]]
    both = [r for r in group
            if r["y_cazavi"] is not None and r["y_meropenem"] is not None]
    common = [r for r in both if r["carries_excluded_allele"]]
    out = {}
    for name, panel in (("all_test", group), ("exclusion_carriers", carriers),
                        ("both_labelled", both),
                        ("both_labelled_carriers", common)):
        predicted = sum(r["p_cazavi"] >= JOINT_THRESHOLD
                        and r["p_meropenem"] < JOINT_THRESHOLD for r in panel)
        observed = sum(r["y_cazavi"] >= JOINT_THRESHOLD
                       and r["y_meropenem"] < JOINT_THRESHOLD
                       for r in panel if r["y_cazavi"] is not None
                       and r["y_meropenem"] is not None)
        out[name] = {"species": species, "seed": seed, "panel": name,
                     "n": len(panel), "n_pred_RS": int(predicted),
                     "n_obs_true_RS": int(observed),
                     "n_obs_both_labels": sum(r["y_cazavi"] is not None
                                              and r["y_meropenem"] is not None
                                              for r in panel),
                     "prop_pred_RS": (predicted / len(panel)) if panel else math.nan,
                     "genome_ids": [r["genome_id"] for r in panel]}
    return out


def rq5_ensemble(rows_by_seed) -> dict:
    """Three-seed mean-probability ensemble on the identical panel members."""
    out = {}
    ids = {seed: {r["genome_id"]: r for r in rows} for seed, rows in rows_by_seed.items()}
    for seed in SEEDS:
        if seed not in ids:
            raise ValueError(f"RQ5 ensemble needs every seed, missing {seed}")
    keys = set.intersection(*[set(v) for v in ids.values()])
    if not keys:
        raise ValueError("RQ5 ensemble has no genome in common across seeds")
    for species in RQ5_SPECIES:
        members = {k for k in keys if ids[SEEDS[0]][k]["species"] == species}
        carriers = [k for k in members if ids[SEEDS[0]][k]["carries_excluded_allele"]]
        both = [k for k in members if all(ids[s][k]["y_cazavi"] is not None
                                          and ids[s][k]["y_meropenem"] is not None
                                          for s in SEEDS)]
        common = [k for k in both if k in set(carriers)]
        for name, panel in (("all_test", sorted(members)),
                            ("exclusion_carriers", sorted(carriers)),
                            ("both_labelled", sorted(both)),
                            ("both_labelled_carriers", sorted(common))):
            predicted = 0
            observed = 0
            for genome in panel:
                p_caz = sum(ids[s][genome]["p_cazavi"] for s in SEEDS) / len(SEEDS)
                p_mem = sum(ids[s][genome]["p_meropenem"] for s in SEEDS) / len(SEEDS)
                predicted += p_caz >= JOINT_THRESHOLD and p_mem < JOINT_THRESHOLD
                y_caz = ids[SEEDS[0]][genome]["y_cazavi"]
                y_mem = ids[SEEDS[0]][genome]["y_meropenem"]
                if y_caz is not None and y_mem is not None:
                    observed += y_caz >= JOINT_THRESHOLD and y_mem < JOINT_THRESHOLD
            out[(species, name)] = {"species": species, "seed": "ensemble", "panel": name,
                                    "n": len(panel), "n_pred_RS": int(predicted),
                                    "n_obs_true_RS": int(observed),
                                    "n_obs_both_labels": len(set(panel).intersection(both)),
                                    "prop_pred_RS": (predicted / len(panel)) if panel
                                    else math.nan}
    return out


# ---------------------------------------------------------------------------
# Cost (child-process wall clock only)
# ---------------------------------------------------------------------------


def parse_cost_records(path: Path, fold: str) -> list:
    """Queue ``seed_runs.tsv`` rows and ``END ... rc= wall=`` driver-log records."""
    path = Path(path)
    if not path.is_file():
        return []
    records = []
    for line in path.read_text(errors="replace").splitlines():
        text = line.strip()
        if not text:
            continue
        fields = text.split("\t")
        if len(fields) in (4, 5) and fields[0].strip() in FOLDS:
            if fields[0].strip() != fold:
                continue
            # The original unattended queue wrote fold/seed/rc/seconds.
            if len(fields) == 4:
                fields.insert(1, "all19")
            try:
                seed, rc, seconds = int(fields[2]), int(fields[3]), int(float(fields[4]))
            except ValueError:
                continue
            records.append({"fold": fields[0].strip(), "drug": fields[1].strip(),
                            "seed": seed, "rc": rc, "wall_seconds": seconds,
                            "source": str(path), "record": text})
            continue
        match = WALL_RE.match(text)
        if not match:
            continue
        labelled_folds = [f for f in FOLDS
                          if re.search(rf"(?:^|[_\s]){re.escape(f)}(?:$|[_\s])",
                                       match.group("label"))]
        if labelled_folds and labelled_folds != [fold]:
            continue
        seed_match = SEED_RE.search(match.group("label"))
        if not seed_match:
            continue
        records.append({"fold": fold, "drug": "all19", "seed": int(seed_match.group("seed")),
                        "rc": int(match.group("rc")),
                        "wall_seconds": int(match.group("wall")),
                        "source": str(path), "record": text})
    return records


def cost_rows(records, seeds=SEEDS) -> tuple:
    """One row per seed: FITTED / UNAVAILABLE / FAILED_RETAINED (never dropped)."""
    rows = []
    for seed in seeds:
        candidates = [r for r in records if r["seed"] == seed]
        fitted = [r for r in candidates if r["rc"] == 0]
        failed = [r for r in candidates if r["rc"] != 0]
        distinct = {r["wall_seconds"] for r in fitted}
        if len(distinct) > 1:
            raise ValueError(f"ambiguous fitted wall clock for seed {seed}: {sorted(distinct)}")
        if fitted:
            record = fitted[0]
            rows.append({"seed": seed, "status": "FITTED", "rc": record["rc"],
                         "wall_seconds": record["wall_seconds"],
                         "wall_minutes": round(record["wall_seconds"] / 60.0, 3),
                         "source": record["source"], "record": record["record"],
                         "note": "one process per seed covers every head"})
        else:
            rows.append({"seed": seed, "status": "UNAVAILABLE", "rc": "", "wall_seconds": "",
                         "wall_minutes": "", "source": "", "record": "",
                         "note": "no fitting wall-clock record supplied"})
        for record in sorted(failed, key=lambda r: (r["wall_seconds"], r["record"])):
            rows.append({"seed": seed, "status": "FAILED_RETAINED", "rc": record["rc"],
                         "wall_seconds": record["wall_seconds"],
                         "wall_minutes": round(record["wall_seconds"] / 60.0, 3),
                         "source": record["source"], "record": record["record"],
                         "note": "failed attempt retained; excluded from the totals"})
    fitted = [r["wall_seconds"] for r in rows if r["status"] == "FITTED"]
    summary = {"n_slots": sum(1 for r in rows if r["status"] != "FAILED_RETAINED"),
               "n_fitted": len(fitted),
               "n_unavailable": sum(1 for r in rows if r["status"] == "UNAVAILABLE"),
               "n_failed_retained": sum(1 for r in rows if r["status"] == "FAILED_RETAINED"),
               "total_wall_seconds": sum(fitted) if fitted else None,
               "total_wall_hours": round(sum(fitted) / 3600.0, 4) if fitted else None,
               "mean_seconds_per_seed": (sum(fitted) / len(fitted)) if fitted else None,
               "unit": "child-process wall clock; not GPU time, not energy, not peak memory",
               "note": "ft03 is one process per seed for all heads: the cost unit is a "
                       "seed, not a single cell"}
    return rows, summary


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--fold", default="random", choices=list(FOLDS))
    p.add_argument("--seed-artifacts", action="append", default=[], metavar="SEED=DIR")
    p.add_argument("--acceptance", type=Path, required=True,
                   help="ft03_acceptance output directory of this fold")
    p.add_argument("--prediction-source", default="run", choices=PREDICTION_SOURCES,
                   help="pLM probabilities used by the statistics: 'run' = the run's own "
                        "preds_<fold>.csv (historical behaviour), 'repeat_a' = the first "
                        "deterministic reload process of each seed")
    p.add_argument("--labels", type=Path,
                   default=REPO / "results/date_sequence_repair_20261109_v2/"
                                   "labels_genome_drug.csv")
    p.add_argument("--splits-dir", type=Path,
                   default=REPO / "results/date_sequence_repair_20261109_v2/splits/splits")
    p.add_argument("--inventory", type=Path,
                   default=REPO / "data/processed/audit_v3/gene_inventory.csv")
    p.add_argument("--g1-counts", type=Path,
                   default=REPO / "data/processed/audit_v3/g1_counts_with_clones.csv")
    p.add_argument("--ani99", type=Path,
                   default=REPO / "data/processed/genome_ani99/genome99_cluster.tsv")
    p.add_argument("--model", default="esmc-300m", choices=list(acceptance.MODELS))
    p.add_argument("--cells", default="",
                   help="comma species|drug filter; default: every G1 PASS head")
    p.add_argument("--include-case-only", action="store_true",
                   help="also emit descriptive rows for the CASE_ONLY CAZ-AVI heads "
                        "(never graded, never counted as G4 cells)")
    p.add_argument("--models", default=",".join(MODELS))
    p.add_argument("--n-boot", type=int, default=N_BOOT)
    p.add_argument("--boot-seed", type=int, default=BOOT_SEED)
    p.add_argument("--margin", type=float, default=MARGIN)
    p.add_argument("--seed-runs", action="append", default=[], metavar="PATH",
                   help="cost source: seed_runs.tsv and/or queue driver logs")
    p.add_argument("--require-historical-rq5", action="store_true",
                   help="fail unless the rebuilt RQ5 common panel reproduces the "
                        "historical 334 / 46 / 21 Kp denominators")
    p.add_argument("--out", type=Path, required=True)
    return p


def main(argv=None) -> int:
    import warnings
    import numpy as np
    import pandas as pd
    from sklearn.feature_extraction import DictVectorizer
    from threadpoolctl import threadpool_limits

    args = build_parser().parse_args(argv)
    fold = args.fold
    seeds_dir = acceptance.seed_path_map(args.seed_artifacts, "--seed-artifacts")
    models = tuple(m.strip() for m in args.models.split(",") if m.strip())
    if not models or set(models) - set(MODELS):
        raise ValueError(f"unknown presence model set {models}")
    if args.n_boot < 1:
        raise ValueError("n-boot must be >= 1")
    tasks, pass_tasks = acceptance.expected_tasks(args.g1_counts)
    cells = [c for c in pass_tasks]
    if args.include_case_only:
        cells += [c for c in tasks if c not in set(pass_tasks)]
    if args.cells:
        wanted = {cell_of(text) for text in args.cells.split(",") if text.strip()}
        unknown = sorted(wanted - set(tasks))
        if unknown:
            raise ValueError(f"--cells outside the 19 registered heads: {unknown}")
        cells = [c for c in cells if c in wanted]
    if not cells:
        raise ValueError("no cell selected")

    out = prepare_out(args.out)
    for name, path, pin in (("labels", args.labels, acceptance.PINS["labels_sha256"]),
                            ("inventory", args.inventory,
                             acceptance.PINS["inventory_sha256"]),
                            ("g1_counts", args.g1_counts,
                             acceptance.PINS["g1_counts_sha256"]),
                            ("ani99", args.ani99,
                             acceptance.PINS["ani99_cluster_sha256"])):
        if sha(path) != pin:
            raise ValueError(f"{name} differs from the pinned repair input: {path}")
    split_path = Path(args.splits_dir) / f"{fold}.npz"
    if sha(split_path) != acceptance.fold_pin(fold)["split_npz_sha256"]:
        raise ValueError(f"{fold} split is not the repaired split")

    audit = verify_acceptance(args.acceptance, fold, args.model)
    m16 = acceptance.load_script(REPO / "scripts/16_kmer_baseline.py", "amr_16_ft03_stats")
    labels, _ = m16.split_module().load_labels(args.labels)
    split, contract = m16.verified_split(split_path, labels, sha(args.labels))
    if contract["arrays_sha256"] != acceptance.fold_pin(fold)["split_arrays_sha256"]:
        raise ValueError("split contract arrays digest differs from the pinned one")
    primary_unit = primary_bootstrap_unit(fold, contract.get("group_key"))

    run_preds, repeat_preds, metrics, profiles = {}, {}, {}, {}
    for seed in SEEDS:
        folder = Path(seeds_dir[seed])
        names = (f"preds_{fold}.csv", f"metrics_{fold}.csv",
                 f"provenance_{fold}.json")
        missing = [n for n in names if not (folder / n).is_file()]
        if missing:
            raise ValueError(f"seed {seed}: missing artifacts {missing}")
        prov = json.loads((folder / names[2]).read_text())
        mode = str(prov.get("mode"))
        metrics[seed] = acceptance.metrics_by_cell(
            acceptance.read_rows(folder / names[1]), fold, seed, args.model, mode,
            tasks, pass_tasks)
        profiles[seed] = acceptance.assert_one_net(metrics[seed], seed)
        run_preds[seed] = acceptance.preds_by_cell(
            acceptance.read_rows(folder / names[0]), fold, seed)
        repeat_preds[seed] = acceptance.preds_by_cell(
            acceptance.read_rows(audit["seeds"][seed]["repeat_a_path"]), fold, seed)
    source = repeat_preds if args.prediction_source == "repeat_a" else run_preds
    if args.prediction_source == "repeat_a":
        for seed in SEEDS:
            for cell in cells:
                left = run_preds[seed].get(cell, [])
                right = repeat_preds[seed].get(cell, [])
                if {r["genome_id"] for r in left} != {r["genome_id"] for r in right}:
                    raise ValueError(f"seed {seed} {cell}: repeat_a population differs "
                                     "from the run population")

    records_source = m16.feature_records(pd.read_csv(args.inventory, dtype=str,
                                                     keep_default_na=False))
    ani99 = load_ani99_mapping(args.ani99)
    solver = os.environ.setdefault("AMR_LOGREG_SOLVER", "lbfgs")

    per_seed_rows, ensemble_rows, unit_rows, unevaluable_rows, fit_log = [], [], [], [], []
    populations, paired_frames = {}, {}
    for cell in cells:
        tag = acceptance.cell_label(cell)
        kind = "PASS" if cell in set(pass_tasks) else "CASE_ONLY"
        statuses = {seed: str(metrics[seed][cell]["status"]) for seed in SEEDS}
        distinct = sorted(set(statuses.values()))
        if len(distinct) != 1:
            raise ValueError(f"{tag}: metrics statuses differ across seeds {statuses}")
        status = distinct[0]
        base = {"cell": tag, "species": cell[0], "drug": cell[1], "cell_kind": kind,
                "graded": kind == "PASS"}
        if status != "OK":
            if status not in UNEVALUABLE_STATUSES:
                raise ValueError(f"{tag}: unknown metrics status {status!r}")
            unevaluable_rows.append({**base, "status": status,
                                     "n_test_split": int(metrics[SEEDS[0]][cell]["n_test"]),
                                     "note": "kept in the denominator; no delta is invented"})
            continue

        frames = {seed: source[seed].get(cell, []) for seed in SEEDS}
        if any(not frames[seed] for seed in SEEDS):
            raise ValueError(f"{tag}: OK metrics but empty prediction rows for some seed")
        ids = [str(r["genome_id"]) for r in frames[SEEDS[0]]]
        if len(set(ids)) != len(ids):
            raise ValueError(f"{tag}: duplicate genome_id in the seed-42 predictions")
        for seed in SEEDS:
            other = [str(r["genome_id"]) for r in frames[seed]]
            if set(other) != set(ids):
                raise ValueError(f"{tag}: seed {seed} population differs from seed "
                                 f"{SEEDS[0]}")
        test_map = {}
        cell_rows = np.flatnonzero(labels.species.eq(cell[0])
                                   & labels.drug.eq(cell[1]))
        test_idx = split["test_idx"][np.isin(split["test_idx"], cell_rows)]
        for i in test_idx:
            test_map[str(labels.iloc[int(i)].genome_id)] = int(i)
        outside = [g for g in ids if g not in test_map]
        if outside:
            raise ValueError(f"{tag}: {len(outside)} predicted genomes outside the frozen "
                             "test split")
        ti = np.array([test_map[g] for g in ids])
        y = labels.iloc[ti].sir.eq("R").to_numpy(dtype=int)
        groups = np.asarray(split["group_ids"][ti], dtype=str)
        for seed in SEEDS:
            mapped = {str(r["genome_id"]): int(r["y_true"]) for r in frames[seed]}
            if any(mapped[g] != int(y[i]) for i, g in enumerate(ids)):
                raise ValueError(f"{tag}: seed {seed} y_true differs from the labels")
        if len(set(y.tolist())) != 2:
            unevaluable_rows.append({**base, "status": "SINGLE_CLASS_TEST",
                                     "n_test_split": int(len(test_idx)),
                                     "note": "test population has one class only"})
            continue
        missing_ani99 = sorted(set(ids) - set(ani99))
        if missing_ani99:
            raise ValueError(f"{tag}: missing ANI99 mapping for {len(missing_ani99)} genomes")
        ani99_groups = np.array([ani99[g] for g in ids])

        prob_by_seed = {seed: {str(r["genome_id"]): float(r["y_prob"])
                               for r in frames[seed]} for seed in SEEDS}
        ft_scores = np.stack([[prob_by_seed[seed][g] for g in ids] for seed in SEEDS])
        mean_ft = ft_scores.mean(axis=0)

        tr = split["train_idx"][np.isin(split["train_idx"], cell_rows)]
        ytr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
        if len(set(ytr.tolist())) != 2:
            unevaluable_rows.append({**base, "status": "UNAVAILABLE_TRAIN",
                                     "n_test_split": int(len(test_idx)),
                                     "note": "outer training rows are single-class"})
            continue
        vectorizer = DictVectorizer()
        xtr = vectorizer.fit_transform(
            [records_source.get(g, {}) for g in labels.iloc[tr].genome_id])
        xte = vectorizer.transform([records_source.get(g, {}) for g in ids])
        if xtr.shape[1] == 0:
            raise ValueError(f"{tag}: no presence features at all")
        populations[tag] = {
            "cell": tag, "fold": fold, "cell_kind": kind, "models": list(models),
            "seeds": list(SEEDS), "n_test": int(len(ids)),
            "n_test_split": int(len(test_idx)), "n_train": int(len(tr)),
            "n_train_with_features": int(
                sum(1 for g in labels.iloc[tr].genome_id if records_source.get(g))),
            "n_presence_features": int(xtr.shape[1]),
            "n_R": int(y.sum()), "n_S": int(len(y) - y.sum()),
            "n_genome_groups": int(len(set(groups.tolist()))),
            "primary_bootstrap_unit": primary_unit,
            "n_primary_groups": int(len(set(groups.tolist()))),
            "n_ani99_clusters": int(len(set(ani99_groups.tolist()))),
            "n_ani99_R_clusters": int(len(set(ani99_groups[y == 1].tolist()))),
            "n_ani99_S_clusters": int(len(set(ani99_groups[y == 0].tolist()))),
            "prediction_source": args.prediction_source,
            "bootstrap_units": [f"{primary_unit} (primary)", "frozen ANI99 components "
                                "(sensitivity)"],
            "labels_sha256": sha(args.labels),
            "split_npz_sha256": sha(split_path),
            "split_arrays_sha256": contract["arrays_sha256"],
            "inventory_sha256": sha(args.inventory),
            "ani99_cluster_sha256": sha(args.ani99),
            "logreg_solver": os.environ["AMR_LOGREG_SOLVER"],
            "training_rows": "all outer training rows of the cell (historical presence "
                             "protocol), not ft03's inner train/valid fit rows",
        }
        frame = pd.DataFrame({"genome_id": ids, "group_id": groups, "y_true": y})
        for i, seed in enumerate(SEEDS):
            frame[f"ft_s{seed}"] = ft_scores[i]
        frame["s_ft"] = mean_ft

        for model in models:
            scores, fitting = [], []
            for i, seed in enumerate(SEEDS):
                clf = m16.get_model(model, seed)
                if model in ("rf", "xgb"):
                    clf.set_params(n_jobs=1)
                with threadpool_limits(limits=1), \
                        warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    clf.fit(m16.fit_input(model, xtr), ytr)
                    score = clf.predict_proba(xte)[:, 1].astype(np.float64)
                if any(w.category.__name__ == "ConvergenceWarning" for w in caught):
                    raise ValueError(f"{tag} {model} seed {seed}: convergence failure "
                                     "retained; no claim")
                if not np.isfinite(score).all():
                    raise ValueError(f"{tag} {model} seed {seed}: non-finite prediction")
                scores.append(score)
                fitting.append({"cell": tag, "model": model, "seed": seed,
                                "solver": solver if model == "logreg" else None,
                                "n_features": int(xtr.shape[1]),
                                "params": clf.get_params(),
                                "n_iter": np.asarray(getattr(clf, "n_iter_", [])).tolist(),
                                "warnings": [{"category": w.category.__name__,
                                              "message": str(w.message)} for w in caught]})
            scores = np.stack(scores)
            mean_presence = scores.mean(axis=0)
            frame[f"s_presence_{model}"] = mean_presence
            for i, seed in enumerate(SEEDS):
                frame[f"presence_{model}_s{seed}"] = scores[i]
                ft_auc = m16.auroc(y, ft_scores[i])
                pr_auc = m16.auroc(y, scores[i])
                per_seed_rows.append({
                    "cell": tag, "species": cell[0], "drug": cell[1],
                    "cell_kind": kind, "graded": kind == "PASS",
                    "model": model, "seed": seed, "n_test": int(len(ids)),
                    "auroc_ft": float(ft_auc), "auroc_presence": float(pr_auc),
                    "delta": float(ft_auc) - float(pr_auc),
                    "note": "per-seed point estimates; no per-seed interval exists"})
            ft_mean, ft_std = seed_mean_std([r["auroc_ft"] for r in per_seed_rows
                                            if r["cell"] == tag and r["model"] == model])
            pr_mean, pr_std = seed_mean_std([r["auroc_presence"] for r in per_seed_rows
                                             if r["cell"] == tag and r["model"] == model])
            row = {"cell": tag, "species": cell[0], "drug": cell[1],
                   "cell_kind": kind, "graded": kind == "PASS", "model": model,
                   "n_test": int(len(ids)),
                   "n_genome_groups": populations[tag]["n_genome_groups"],
                   "primary_bootstrap_unit": primary_unit,
                   "n_primary_groups": populations[tag]["n_primary_groups"],
                   "n_ani99_clusters": populations[tag]["n_ani99_clusters"],
                   "auroc_ft_mean": ft_mean, "auroc_ft_std": ft_std,
                   "auroc_ft_ensemble": float(m16.auroc(y, mean_ft)),
                   "auroc_presence_mean": pr_mean, "auroc_presence_std": pr_std,
                   "auroc_presence_ensemble": float(m16.auroc(y, mean_presence)),
                   "margin": args.margin}
            for unit, resample_groups in bootstrap_group_specs(
                    fold, contract["group_key"], groups, ani99_groups):
                info = {}
                delta, lo, hi = m16.paired_bootstrap_delta(
                    y, mean_ft, mean_presence, n_boot=args.n_boot, seed=args.boot_seed,
                    groups=resample_groups, info=info)
                unit_rows.append({
                    "cell": tag, "species": cell[0], "drug": cell[1],
                    "cell_kind": kind, "model": model, "unit": unit,
                    "n_boot": args.n_boot,
                    "n_resampling_units": populations[tag][
                        "n_primary_groups" if unit == primary_unit else "n_ani99_clusters"],
                    "n_boot_valid": int(info.get("n_boot_valid", 0)),
                    "delta": float(delta), "ci_lo": float(lo), "ci_hi": float(hi),
                    "margin": args.margin, "verdict": interval_verdict(lo, hi, args.margin),
                    "is_primary": unit == primary_unit})
                if unit == primary_unit:
                    row.update(delta=float(delta), ci_lo=float(lo), ci_hi=float(hi),
                               n_boot_valid=int(info.get("n_boot_valid", 0)),
                               verdict=interval_verdict(lo, hi, args.margin))
                else:
                    row.update(delta_ani99=float(delta), ci_lo_ani99=float(lo),
                               ci_hi_ani99=float(hi),
                               n_boot_valid_ani99=int(info.get("n_boot_valid", 0)),
                               verdict_ani99=interval_verdict(lo, hi, args.margin))
            ensemble_rows.append(row)
            fit_log.extend(fitting)
        paired_frames[tag] = frame

    # ---- RQ5: four historical denominators on the run's own joint tables ----
    genome_species = {}
    for row in labels.itertuples(index=False):
        genome = str(row.genome_id)
        species = str(row.species)
        if genome_species.setdefault(genome, species) != species:
            raise ValueError(f"conflicting species for genome {genome} in the labels")
    joint_by_seed, rq5_rows, dropped_rows = {}, [], {}
    for seed in SEEDS:
        path = Path(seeds_dir[seed]) / JOINT_TEMPLATE.format(fold=fold)
        if not path.is_file():
            raise ValueError(f"seed {seed}: RQ5 joint table missing ({path}); a 19-head run "
                             "must produce it (check the meropenem head and the "
                             "ceftazidime/avibactam head)")
        rows, dropped = load_joint(path, fold, seed, genome_species)
        joint_by_seed[seed] = rows
        dropped_rows[seed] = {"n_dropped_wrong_species": len(dropped),
                              "sha256": sha(path), "path": str(path)}
        panels = rq5_panels(rows, KW, seed)
        ec_panels = rq5_panels(rows, EC, seed)
        for panel in PANELS:
            rq5_rows.append({k: v for k, v in panels[panel].items() if k != "genome_ids"})
            rq5_rows.append({k: v for k, v in ec_panels[panel].items()
                             if k != "genome_ids"})
    rq5_identity = {}
    for species in RQ5_SPECIES:
        for panel in PANELS:
            members, observed = {}, {}
            for seed in SEEDS:
                selected = rq5_panels(joint_by_seed[seed], species, seed)[panel]
                member_ids = tuple(selected["genome_ids"])
                members[seed] = member_ids
                keep = set(member_ids)
                observed[seed] = tuple(sorted(
                    (r["genome_id"], r["y_cazavi"], r["y_meropenem"])
                    for r in joint_by_seed[seed]
                    if r["species"] == species and r["genome_id"] in keep))
            if len(set(members.values())) != 1:
                raise ValueError(f"RQ5 {species}/{panel}: population differs across seeds")
            if len(set(observed.values())) != 1:
                raise ValueError(f"RQ5 {species}/{panel}: observed labels differ across "
                                 "seeds")
            rq5_identity[f"{species}|{panel}"] = {
                "n": len(members[SEEDS[0]]), "identical_across_seeds": True}
    for row in rq5_ensemble(joint_by_seed).values():
        rq5_rows.append(row)
    historical = {}
    for species, expected in HISTORICAL_RQ5.items():
        seed_summary = {seed: rq5_panels(joint_by_seed[seed], species, seed)
                        for seed in SEEDS}
        carriers = seed_summary[SEEDS[0]]["exclusion_carriers"]["n"]
        both = seed_summary[SEEDS[0]]["both_labelled"]["n"]
        common = seed_summary[SEEDS[0]]["both_labelled_carriers"]
        entry = {"species": species, "n_carriers": carriers, "n_both_labelled": both,
                 "n_common": common["n"],
                 "pred_RS_per_seed": [seed_summary[s]["both_labelled_carriers"]["n_pred_RS"]
                                      for s in SEEDS],
                 "observed_RS_common": common["n_obs_true_RS"],
                 "historical": expected,
                 "matches_historical_denominators":
                     carriers == expected["n_carriers"] and both == expected["n_both_labelled"],
                 "matches_historical_common": common["n"] == expected["n_common"],
                 "note": "the pre-G4 21 common strains are the intersection of the carrier "
                         "and both-labelled sets; this rebuild reports the number it "
                         "measures instead of assuming it"}
        historical[species] = entry
        if args.require_historical_rq5 and not (
                entry["matches_historical_denominators"]
                and entry["matches_historical_common"]):
            raise ValueError(f"RQ5 historical denominators not reproduced: {entry}")
    # Only the denominators are required: after a retrain the predicted counts are
    # allowed to move, and demanding the old 1/0/0 would be a post-hoc consistency
    # check on numbers the historical weights produced.

    # ---- cost ----
    cost_records = []
    for path in args.seed_runs:
        cost_records += parse_cost_records(Path(path), fold)
    cost_table, cost_summary = cost_rows(cost_records, SEEDS)

    # ---- write ----
    pd.DataFrame(per_seed_rows).to_csv(out / "per_seed.csv", index=False)
    pd.DataFrame(ensemble_rows).to_csv(out / "ensemble.csv", index=False)
    pd.DataFrame(unit_rows).to_csv(out / "resample_units.csv", index=False)
    pd.DataFrame([r for r in unit_rows if r["unit"] == "ani99"]).to_csv(
        out / "ani99_sensitivity.csv", index=False)
    pd.DataFrame(unevaluable_rows).to_csv(out / "unevaluable.csv", index=False)
    paired_dir = out / "paired"
    paired_dir.mkdir(exist_ok=True)
    for tag, frame in paired_frames.items():
        species, drug = cell_of(tag)
        frame.to_csv(paired_dir / f"{acceptance.cell_slug(species, drug)}.csv", index=False)
    pd.DataFrame(cost_table).to_csv(out / "cost.csv", index=False)
    pd.DataFrame(rq5_rows).to_csv(out / "rq5_panel.csv", index=False)
    (out / "populations.json").write_text(json.dumps(populations, indent=2) + "\n")
    (out / "fit_log.json").write_text(json.dumps(fit_log, indent=2, default=str) + "\n")
    (out / "acceptance_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    (out / "rq5.json").write_text(json.dumps(
        {"identity": rq5_identity, "historical": historical,
         "joint_tables": dropped_rows,
         "threshold": JOINT_THRESHOLD,
         "threshold_role": "diagnostic only; never a clinical operating point",
         "denominators": ["all_test", "exclusion_carriers", "both_labelled",
                          "both_labelled_carriers"],
         "limits": ["missing labels are not false positives",
                    "the both-labelled subset is selected and its missingness is not "
                    "assumed random",
                    "no drug-treatment or clinical risk multiplier follows"]},
        indent=2) + "\n")
    (out / "cost_summary.json").write_text(json.dumps(cost_summary, indent=2) + "\n")

    if args.prediction_source != "run":
        source_audit = {
            "prediction_source": args.prediction_source,
            "repeat_a_sha256": {seed: audit["seeds"][seed]["repeat_a_sha256"]
                                for seed in SEEDS},
            "drift_max_abs": {seed: audit["seeds"][seed]["drift_max_abs"] for seed in SEEDS},
            "note": "the statistics use each seed's repeat_a predictions; the run's own "
                    "preds_<fold>.csv is the audited historical baseline and is NOT the "
                    "source of the reported AUROC",
        }
        (out / "prediction_source.json").write_text(json.dumps(source_audit, indent=2) + "\n")

    graded = [r for r in ensemble_rows if r["graded"]]
    provenance = {
        "created_by": "experiments/ft03_statistics.py",
        "scope": f"ft03 multitask {args.model} x {fold} fold x {len(cells)} cells x "
                 f"seeds {list(SEEDS)}; exploratory single-fold statistics",
        "prediction_source": args.prediction_source,
        "seeds": list(SEEDS), "models": list(models), "n_boot": args.n_boot,
        "bootstrap_seed": args.boot_seed,
        "bootstrap_units": [f"{primary_unit} (primary)", "frozen ANI99 components (sensitivity)"],
        "margin_note": f"legacy +/-{args.margin} research margin for the interval "
                       "description only; 95% percentile intervals, not a formal TOST "
                       "equivalence test",
        "seed_uncertainty": "bootstrap conditions on the fitted ensembles; seeds are "
                            "averaged, not resampled",
        "estimand": "AUROC of the three-seed mean pLM probability minus AUROC of the "
                    "three-seed mean presence probability, on the same test genomes",
        "cell_scope": f"{len(pass_tasks)} G1 PASS heads are graded; the "
                      f"{len(tasks) - len(pass_tasks)} CASE_ONLY CAZ-AVI heads are RQ5 "
                      "material only",
        "determinism_gate": f"every seed accepted by experiments/ft03_acceptance.py "
                            f"(status {acceptance.ACCEPTED}, repeat_a vs repeat_b "
                            f"<= {acceptance.ATOL}, rtol 0)",
        "limitations": [
            "single fold: no batch-wide inference, no G2/G4 gate",
            "95% percentile interval is descriptive; no TOST p-value, no equivalence claim",
            "presence models follow the historical protocol training on all outer "
            "training rows, not ft03's inner-fit rows",
            "no retraining, tuning or seed selection happens here",
            "one ft03 process predicts every head: the cost unit is a seed, not a cell",
        ],
        "environment": {k: package_version(k) for k in
                        ("numpy", "pandas", "scipy", "scikit-learn", "xgboost")},
        "inputs_sha256": {str(p): sha(p) for p in
                          [args.labels, split_path, args.inventory, args.ani99,
                           Path(__file__), REPO / "scripts/16_kmer_baseline.py",
                           REPO / "scripts/ft_03_multitask_ordinal.py",
                           REPO / "experiments/ft03_acceptance.py"]},
        "acceptance_inputs_sha256": audit["bundle_shas"],
        "training_artifacts_sha256": {
            f"s{seed}/{name}": sha(Path(seeds_dir[seed]) / name)
            for seed in SEEDS
            for name in (f"preds_{fold}.csv", f"metrics_{fold}.csv",
                         f"provenance_{fold}.json")},
    }
    (out / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")

    receipt = {
        "status": "FT03_MULTITASK_THREESEED_EXPLORATORY_COMPLETE",
        "fold": fold, "model": args.model, "seeds": list(SEEDS),
        "prediction_source": args.prediction_source,
        "n_registered_heads": len(tasks), "n_graded_cells": len(pass_tasks),
        "primary_bootstrap_unit": primary_unit,
        "n_cells_emitted": len(cells), "n_cells_evaluated": len(graded),
        "n_comparisons": len(graded), "baseline_fits": len(fit_log),
        "unevaluable_cells": len(unevaluable_rows),
        "deterministic_reload_verified": all(
            audit["seeds"][seed]["repeat_passed"] for seed in SEEDS),
        "reload_repeat_max_abs": {seed: audit["seeds"][seed]["repeat_max_abs"]
                                  for seed in SEEDS},
        "reload_drift_max_abs": {seed: audit["seeds"][seed]["drift_max_abs"]
                                 for seed in SEEDS},
        "primary_verdicts": {v: sum(r["verdict"] == v for r in graded)
                             for v in sorted({r["verdict"] for r in graded})},
        "ani99_verdicts": {v: sum(r["verdict_ani99"] == v for r in graded)
                           for v in sorted({r["verdict_ani99"] for r in graded})},
        "rq5": {"n_species": len(RQ5_SPECIES), "n_panels": len(PANELS),
                "historical": historical},
        "cost": cost_summary,
        "formal_tost": False, "all_g4_complete": False, "batch_conclusion": False,
        "independent_model_selection": False,
        "files_sha256": {p.name: sha(p) for p in sorted(out.iterdir()) if p.is_file()},
    }
    (out / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
