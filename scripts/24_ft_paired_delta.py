#!/usr/bin/env python3
"""Paired ΔAUROC (grouped bootstrap): fine-tuned pLM heads vs presence baseline.

Stage-6 G4-grade statistics. ``16_kmer_baseline`` stores no per-genome scores,
so the presence side is re-fit here exactly as in 21_g2_paired_delta (same
frozen split verify, same DictVectorizer presence branch, same 3-seed
protocol, BOOT_SEED from 16) and evaluated on the *ft model's own test
population* (ft eval sets differ from the frozen test rows because of the
allelic exclusion strip, so pairing happens on the ft genomes — both scorers
predict exactly those genomes, bootstrap resamples them identically).

Population contract: every ft-pred genome must exist in the frozen-split test
rows of its cell; violations fail the cell loudly (no silent drop). Seed
contract: the actual preds seed-file set of every cell/split must equal the
requested ``--seeds`` exactly (identity, not count) — missing, duplicate or
unexpected seeds fail closed, and each row records ``n_seeds``.

NO_DATA rescue (P1 family/time backfill): a *focus* cell whose every seed
``preds_<fold>.csv`` is empty (<=1 byte, what an ft run with zero usable
samples writes) is not an aggregation error, but it is also never assumed:
each seed's sibling ``metrics_<fold>.csv`` must prove that the cell's status
is exactly ``NO_DATA`` (missing/ unreadable metrics, a missing cell row, or
any other status fail closed). Only then the cell emits one
``status=NO_DATA`` row per presence model with delta/CI left blank, so
``g4_tost_fold`` keeps it in the full denominator as ``not_evaluable``.
Mixed empty/non-empty seeds and non-focus (ft03 multitask) empty files fail
closed — the cell universe cannot be guessed from empty preds.

Multitask missing-cell retention: a non-focus (ft03 multitask) run's full
cell universe comes from each seed's sibling ``metrics_<fold>.csv``, not from
the preds (a cell whose eval population is single-class writes a metrics row
but no pred rows). A cell with metrics rows but no aggregated pred rows is
kept in the output with its metrics status verbatim when that status is a
known unevaluable one (NO_DATA, SINGLE_CLASS_TEST, UNAVAILABLE_TRAIN,
NO_ALLELES), metadata consistent with the NO_DATA path (``n_test_ft=0``) and
delta/CI blank — so ``g4_tost_fold`` still counts it in the full denominator
as ``not_evaluable``. Status OK on a pred-less cell, a missing metrics row,
cross-seed status disagreement, or an unknown status all fail closed; the
preds-derived cells themselves are processed exactly as before.

Usage (repo root):
    .venv/bin/python scripts/24_ft_paired_delta.py --family ft03
    .venv/bin/python scripts/24_ft_paired_delta.py --family ft01
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_OUT_DIR = REPO / "results" / "ft_paired_delta"
DEFAULT_SPLITS = ("random",)  # most ft families ran the random outer fold
MODEL_CHOICES = ("logreg", "rf", "xgb")
DEFAULT_SEEDS = (42, 43, 44)
N_BOOT = 10_000

# "splits": None -> use the CLI --splits value (default DEFAULT_SPLITS); a tuple
# pins the family and makes any other explicit --splits raise (see resolve_splits).
FAMILIES = {
    "ft03": {
        "pattern": "results/ft03/s*/preds_random.csv",
        "focus_cell_only": False,  # multitask: all cells in one run
        "splits": None,
    },
    "ft01": {
        "pattern": "results/ft01/*/s*/preds_random.csv",
        "focus_cell_only": True,  # one LoRA run per focus cell
        "splits": None,
    },
    "ft02": {
        "pattern": "results/ft02/*/s*/preds_random.csv",
        "focus_cell_only": True,  # one fullFT run per focus cell
        "splits": None,
    },
    "ft_tier1": {
        "pattern": "results/ft_tier1/*/s*/preds_random.csv",
        "focus_cell_only": True,  # frozen-600M+head control (G4 tier 1)
        "splits": None,
    },
    "ft_tier4": {
        "pattern": "results/ft_tier4/*/s*/preds_random.csv",
        "focus_cell_only": True,  # fullFT-600M on m3max (G4 tier 4)
        "splits": None,
    },
    "ft03_clonal": {
        "pattern": "results/ft03_clonal/preds_genome_clonal_*.csv",
        "focus_cell_only": False,  # single multitask process, all cells in one file
        "splits": ("genome_clonal",),  # clonal preds only pair with the clonal split
    },
    # P1 family/time backfill (docs/rerun_plan_2026-10-26.md section 5): every
    # key is pinned to its own outer fold so a stray --splits cannot pair the
    # preds with the wrong frozen split; output names fold through --family.
    "ft01_family": {
        "pattern": "results/ft01_family/*/s*/preds_family.csv",
        "focus_cell_only": True,
        "splits": ("family",),
    },
    "ft01_time": {
        "pattern": "results/ft01_time/*/s*/preds_time.csv",
        "focus_cell_only": True,
        "splits": ("time",),
    },
    "ft02_family": {
        "pattern": "results/ft02_family/*/s*/preds_family.csv",
        "focus_cell_only": True,
        "splits": ("family",),
    },
    "ft02_time": {
        "pattern": "results/ft02_time/*/s*/preds_time.csv",
        "focus_cell_only": True,
        "splits": ("time",),
    },
    "ft_tier1_family": {
        "pattern": "results/ft_tier1_family/*/s*/preds_family.csv",
        "focus_cell_only": True,
        "splits": ("family",),
    },
    "ft_tier1_time": {
        "pattern": "results/ft_tier1_time/*/s*/preds_time.csv",
        "focus_cell_only": True,
        "splits": ("time",),
    },
    "ft_tier4_family": {
        "pattern": "results/ft_tier4_family/*/s*/preds_family.csv",
        "focus_cell_only": True,
        "splits": ("family",),
    },
    "ft_tier4_time": {
        "pattern": "results/ft_tier4_time/*/s*/preds_time.csv",
        "focus_cell_only": True,
        "splits": ("time",),
    },
    "ft03_family": {
        "pattern": "results/ft03_family/s*/preds_family.csv",
        "focus_cell_only": False,  # multitask: all cells in one run
        "splits": ("family",),
    },
    "ft03_time": {
        "pattern": "results/ft03_time/s*/preds_time.csv",
        "focus_cell_only": False,  # multitask: all cells in one run
        "splits": ("time",),
    },
}


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def slug_to_cell(slug: str) -> tuple[str, str]:
    """'klebsiella-pneumoniae-meropenem' -> (species, drug); unknown slug raises."""
    known = {
        "klebsiella-pneumoniae-meropenem": ("Klebsiella pneumoniae", "meropenem"),
        "klebsiella-pneumoniae-piperacillin-tazobactam":
            ("Klebsiella pneumoniae", "piperacillin/tazobactam"),
        "escherichia-coli-aztreonam": ("Escherichia coli", "aztreonam"),
        "escherichia-coli-ceftazidime": ("Escherichia coli", "ceftazidime"),
        "klebsiella-pneumoniae-ertapenem": ("Klebsiella pneumoniae", "ertapenem"),
    }
    if slug not in known:
        raise ValueError(f"unknown cell slug: {slug}")
    return known[slug]


SEED_DIR_RE = re.compile(r"^(?:s|seed)(\d+)$")
SEED_FILE_RE = re.compile(r"(?:^|_)(?:s|seed|ckpt)(\d+)(?=_|$)")


def seed_from_path(path: Path) -> int | None:
    """Run seed of a preds file: seed dir (``s42``/``seed42``) or filename stem
    token (``..._s43``/``_seed43``/``_ckpt42``). None when unparseable."""
    path = Path(path)
    m = SEED_DIR_RE.match(path.parent.name)
    if m:
        return int(m.group(1))
    m = SEED_FILE_RE.search(path.stem)
    return int(m.group(1)) if m else None


def match_seed_files(files: list[Path], requested: tuple[int, ...]) -> dict[int, Path]:
    """Exact set match: on-disk seed files == requested seeds (identity, not count).

    Fail-closed on unparseable paths, duplicate seeds (a rescued
    ``*_ckpt42.csv`` beside a native ``*_s42.csv`` would double-count seed 42),
    and any missing/unexpected seed — a matching *number* of files must never
    stand in for the matching *seeds*.
    """
    if not requested:
        raise ValueError("empty requested seed list")
    found: dict[int, Path] = {}
    for f in files:
        path = Path(f)
        seed = seed_from_path(path)
        if seed is None:
            raise ValueError(f"cannot parse seed from preds path: {path}")
        if seed in found:
            raise ValueError(
                f"duplicate preds for seed {seed}: {found[seed]} and {path}")
        found[seed] = path
    missing = sorted(set(requested) - set(found))
    unexpected = sorted(set(found) - set(requested))
    if missing or unexpected:
        raise ValueError(
            f"seed file set mismatch: requested={sorted(requested)} "
            f"found={sorted(found)} missing={missing} unexpected={unexpected}")
    return {s: found[s] for s in requested}


def aggregate_ft_preds(files: list[Path]) -> pd.DataFrame:
    """Mean ft probability per (species, drug, genome_id) across seed files.

    Every genome must appear once per seed file (n_seeds == len(files)) and
    y_true must agree across seeds; violations raise.
    """
    frames = [pd.read_csv(f, dtype={"genome_id": str}) for f in files]
    base_cols = {"species", "drug", "genome_id", "y_true", "y_prob"}
    for f, df in zip(files, frames):
        missing = base_cols - set(df.columns)
        if missing:
            raise ValueError(f"{f} missing columns {sorted(missing)}")
    all_rows = pd.concat(frames, ignore_index=True)
    chk = all_rows.groupby(["species", "drug", "genome_id"]).y_true.nunique()
    if (chk > 1).any():
        raise ValueError("conflicting y_true across ft seed files")
    agg = (all_rows.groupby(["species", "drug", "genome_id"], as_index=False)
           .agg(y_true=("y_true", "first"), y_prob=("y_prob", "mean"),
                n_seeds=("y_prob", "size")))
    uneven = agg[agg.n_seeds != len(files)]
    if not uneven.empty:
        raise ValueError(
            f"each genome needs one row per seed file ({len(files)}); "
            f"violations: {uneven[['genome_id', 'n_seeds']].to_dict('records')[:5]}")
    return agg


EMPTY_PREDS_MAX_BYTES = 1  # 0/1-byte csv cannot hold a header; ft runs write "\n"

# Metrics statuses that formally explain absent/unevaluable preds (ft scripts'
# row_base statuses); anything else on a pred-less cell fails closed.
UNEVALUABLE_STATUSES = frozenset({
    "NO_DATA", "SINGLE_CLASS_TEST", "UNAVAILABLE_TRAIN", "NO_ALLELES",
})


def preds_file_is_empty(path: Path) -> bool:
    """True for a preds csv too small to hold a header (empty ft-run product)."""
    return Path(path).stat().st_size <= EMPTY_PREDS_MAX_BYTES


def read_metrics_cell_statuses(path: Path) -> dict[tuple[str, str], str]:
    """(species, drug) -> status of one seed's metrics csv.

    Missing or unreadable files fail closed; duplicate rows for one cell are
    tolerated only when their statuses agree.
    """
    path = Path(path)
    if not path.is_file():
        raise ValueError(f"missing metrics file {path}")
    try:
        m = pd.read_csv(path, dtype=str, keep_default_na=False)
    except Exception as exc:
        raise ValueError(f"unreadable metrics {path}: {exc}") from exc
    missing = {"species", "drug", "status"} - set(m.columns)
    if missing:
        raise ValueError(f"{path} missing columns {sorted(missing)}")
    by_cell: dict[tuple[str, str], set[str]] = {}
    for r in m.itertuples():
        by_cell.setdefault((r.species, r.drug), set()).add(r.status)
    conflict = {k: sorted(v) for k, v in by_cell.items() if len(v) != 1}
    if conflict:
        raise ValueError(f"{path}: conflicting statuses for cells {conflict}")
    return {k: next(iter(v)) for k, v in by_cell.items()}


def verify_no_data_evidence(files: list[Path], split: str, species: str,
                            drug: str) -> None:
    """Every empty seed preds must be backed by an exact metrics NO_DATA row.

    For each preds file, the sibling ``metrics_<split>.csv`` in the same
    directory must exist, be readable, and contain a row for exactly this
    (species, drug) whose ``status`` is precisely ``NO_DATA``. A missing or
    unreadable metrics file, a missing cell row, or any other status (OK,
    NO_ALLELES, UNAVAILABLE_CLASS_COUNTS, ...) all raise — another status is
    never reinterpreted as NO_DATA.
    """
    for f in files:
        preds = Path(f)
        metrics_path = preds.parent / f"metrics_{split}.csv"
        try:
            statuses = read_metrics_cell_statuses(metrics_path)
        except ValueError as exc:
            raise ValueError(
                f"empty preds {preds} without NO_DATA evidence: {exc}") from exc
        status = statuses.get((species, drug))
        if status is None:
            raise ValueError(
                f"no metrics row for cell {species}/{drug} in {metrics_path}")
        if status != "NO_DATA":
            raise ValueError(
                f"{metrics_path}: cell {species}/{drug} status "
                f"[{status}] is not exactly NO_DATA")


def cell_split_counts(labels, sp, species, drug) -> tuple[int, int]:
    """Frozen-split (n_train, n_test) row counts of one cell."""
    cell_idx = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
    tr = sp["train_idx"][np.isin(sp["train_idx"], cell_idx)]
    te = sp["test_idx"][np.isin(sp["test_idx"], cell_idx)]
    return len(tr), len(te)


def cell_summary(sp, contract, species, drug, n_train, n_test_ft, n_test_split,
                 seeds, label_sha) -> dict:
    """Shared metadata block of one cell's model rows (any status)."""
    return {
        "split": str(sp.get("split_name", contract.get("split", ""))),
        "species": species,
        "drug": drug,
        "n_train": int(n_train),
        "n_test_ft": int(n_test_ft),
        "n_test_split": int(n_test_split),
        "n_seeds": int(len(seeds)),
        "bootstrap_unit": str(contract.get("group_key", "")),
        "labels_sha256": label_sha,
    }


def unevaluable_cell_rows(summary: dict, models, status: str) -> list[dict]:
    """One row per presence model for a cell kept unevaluable-but-reported.

    The status is carried verbatim (metrics evidence, see
    ``UNEVALUABLE_STATUSES``). Delta/CI values are deliberately left blank:
    ``g4_tost_fold`` treats any non-OK status as ``not_evaluable`` (blank
    numerics) while the rows keep the cell in the full 39-cell denominator.
    """
    return [{**summary, "model": m, "n_missing_from_split": 0, "status": status}
            for m in models]


def unevaluable_missing_cell_rows(fs: list[Path], split: str, labels, sp,
                                  contract, seeds, models, label_sha,
                                  present_cells) -> list[dict]:
    """Retain non-focus cells that have metrics rows but no aggregated preds.

    The cell universe of a multitask run is defined by each seed's sibling
    ``metrics_<split>.csv`` (preds only carry the evaluable cells). For every
    metrics cell missing from ``present_cells`` (the aggregated preds), each
    seed must carry that cell's metrics row with one identical status, and
    that status must be a known unevaluable one — the cell is then emitted
    with its metrics status verbatim (delta/CI blank). A missing row in any
    seed, cross-seed status disagreement, or a status outside
    ``UNEVALUABLE_STATUSES`` (including OK: preds lost? fail-closed) raises.
    """
    per_seed = [read_metrics_cell_statuses(
        Path(f).parent / f"metrics_{split}.csv") for f in fs]
    universe = sorted(set().union(*[set(m) for m in per_seed]))
    present = set(present_cells)
    rows: list[dict] = []
    for species, drug in universe:
        if (species, drug) in present:
            continue
        by_seed = {seed_from_path(f): m.get((species, drug))
                   for f, m in zip(fs, per_seed)}
        absent = sorted(s for s, st in by_seed.items() if st is None)
        if absent:
            raise ValueError(
                f"cell {species}/{drug}: missing metrics row in seed(s) "
                f"{absent} of split {split}")
        if len(set(by_seed.values())) != 1:
            raise ValueError(
                f"cell {species}/{drug}: inconsistent metrics statuses across "
                f"seeds {by_seed}")
        status = next(iter(by_seed.values()))
        if status not in UNEVALUABLE_STATUSES:
            raise ValueError(
                f"cell {species}/{drug}: metrics status {status!r} is not a "
                f"known unevaluable status {sorted(UNEVALUABLE_STATUSES)} "
                "while preds rows are missing; refusing to reclassify")
        n_train, n_test_split = cell_split_counts(labels, sp, species, drug)
        rows.extend(unevaluable_cell_rows(cell_summary(
            sp, contract, species, drug, n_train=n_train, n_test_ft=0,
            n_test_split=n_test_split, seeds=seeds, label_sha=label_sha),
            models, status))
    return rows


def slugify(text: str) -> str:
    """'Klebsiella pneumoniae' -> 'klebsiella-pneumoniae'; same for drugs."""
    return re.sub(r"[^a-z0-9]+", "-", text.lower()).strip("-")


def dump_cell_preds(dump_dir: Path, family: str, species: str, drug: str,
                    model: str, frame: pd.DataFrame) -> Path:
    """Write per-genome ft/presence scores for one (cell, model) as csv."""
    dump_dir.mkdir(parents=True, exist_ok=True)
    out = dump_dir / f"{family}_{slugify(species)}_{slugify(drug)}_{model}.csv"
    frame.to_csv(out, index=False)
    return out


def cell_rows(m16, labels, sp, contract, records, species, drug, ft_cell,
              models, seeds, n_boot, label_sha, dump_dir: Path | None = None,
              family: str = "") -> list[dict]:
    """One paired-delta row per presence model for one cell."""
    from sklearn.feature_extraction import DictVectorizer

    cells = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
    tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
    te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
    y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
    test_frame = labels.iloc[te][["genome_id"]].copy()
    test_frame["y_te"] = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
    test_frame["group"] = np.asarray(sp["group_ids"][te])

    summary = cell_summary(
        sp, contract, species, drug, n_train=len(tr), n_test_ft=len(ft_cell),
        n_test_split=len(te), seeds=seeds, label_sha=label_sha)
    if len(set(y_tr)) < 2:
        return [{**summary, "model": m, "status": "UNAVAILABLE_TRAIN"}
                for m in models]

    j = ft_cell.merge(test_frame, on="genome_id", how="left", indicator=True)
    missing = int((j._merge != "both").sum())
    if missing:
        # ft population must be a subset of the frozen test rows
        return [{**summary, "model": m, "n_missing_from_split": missing,
                 "status": "FT_GENOMES_OUTSIDE_FROZEN_SPLIT"}
                for m in models]
    if not (j.y_true.to_numpy() == j.y_te.to_numpy()).all():
        return [{**summary, "model": m, "status": "FT_LABELS_CONFLICT"} for m in models]
    if len(set(j.y_te)) < 2:
        return [{**summary, "model": m, "status": "SINGLE_CLASS_TEST"}
                for m in models]

    tr_genomes = labels.iloc[tr].genome_id.tolist()
    te_genomes = j.genome_id.tolist()
    vectorizer = DictVectorizer(sparse=True)
    x_p_tr = vectorizer.fit_transform([records.get(g, {}) for g in tr_genomes])
    x_p_te = vectorizer.transform([records.get(g, {}) for g in te_genomes])
    if x_p_tr.shape[1] == 0:
        raise ValueError(f"no presence training features in cell {species}/{drug}")

    y_te = j.y_te.to_numpy(dtype=int)
    groups = j.group.to_numpy()
    s_ft = j.y_prob.to_numpy(dtype=float)

    rows = []
    for model in models:
        scores_p = m16._seed_scores(model, x_p_tr, y_tr, x_p_te, seeds)
        s_p = np.mean(np.stack(scores_p), axis=0)
        if dump_dir is not None:
            dump_cell_preds(dump_dir, family, species, drug, model, pd.DataFrame({
                "genome_id": te_genomes,
                "y_true": y_te,
                "group": groups,
                "s_ft": s_ft,
                "s_presence": s_p,
            }))
        auroc_ft = float(m16.metric_fn("auroc", y_te, s_ft))
        auroc_p = float(m16.metric_fn("auroc", y_te, s_p))
        boot_info: dict = {}
        point, lo, hi = m16.paired_bootstrap_delta(
            y_te, s_ft, s_p, "auroc", n_boot=n_boot, seed=m16.BOOT_SEED,
            groups=groups, info=boot_info,
        )
        rows.append({
            **summary,
            "model": model,
            "auroc_ft": auroc_ft,
            "auroc_presence": auroc_p,
            "delta_auroc": float(point),
            "delta_ci_lo": float(lo),
            "delta_ci_hi": float(hi),
            "delta_ci_n_boot_valid": int(boot_info["n_boot_valid"]),
            "n_missing_from_split": 0,
            "status": "OK",
        })
    return rows


def resolve_splits(family: str, requested: tuple[str, ...] | None) -> tuple[str, ...]:
    """Family-pinned splits override the CLI default; an explicit mismatch raises."""
    pinned = FAMILIES[family].get("splits")
    if pinned is not None:
        if requested is not None and tuple(requested) != tuple(pinned):
            raise ValueError(
                f"family {family} is pinned to splits {tuple(pinned)}, "
                f"got {tuple(requested)}")
        return tuple(pinned)
    return tuple(requested) if requested is not None else DEFAULT_SPLITS


# Canonical output schema. pd.DataFrame(rows) ordered columns by first
# appearance across row dicts, so a NO_DATA-first run (ft03 multitask retains
# missing cells before the scored loop) put n_missing/status before the
# auroc/CI columns while an OK-first run (ft01/ft02 focus cells) put them
# after — same schema, two orders. run_family reindexes to this order;
# unknown future columns are appended at the tail (never dropped).
STABLE_OUTPUT_COLUMNS = (
    "family", "split", "species", "drug",
    "n_train", "n_test_ft", "n_test_split", "n_seeds",
    "bootstrap_unit", "labels_sha256", "model",
    "auroc_ft", "auroc_presence", "delta_auroc",
    "delta_ci_lo", "delta_ci_hi", "delta_ci_n_boot_valid",
    "n_missing_from_split", "status",
)


def stable_output_frame(rows: list[dict], family: str) -> pd.DataFrame:
    """DataFrame in STABLE_OUTPUT_COLUMNS order; extra keys append at the tail."""
    out = pd.DataFrame(rows)
    if "family" not in out.columns:
        out.insert(0, "family", family)
    extras = [c for c in out.columns if c not in STABLE_OUTPUT_COLUMNS]
    return out.reindex(columns=[*STABLE_OUTPUT_COLUMNS, *extras])


def run_family(family: str, args, m16, labels, label_sha, records, seeds,
               models, n_boot, splits: tuple[str, ...] | None = None,
               dump_dir: Path | None = None) -> pd.DataFrame:
    """Aggregate per-seed ft preds per cell and emit paired-delta rows.

    Per cell/split the seed-set identity check (``match_seed_files``) still
    runs first — including cells later rescued as NO_DATA; the empty-preds
    shortcut never bypasses the seed contract. A focus cell whose every seed
    preds file is empty (<=1 byte) is rescued only with exact per-seed
    ``metrics_<split>.csv`` NO_DATA evidence (``verify_no_data_evidence``);
    mixed empty/non-empty seeds, other/missing metrics statuses, and
    non-focus (ft03 multitask) empty files all fail closed. For a non-focus
    run with non-empty preds, cells present in the per-seed metrics but
    absent from the aggregated preds are retained with their metrics status
    (``unevaluable_missing_cell_rows``) so the multitask cell universe stays
    complete for g4_tost_fold; preds-derived cells are processed unchanged.
    The returned frame is reindexed to ``STABLE_OUTPUT_COLUMNS`` so the csv
    column order no longer depends on which row type was emitted first.
    """
    cfg = FAMILIES[family]
    splits = resolve_splits(family, splits)
    files = sorted(REPO.glob(cfg["pattern"]))
    if not files:
        raise SystemExit(f"no ft preds for family {family}: {cfg['pattern']}")
    if cfg["focus_cell_only"]:
        # group seed dirs under each cell slug so seeds aggregate per cell
        by_slug: dict[str, list[Path]] = {}
        for f in files:
            by_slug.setdefault(f.parent.parent.name, []).append(f)
        groups = [(slug_to_cell(slug), fs) for slug, fs in by_slug.items()]
    else:
        groups = [(None, files)]

    rows: list[dict] = []
    for split in splits:
        sp, contract = m16.verified_split(
            args.splits_dir / (split + ".npz"), labels, label_sha)
        for focus, fs in groups:
            # per cell/split: the on-disk seed file set must equal the requested
            # seeds exactly (identity, not count) — missing seeds fail closed
            seed_files = match_seed_files(fs, seeds)
            fs = [seed_files[s] for s in seeds]
            empty = [preds_file_is_empty(f) for f in fs]
            if any(empty) and not all(empty):
                raise ValueError(
                    f"cell {focus}: mixed empty/non-empty ft seed preds for "
                    f"split {split}: "
                    + ", ".join(f"{s}={'empty' if e else 'scored'}"
                                for s, e in sorted(zip(seeds, empty)))
                    + "; refusing to mix NO_DATA evidence with scored seeds")
            if all(empty):
                if focus is None:
                    raise ValueError(
                        f"all ft preds for family {family} split {split} are "
                        f"empty ({[str(f) for f in fs]}) and the cell universe "
                        "cannot be inferred from empty files "
                        "(focus_cell_only=False); refusing to guess cells")
                species, drug = focus
                verify_no_data_evidence(fs, split, species, drug)
                n_train, n_test_split = cell_split_counts(
                    labels, sp, species, drug)
                rows.extend(unevaluable_cell_rows(cell_summary(
                    sp, contract, species, drug, n_train=n_train,
                    n_test_ft=0, n_test_split=n_test_split, seeds=seeds,
                    label_sha=label_sha), models, "NO_DATA"))
                continue
            agg = aggregate_ft_preds(fs)
            cells = ([focus] if focus is not None else
                     sorted({(r.species, r.drug) for r in agg.itertuples()}))
            if focus is None:
                # multitask: metrics define the full cell universe; cells with
                # metrics evidence but no pred rows stay in the denominator
                rows.extend(unevaluable_missing_cell_rows(
                    fs, split, labels, sp, contract, seeds, models, label_sha,
                    cells))
            for species, drug in cells:
                ft_cell = agg[(agg.species == species) & (agg.drug == drug)]
                if ft_cell.empty:
                    raise ValueError(
                        f"cell {species}/{drug} has no ft pred rows in "
                        f"{sorted(seed_files.values())} (seed set "
                        f"{sorted(seed_files)}); refusing a silent skip")
                rows.extend(cell_rows(
                    m16, labels, sp, contract, records, species, drug,
                    ft_cell, models, seeds, n_boot, label_sha,
                    dump_dir=dump_dir, family=family))
    return stable_output_frame(rows, family)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--family", choices=sorted(FAMILIES), required=True)
    ap.add_argument("--splits", default=None,
                    help="comma-separated frozen split names; default: the "
                         "family's pinned splits if any, else "
                         + ",".join(DEFAULT_SPLITS))
    ap.add_argument("--models", default=",".join(MODEL_CHOICES))
    ap.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--dump-preds", type=Path, default=None, metavar="DIR",
                    help="write per-genome ft/presence scores under DIR "
                         "({family}_{species}_{drug}_{model}.csv); default: no dump")
    args = ap.parse_args(argv)

    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    models = tuple(args.models.split(","))
    if set(models) - set(MODEL_CHOICES):
        raise ValueError("unknown model")
    if args.n_boot < 1:
        raise ValueError("invalid bootstrap count")
    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    seeds = tuple(int(s) for s in args.seeds.split(","))
    requested_splits = tuple(args.splits.split(",")) if args.splits else None
    splits = resolve_splits(args.family, requested_splits)  # fail fast on pin mismatch

    frame = run_family(args.family, args, m16, labels, label_sha, records,
                       seeds, models, args.n_boot, splits=requested_splits,
                       dump_dir=args.dump_preds)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    out_csv = args.out_dir / f"paired_delta_{args.family}_vs_presence.csv"
    frame.to_csv(out_csv, index=False)
    provenance = {
        "labels_sha256": label_sha,
        "inventory": str(args.inventory),
        "inventory_sha256": sha256_file(args.inventory),
        "delta_definition": "auroc_ft - auroc_presence on the ft test "
                            "population, paired grouped bootstrap",
        "population_note": "pairing population = ft model's own eval genomes; "
                           "presence side predicts the same genomes",
        "n_boot": args.n_boot,
        "seeds": args.seeds,
        "n_seeds": len(seeds),
        "seed_policy": "preds seed-file set must equal --seeds exactly per "
                       "cell/split (identity, not count); missing/duplicate "
                       "seeds fail closed",
        "models": args.models,
        "splits": ",".join(splits),
        "preds_pattern": FAMILIES[args.family]["pattern"],
        "dump_preds": str(args.dump_preds) if args.dump_preds else None,
    }
    out_csv.with_suffix(".json").write_text(
        json.dumps(provenance, indent=2) + "\n")
    n_ok = int((frame.status == "OK").sum())
    print(f"wrote {len(frame)} rows ({n_ok} OK) to {out_csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
