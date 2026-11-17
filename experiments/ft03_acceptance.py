#!/usr/bin/env python3
"""ft03 multitask run acceptance + two-process strict-deterministic reload.

Scope: ``scripts/ft_03_multitask_ordinal.py`` runs that predict the **19 heads**
(17 G1 PASS cells + the 2 CASE_ONLY ``ceftazidime/avibactam`` cells appended by
``--extra-drugs``) on one frozen outer fold. Every seed is one trained model, so
a seed is accepted only when all of the following hold, before any number is
used elsewhere:

* **19 heads**: ``g1_counts_with_clones.csv`` still resolves to exactly 19 tasks
  (17 PASS/PASS+CLONE_WARNING + 2 CASE_ONLY CAZ-AVI with a meropenem head for
  the RQ5 joint table); the run's ``metrics_<fold>.csv``, ``provenance_<fold>.json``
  and checkpoint meta all carry that same task list, and the checkpoint holds 19
  head groups of the pinned architecture;
* **metrics/preds**: per seed the 19 metric rows must describe one net (identical
  ``best_epoch`` / ``best_valid_score`` / ``valid_metric`` / ``n_skipped_no_allele``),
  every ``OK`` cell's ``test_auroc`` is reproduced from its own prediction rows,
  per-task ``n_test`` agrees with the rebuilt test material, single-class cells
  retain their observed predictions without an AUROC, other unavailable cells
  carry no prediction rows, and every predicted ``y_true`` matches the repaired labels;
* **complete checkpoint / provenance**: exactly one of ``net`` / ``heads`` is
  stored; a ``full``-mode checkpoint must contain the finetuned backbone (a
  heads-only full-FT payload is refused, never substituted with pretrained
  weights); the embedded ``meta`` equals ``meta.json`` byte for byte; the
  provenance pins (repaired labels, split arrays, exclusion table, G1 table,
  variants, allele FASTA, model, mode, single seed, exact-sequence audit clean)
  are unchanged;
* **deterministic reload**: two independent processes (``--repeat a`` / ``b``)
  rebuild the test material through ft03's own data functions, reload the
  checkpoint strictly and predict with ``torch.use_deterministic_algorithms(True)``
  and ``CUBLAS_WORKSPACE_CONFIG=:4096:8``; the gate is repeat_a vs repeat_b
  ``max_abs <= 1e-6`` (rtol 0), while drift against the original run is audited
  and reported separately and is never required to be zero.

Nothing here trains, fits, tunes, selects a seed or rewrites an original
artifact. ``fit`` / ``make_step_fn`` / ``save_checkpoint`` are replaced by hard
failures in the reload path, and every original artifact is re-hashed after the
reload so a silent edit cannot pass.

One implementation note is recorded in every receipt: ft03's genome pooling uses
``torch.Tensor.index_add_``, which has no deterministic CUDA implementation and
raises under deterministic algorithms. The reload path therefore installs an
equivalent one-hot matmul segment sum (fixed summation order) instead of editing
the training script whose SHA the contract pins. That changes float summation
order only; run-vs-repeat drift is measured, never assumed.

Usage (repo root, on the GPU host that produced the run):

    .venv/bin/python experiments/ft03_acceptance.py --fold random \
        --seed-artifacts 42=results/ft03/s42 --seed-artifacts 43=results/ft03/s43 \
        --seed-artifacts 44=results/ft03/s44 \
        --checkpoint 42=models/ft03/seed42/checkpoint.pt \
        --checkpoint 43=models/ft03/seed43/checkpoint.pt \
        --checkpoint 44=models/ft03/seed44/checkpoint.pt \
        --out results/ft03_acceptance_20261115/random

``--audit-only`` stops before launching the reload processes.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import math
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

FOLDS = ("random", "family", "time", "genome_clonal")
SEEDS = (42, 43, 44)
N_TASKS = 19
N_PASS_TASKS = 17
N_CASE_TASKS = 2
CASE_JOINT_DRUG = "ceftazidime/avibactam"
CASE_JOINT_MEM = "meropenem"
G1_PASS_VERDICTS = ("PASS", "PASS+CLONE_WARNING")
MODELS = ("esmc-300m", "esmc-600m")
MODEL_HIDDEN = {"esmc-300m": 960, "esmc-600m": 1152}
MODES = ("full", "frozen-head")
STATUSES = ("OK", "SINGLE_CLASS_TEST", "NO_DATA", "UNAVAILABLE_TRAIN", "NO_ALLELES")
EXACT_CLEAN = "EXACT_SEQUENCE_CLEAN"
ACCEPTED = "FT03_REPEAT_ACCEPTED_DRIFT_AUDITED"
FAILED = "FT03_REPEAT_FAILED_RETAINED"
FORBIDDEN_TRAINING_HOOKS = ("fit", "make_step_fn", "save_checkpoint")

ATOL = 1e-6
RTOL = 0.0
WORKSPACE = ":4096:8"
AUROC_TOL = 1e-12
BATCH_SIZE = 4
MAX_LENGTH = 1024
MIN_BACKBONE_KEYS = 64

# Repaired inputs (results/date_sequence_repair_20261109_v2 + repo data), the same
# pins the tier-1 statistics use. Changing any of them is a different experiment.
PINS = {
    "labels_sha256": "f94f322a67462f2bb9dad0f8a9096cd5585faf23499c3b0c769485e30314fdac",
    "inventory_sha256": "0b8a4f4b9a09735cc2b5373e56d5d5fb45a4821734e622404d54167df5cdec3b",
    "exclusion_sha256": "5672c32609a48a429c6ceabbb443eb4b94ee0ca56581ebd3d4e312313bcb4987",
    "g1_counts_sha256": "2685a88c0f30fcc56149461b021ea969c0e069f4908f044ac8c3b510609b573e",
    "variants_sha256": "9b41d28d7944f48959a3dfab3e8d3754629b45d31536cca8808f94427facf3ce",
    "allele_fasta_sha256": "27fcb06edfa03992977e57c4be641588c3d011bc7e127b31012b3308193a2026",
    "ani99_cluster_sha256": "9cbd63d58f1447308de3af12dfa081777e379207d22dde5d5575aa471d878872",
}
SPLIT_PINS = {
    "random": ("7a403abbdfc30e428c773ecdb016a84aaf7daf6ffd8f978443b02becf6d3f530",
               "c03c0c1d9f5b664faa29c23cd253b05d4383089fdf60b0c29a0e5769d1e0878b"),
    "family": ("14a012e3af62a45f019778d2f1e08e0d2304eb6a32c729ff279677152cc282c6",
               "3fb763c3d853843f13cff71140479a75b134ba6ce2925b5a409df1d054fc314b"),
    "time": ("31f8560807f63240f31d4b3b884963bcae7e50c4a8b0084f1420fa62a6f6f884",
             "7585d5a72db25fe31efb38dc234a8df75f38f755d5845044bd1e382ca93b6507"),
    "genome_clonal": ("59404aade9adeb707c278e20ccb46619cb0b498ffe17661de88bc6ca5631260c",
                      "6577ec7d91345b697e3fa94130a68247f420f6ab9e0ad91854d70c0b879e7d46"),
}
PROVENANCE_KEYS = (
    "labels_sha256", "split_arrays_sha256", "outer_fold", "seeds", "model", "mode",
    "n_tasks", "n_pass_tasks", "tasks", "extra_drugs", "exclusion",
    "eval_allele_scope", "g2", "g4",
)
META_KEYS = (
    "seed", "outer_fold", "model", "mode", "tasks", "labels_sha256",
    "split_arrays_sha256", "exclusion", "exclude_eval", "eval_allele_scope",
    "best_epoch", "best_valid_score", "valid_metric", "n_train_genomes",
    "n_valid_genomes", "n_test_genomes", "n_skipped_no_allele",
)


# ---------------------------------------------------------------------------
# Small helpers (standard library only; importable without torch/numpy)
# ---------------------------------------------------------------------------


def sha(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_rows(path) -> list[dict]:
    path = Path(path)
    if not path.is_file():
        raise ValueError(f"missing artifact: {path}")
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_json(path, value) -> None:
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False, default=str) + "\n")


def canonical_drug(drug) -> str:
    """ft03 writes the label spelling; a hyphenated CLI form selects zero rows."""
    return "piperacillin/tazobactam" if str(drug) == "piperacillin-tazobactam" else str(drug)


def cell_slug(species, drug) -> str:
    import re
    return re.sub(r"[^a-z0-9]+", "-", f"{species}-{drug}".lower()).strip("-")


def cell_label(cell) -> str:
    return f"{cell[0]}|{cell[1]}"


def close(value, target, tol=1e-12) -> bool:
    return math.isfinite(value) and abs(float(value) - float(target)) <= tol


def check(name: str, ok: bool, detail=None) -> dict:
    return {"name": name, "ok": bool(ok), "detail": detail}


def all_ok(checks) -> bool:
    return bool(checks) and all(c["ok"] for c in checks)


def auc(y, score) -> float:
    """Tie-averaged Mann-Whitney AUROC (same convention as 16_kmer_baseline)."""
    y = [int(v) for v in y]
    score = [float(v) for v in score]
    if len(y) != len(score) or not y:
        raise ValueError("label/score length differs or empty")
    pairs = sorted(zip(score, y, strict=True))
    n_pos = sum(y)
    n_neg = len(y) - n_pos
    if n_pos == 0 or n_neg == 0:
        return math.nan
    total = 0.0
    seen_neg = 0
    i = 0
    while i < len(pairs):
        j = i + 1
        while j < len(pairs) and pairs[j][0] == pairs[i][0]:
            j += 1
        pos = sum(v for _, v in pairs[i:j])
        neg = j - i - pos
        total += pos * (seen_neg + neg / 2.0)
        seen_neg += neg
        i = j
    return total / (n_pos * n_neg)


def fold_pin(fold: str) -> dict:
    """Pinned split digests of one fold; an unknown fold fails closed."""
    if fold not in FOLDS:
        raise ValueError(f"unsupported fold {fold!r}; registered: {list(FOLDS)}")
    npz, arrays = SPLIT_PINS[fold]
    return {"split_npz_sha256": npz, "split_arrays_sha256": arrays}


def parse_seed_path(text: str) -> tuple[int, Path]:
    seed_text, sep, path_text = str(text).partition("=")
    if not sep or not path_text:
        raise ValueError(f"expected SEED=PATH, got {text!r}")
    try:
        seed = int(seed_text)
    except ValueError as exc:
        raise ValueError(f"seed is not an integer: {seed_text!r}") from exc
    if seed not in SEEDS:
        raise ValueError(f"seed {seed} outside {SEEDS}")
    return seed, Path(path_text)


def seed_path_map(values, flag: str) -> dict:
    """Exactly one entry per registered seed; duplicates and omissions fail closed."""
    mapping: dict = {}
    for value in values or ():
        seed, path = parse_seed_path(value)
        if seed in mapping:
            raise ValueError(f"{flag}: duplicate seed {seed}")
        mapping[seed] = path
    if set(mapping) != set(SEEDS):
        raise ValueError(f"{flag}: need exactly seeds {SEEDS}, got {sorted(mapping)}")
    return mapping


def expected_tasks(g1_counts, extra_drugs: str = CASE_JOINT_DRUG):
    """(tasks, pass_tasks) in ft03's own order: sorted PASS cells + sorted extras.

    Mirrors ``ft_03_multitask_ordinal.load_g1_tasks`` + ``load_case_tasks`` order
    without importing pandas, so the 19-head gate is testable in the light CI env.
    """
    rows = read_rows(g1_counts)
    if not rows or not {"species", "drug", "verdict"} <= set(rows[0]):
        raise ValueError(f"{g1_counts}: missing species/drug/verdict columns")
    pass_tasks = sorted({(r["species"], r["drug"]) for r in rows
                         if r["verdict"] in G1_PASS_VERDICTS})
    wanted = {d.strip() for d in str(extra_drugs).split(",") if d.strip()}
    extras = sorted({(r["species"], r["drug"]) for r in rows if r["drug"] in wanted})
    known = set(pass_tasks)
    tasks = pass_tasks + [t for t in extras if t not in known]
    if len(pass_tasks) != N_PASS_TASKS:
        raise ValueError(f"expected {N_PASS_TASKS} G1 PASS cells, got {len(pass_tasks)}")
    if len(tasks) != N_TASKS:
        raise ValueError(f"expected {N_TASKS} heads ({N_PASS_TASKS} PASS + "
                         f"{N_CASE_TASKS} CASE_ONLY), got {len(tasks)}: {tasks}")
    if len(tasks) - len(pass_tasks) != N_CASE_TASKS:
        raise ValueError(f"expected exactly {N_CASE_TASKS} appended CASE_ONLY heads, got "
                         f"{len(tasks) - len(pass_tasks)}")
    if not any(d == CASE_JOINT_DRUG for _, d in tasks):
        raise ValueError(f"{CASE_JOINT_DRUG} head missing: the RQ5 joint table is not produced")
    if not any(t == ("Klebsiella pneumoniae", CASE_JOINT_MEM) for t in tasks):
        raise ValueError("meropenem head missing: the RQ5 joint table is skipped")
    return tasks, pass_tasks


def task_pairs(value) -> list:
    return [(str(a), str(b)) for a, b in value]


def task_list_matches(value, tasks) -> bool:
    try:
        return task_pairs(value) == task_pairs(tasks)
    except (TypeError, ValueError):
        return False


# ---------------------------------------------------------------------------
# Run-artifact audits (seed level)
# ---------------------------------------------------------------------------


def metrics_by_cell(rows, fold: str, seed: int, model: str, mode: str, tasks,
                    pass_tasks) -> dict:
    """One seed's metrics csv -> {(species, drug): row}; 19 exact tasks or fail."""
    if len(rows) != N_TASKS:
        raise ValueError(f"seed {seed}: {len(rows)} metric rows != {N_TASKS} heads")
    tasks = task_pairs(tasks)
    pass_set = set(task_pairs(pass_tasks))
    by_cell: dict = {}
    for row in rows:
        cell = (str(row.get("species")), canonical_drug(row.get("drug")))
        if cell in by_cell:
            raise ValueError(f"seed {seed}: duplicate metric row for {cell_label(cell)}")
        by_cell[cell] = row
        for key, want in (("outer_fold", fold), ("seed", str(seed)), ("model", model),
                          ("mode", mode)):
            if str(row.get(key)) != want:
                raise ValueError(f"seed {seed}: metrics {key}={row.get(key)!r} != {want!r} "
                                 f"for {cell_label(cell)}")
        if cell not in set(tasks):
            raise ValueError(f"seed {seed}: metrics cell {cell_label(cell)} is not one of "
                             f"the {N_TASKS} registered heads")
        status = str(row.get("status"))
        if status not in STATUSES:
            raise ValueError(f"seed {seed}: unknown status {status!r} for {cell_label(cell)}")
        kind = "PASS" if cell in pass_set else "CASE_ONLY"
        if str(row.get("cell_kind")) != kind:
            raise ValueError(f"seed {seed}: cell_kind={row.get('cell_kind')!r} for "
                             f"{cell_label(cell)} (expected {kind})")
        for key in ("n_train", "n_valid", "n_test", "best_epoch", "n_skipped_no_allele"):
            int(row[key])  # raises on a missing/non-integer count
        if status == "OK":
            value = float(row["test_auroc"])
            if not math.isfinite(value) or not 0.0 <= value <= 1.0:
                raise ValueError(f"seed {seed}: test_auroc outside [0, 1] for "
                                 f"{cell_label(cell)}")
            if int(row["n_test"]) < 1:
                raise ValueError(f"seed {seed}: OK cell {cell_label(cell)} has n_test<1")
        else:
            text = str(row.get("test_auroc", "")).strip()
            if text and text.lower() not in ("nan", "none"):
                raise ValueError(f"seed {seed}: unevaluable cell {cell_label(cell)} "
                                 f"carries test_auroc={text!r}")
    missing = sorted(set(tasks) - set(by_cell))
    if missing:
        raise ValueError(f"seed {seed}: metrics missing heads {missing}")
    return by_cell


def assert_one_net(by_cell, seed: int) -> dict:
    """All 19 rows must describe the same trained net (one checkpoint per seed)."""
    first = next(iter(by_cell.values()))
    for key in ("best_epoch", "best_valid_score", "valid_metric", "n_skipped_no_allele"):
        values = {str(row.get(key)) for row in by_cell.values()}
        if len(values) != 1:
            raise ValueError(f"seed {seed}: {key} differs across heads {sorted(values)}: "
                             "one seed is one multitask net")
    best_epoch = int(first["best_epoch"])
    if not 0 <= best_epoch < 10_000:
        raise ValueError(f"seed {seed}: best_epoch {best_epoch} out of range")
    metric = str(first["valid_metric"])
    if metric not in ("mean_cell_auroc", "neg_valid_bce"):
        raise ValueError(f"seed {seed}: unsupported valid_metric {metric!r}")
    return {"best_epoch": best_epoch,
            "best_valid_score": float(first["best_valid_score"]),
            "valid_metric": metric,
            "n_skipped_no_allele": int(first["n_skipped_no_allele"])}


def preds_by_cell(rows, fold: str, seed: int) -> dict:
    """Long preds csv -> {(species, drug): [row, ...]}, identity-checked."""
    if not rows:
        raise ValueError(f"seed {seed}: empty prediction table")
    required = {"outer_fold", "seed", "species", "drug", "genome_id", "group_id",
                "carries_excluded_allele", "y_true", "y_prob"}
    missing = required - set(rows[0])
    if missing:
        raise ValueError(f"seed {seed}: preds missing columns {sorted(missing)}")
    by_cell: dict = {}
    seen: set = set()
    for row in rows:
        if str(row["outer_fold"]) != fold or str(row["seed"]) != str(seed):
            raise ValueError(f"seed {seed}: preds row seed/fold mismatch")
        cell = (str(row["species"]), canonical_drug(row["drug"]))
        genome = str(row["genome_id"])
        if (cell, genome) in seen:
            raise ValueError(f"seed {seed}: duplicate preds row for {cell_label(cell)}/"
                             f"{genome}")
        seen.add((cell, genome))
        label = str(row["y_true"]).strip()
        if label not in ("0", "1"):
            raise ValueError(f"seed {seed}: y_true={label!r} for {genome}")
        value = float(row["y_prob"])
        if not math.isfinite(value) or not 0.0 <= value <= 1.0:
            raise ValueError(f"seed {seed}: probability outside [0, 1] for {genome}")
        if str(row["carries_excluded_allele"]).strip().lower() not in ("true", "false", "0", "1"):
            raise ValueError(f"seed {seed}: bad carries_excluded_allele for {genome}")
        by_cell.setdefault(cell, []).append(row)
    return by_cell


def check_preds_against_metrics(preds, metrics, seed: int) -> list:
    """Reproduce evaluable AUROC and retain/count observed single-class predictions."""
    checks = []
    for cell, mrow in sorted(metrics.items()):
        status = str(mrow["status"])
        rows = preds.get(cell, [])
        n_test = int(mrow["n_test"])
        tag = f"s{seed}_{cell_slug(*cell)}"
        if status == "OK":
            checks.append(check(f"{tag}_preds_present", bool(rows), len(rows)))
            if not rows:
                continue
            checks.append(check(f"{tag}_preds_count", len(rows) == n_test,
                                [len(rows), n_test]))
            y = [int(r["y_true"]) for r in rows]
            if len(set(y)) != 2:
                checks.append(check(f"{tag}_preds_two_classes", False, sorted(set(y))))
                continue
            got = auc(y, [float(r["y_prob"]) for r in rows])
            checks.append(check(f"{tag}_auroc_recomputed",
                                close(got, float(mrow["test_auroc"]), AUROC_TOL),
                                [got, float(mrow["test_auroc"])]))
        elif status == "SINGLE_CLASS_TEST":
            checks.append(check(f"{tag}_preds_count", len(rows) == n_test,
                                [len(rows), n_test]))
            labels = sorted({int(r["y_true"]) for r in rows})
            checks.append(check(f"{tag}_preds_at_most_one_class", len(labels) <= 1, labels))
        else:
            checks.append(check(f"{tag}_unevaluable_without_preds", not rows,
                                [status, len(rows)]))
    extra = sorted(set(preds) - set(metrics))
    checks.append(check(f"s{seed}_preds_cells_registered", not extra,
                        [cell_label(c) for c in extra]))
    return checks


def check_labels(preds, labels) -> list:
    """Every predicted y_true equals the repaired label of that (genome, cell)."""
    wanted = {(str(r.genome_id), str(r.species), canonical_drug(r.drug)):
              1 if str(r.sir) == "R" else 0
              for r in labels.itertuples(index=False)}
    mismatched, missing = [], []
    for cell, rows in preds.items():
        for row in rows:
            key = (str(row["genome_id"]), cell[0], canonical_drug(cell[1]))
            if key not in wanted:
                missing.append(key)
            elif int(row["y_true"]) != wanted[key]:
                mismatched.append((key, int(row["y_true"]), wanted[key]))
    problems = []
    if mismatched:
        problems.append(f"y_true mismatches: {mismatched[:5]} ({len(mismatched)} total)")
    if missing:
        problems.append(f"predicted genomes absent from labels: {missing[:5]} "
                        f"({len(missing)} total)")
    return problems


def check_material_n_test(metrics, per_task_n_test, tasks, seed: int) -> list:
    """Per-task metric n_test must equal the rebuilt material's observed test count."""
    checks = []
    for j, cell in enumerate(task_pairs(tasks)):
        row = metrics.get(cell)
        if row is None:
            continue
        got, want = int(row["n_test"]), int(per_task_n_test[j])
        checks.append(check(f"s{seed}_{cell_slug(*cell)}_metrics_vs_material_n_test",
                            got == want, [got, want]))
    return checks


def verify_provenance(prov: dict, fold: str, seed: int, tasks, model: str,
                      mode: str) -> list:
    """Provenance pins of one seed run; missing keys fail closed."""
    checks = [check("provenance_keys", all(k in prov for k in PROVENANCE_KEYS),
                    [k for k in PROVENANCE_KEYS if k not in prov])]
    pins = {"labels_sha256": PINS["labels_sha256"],
            "split_arrays_sha256": fold_pin(fold)["split_arrays_sha256"],
            "outer_fold": fold, "model": model, "mode": mode}
    checks += [check(f"provenance_{key}", str(prov.get(key)) == str(want), prov.get(key))
               for key, want in pins.items()]
    checks.append(check("provenance_single_seed",
                        [int(s) for s in prov.get("seeds", [])] == [seed],
                        prov.get("seeds")))
    checks.append(check("provenance_n_tasks", int(prov.get("n_tasks", -1)) == N_TASKS,
                        prov.get("n_tasks")))
    checks.append(check("provenance_n_pass_tasks",
                        int(prov.get("n_pass_tasks", -1)) == N_PASS_TASKS,
                        prov.get("n_pass_tasks")))
    checks.append(check("provenance_task_list", task_list_matches(prov.get("tasks"), tasks),
                        prov.get("tasks")))
    extras = {str(d) for d in prov.get("extra_drugs", [])}
    checks.append(check("provenance_extra_drugs", CASE_JOINT_DRUG in extras, sorted(extras)))
    exclusion = prov.get("exclusion") or {}
    checks.append(check("provenance_exclusion_enabled", bool(exclusion.get("enabled")),
                        exclusion.get("enabled")))
    checks.append(check("provenance_exclusion_sha",
                        str(exclusion.get("sha256")) == PINS["exclusion_sha256"],
                        exclusion.get("sha256")))
    audit = prov.get("exact_sequence_audit") or {}
    statuses = {str(v.get("status")) for v in audit.values() if isinstance(v, dict)}
    checks.append(check("provenance_exact_sequence_clean",
                        bool(statuses) and statuses == {EXACT_CLEAN}, sorted(statuses)))
    checks.append(check("provenance_gates_not_claimed",
                        (str(prov.get("g2")), str(prov.get("g4")))
                        == ("NOT_EVALUATED", "NOT_EVALUATED"),
                        [prov.get("g2"), prov.get("g4")]))
    checks.append(check("provenance_eval_scope",
                        str(prov.get("eval_allele_scope")) in ("intact", "stripped", "n/a"),
                        prov.get("eval_allele_scope")))
    return checks


def verify_meta(meta: dict, payload_meta: dict, prof: dict, prov: dict, seed: int,
                fold: str, tasks, model: str, mode: str) -> list:
    """checkpoint meta.json vs embedded meta, the metrics and the provenance."""
    checks = [check("meta_keys", all(k in meta for k in META_KEYS),
                    [k for k in META_KEYS if k not in meta])]
    checks.append(check("meta_equals_payload_meta", meta == (payload_meta or {}),
                        "meta.json must be identical to the embedded meta"))
    pins = {"seed": seed, "outer_fold": fold, "model": model, "mode": mode,
            "labels_sha256": PINS["labels_sha256"],
            "split_arrays_sha256": fold_pin(fold)["split_arrays_sha256"]}
    checks += [check(f"meta_{key}", str(meta.get(key)) == str(want), meta.get(key))
               for key, want in pins.items()]
    checks.append(check("meta_task_list", task_list_matches(meta.get("tasks"), tasks),
                        meta.get("tasks")))
    checks.append(check("meta_best_epoch", int(meta.get("best_epoch", -1))
                        == prof["best_epoch"], [meta.get("best_epoch"),
                                                prof["best_epoch"]]))
    checks.append(check("meta_best_valid_score",
                        close(float(meta.get("best_valid_score", math.nan)),
                              prof["best_valid_score"]),
                        [meta.get("best_valid_score"), prof["best_valid_score"]]))
    checks.append(check("meta_valid_metric",
                        str(meta.get("valid_metric")) == prof["valid_metric"],
                        [meta.get("valid_metric"), prof["valid_metric"]]))
    checks.append(check("meta_skipped_no_allele",
                        int(meta.get("n_skipped_no_allele", -1))
                        == prof["n_skipped_no_allele"],
                        [meta.get("n_skipped_no_allele"), prof["n_skipped_no_allele"]]))
    checks.append(check("meta_exclusion_matches_provenance",
                        (meta.get("exclusion") or {}).get("sha256")
                        == (prov.get("exclusion") or {}).get("sha256"),
                        [(meta.get("exclusion") or {}).get("sha256"),
                         (prov.get("exclusion") or {}).get("sha256")]))
    checks.append(check("meta_exclude_eval_matches_provenance",
                        bool(meta.get("exclude_eval")) == bool(prov.get("exclude_eval")),
                        [meta.get("exclude_eval"), prov.get("exclude_eval")]))
    for key in ("n_train_genomes", "n_valid_genomes", "n_test_genomes"):
        checks.append(check(f"meta_{key}", int(meta.get(key, -1)) >= 1, meta.get(key)))
    return checks


# ---------------------------------------------------------------------------
# Checkpoint payload
# ---------------------------------------------------------------------------


def head_layout(hidden: int, n_tasks: int = N_TASKS) -> dict:
    """Expected ``heads`` sub-state names/shapes of the ft03 head module."""
    layout = {}
    for task in range(n_tasks):
        layout[f"{task}.0.weight"] = (hidden, hidden)
        layout[f"{task}.0.bias"] = (hidden,)
        layout[f"{task}.4.weight"] = (1, hidden)
        layout[f"{task}.4.bias"] = (1,)
    return layout


def state_shapes(state) -> dict:
    """{name: shape tuple} of a state dict (tensors, or shape tuples in tests)."""
    return {str(name): tuple(int(d) for d in getattr(value, "shape", value))
            for name, value in state.items()}


def verify_checkpoint_layout(keys, head_shapes: dict, net_shapes, mode: str, model: str,
                             n_tasks: int = N_TASKS) -> dict:
    """Complete-checkpoint contract of one seed.

    Exactly one payload branch exists; a ``full``-mode checkpoint must carry the
    finetuned backbone (heads-only full-FT is incomplete and is refused), the 19
    head groups must match the pinned architecture, and the hidden width must be
    the declared ESMC model's.
    """
    keys = set(keys)
    has_net, has_heads = "net" in keys, "heads" in keys
    if has_net == has_heads:
        raise ValueError("checkpoint must contain exactly one of 'net' or 'heads'")
    if mode not in MODES:
        raise ValueError(f"unknown training mode {mode!r}")
    if has_heads and mode != "frozen-head":
        raise ValueError("full-finetuned run stored a heads-only checkpoint: the trained "
                         "backbone is missing; a complete full-FT model cannot be "
                         "recovered and pretrained weights must never substitute for it")
    expected_hidden = MODEL_HIDDEN[model]
    layout = head_layout(expected_hidden, n_tasks)
    observed = dict(head_shapes or {})
    missing = sorted(set(layout) - set(observed))
    extra = sorted(set(observed) - set(layout))
    if missing or extra:
        raise ValueError(f"head state mismatch: missing={missing[:6]} extra={extra[:6]} "
                         f"({len(missing)} missing / {len(extra)} extra)")
    wrong = {name: (observed[name], layout[name]) for name in layout
             if observed[name] != layout[name]}
    if wrong:
        raise ValueError(f"head shapes differ from the pinned architecture: "
                         f"{list(wrong.items())[:4]}")
    detail = {"branch": "net" if has_net else "heads", "n_heads": n_tasks,
              "hidden": expected_hidden,
              "head_params": int(sum(math.prod(shape) for shape in layout.values()))}
    if has_net:
        if net_shapes is None:
            raise ValueError("net branch declared without a state dict")
        backbone = {k: v for k, v in net_shapes.items() if k.startswith("backbone.")}
        if len(backbone) < MIN_BACKBONE_KEYS:
            raise ValueError(f"net payload holds only {len(backbone)} backbone tensors "
                             f"(< {MIN_BACKBONE_KEYS}): the finetuned backbone is incomplete")
        net_heads = {k.split("heads.", 1)[1]: v for k, v in net_shapes.items()
                     if k.startswith("heads.")}
        if net_heads != layout:
            raise ValueError("net payload head tensors differ from the pinned architecture")
        detail.update(n_backbone_tensors=len(backbone),
                      backbone_params=int(sum(math.prod(v) for v in backbone.values())),
                      net_params=int(sum(math.prod(v) for v in net_shapes.values())))
    return detail


# ---------------------------------------------------------------------------
# Prediction comparison (repeat gate and drift audit share this routine)
# ---------------------------------------------------------------------------


def compare_prediction_rows(reference, candidate, atol: float = ATOL) -> dict:
    """Per-cell row-aligned probability comparison with identity guards."""
    ref = {(str(r["species"]), str(r["drug"]), str(r["genome_id"])): r for r in reference}
    cand = {(str(r["species"]), str(r["drug"]), str(r["genome_id"])): r for r in candidate}
    if len(ref) != len(reference) or len(cand) != len(candidate):
        raise ValueError("duplicate (species, drug, genome_id) rows in a prediction table")
    if set(ref) != set(cand):
        missing = sorted(set(ref) - set(cand))[:5]
        unexpected = sorted(set(cand) - set(ref))[:5]
        raise ValueError(f"prediction key sets differ: missing={missing} "
                         f"unexpected={unexpected} "
                         f"({len(set(ref) - set(cand))} / {len(set(cand) - set(ref))})")
    max_abs = 0.0
    above = 0
    flips = 0
    per_cell: dict = {}
    for key in sorted(ref):
        left, right = ref[key], cand[key]
        if int(left["y_true"]) != int(right["y_true"]):
            raise ValueError(f"label differs at {key}: {left['y_true']} vs {right['y_true']}")
        p, q = float(left["y_prob"]), float(right["y_prob"])
        for value in (p, q):
            if not math.isfinite(value) or not 0.0 <= value <= 1.0:
                raise ValueError(f"probability not finite or outside [0, 1] at {key}")
        delta = abs(p - q)
        max_abs = max(max_abs, delta)
        above += delta > atol
        flip = (p >= 0.5) != (q >= 0.5)
        flips += flip
        value = per_cell.setdefault(key[:2], {"rows": 0, "max_abs": 0.0, "flips": 0,
                                              "y": [], "ref": [], "cand": []})
        value["rows"] += 1
        value["max_abs"] = max(value["max_abs"], delta)
        value["flips"] += flip
        value["y"].append(int(left["y_true"]))
        value["ref"].append(p)
        value["cand"].append(q)
    cells = {}
    for cell, value in sorted(per_cell.items()):
        cells[cell_label(cell)] = {
            "rows": value["rows"], "max_abs": value["max_abs"], "flips": value["flips"],
            "reference_auroc": auc(value["y"], value["ref"]),
            "candidate_auroc": auc(value["y"], value["cand"]),
        }
    return {"n": len(ref), "max_abs": max_abs, "atol": atol, "rtol": RTOL,
            "above_atol": above, "threshold_05_flips": flips, "cells": cells,
            "passed": max_abs <= atol}


def rows_digest(rows) -> str:
    payload = json.dumps(rows, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


# ---------------------------------------------------------------------------
# ft03 plumbing (data/model functions only; training entry points are fenced)
# ---------------------------------------------------------------------------


def load_script(path, name: str):
    spec = importlib.util.spec_from_file_location(name, Path(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_ft03(path, forbid_training: bool = False):
    module = load_script(path, "ft03_reload_target")

    def _forbidden(name):
        def _raise(*_args, **_kwargs):
            raise RuntimeError(f"{name}() must not be called by the ft03 reload path")
        _raise.__name__ = name
        return _raise

    if forbid_training:
        for name in FORBIDDEN_TRAINING_HOOKS:
            if not hasattr(module, name):
                raise RuntimeError(f"ft_03 has no {name}() to fence")
            setattr(module, name, _forbidden(name))
    return module


def reload_argv(args, seed: int, model: str, mode: str) -> list:
    """The training argv of this run, rebuilt from the recorded settings."""
    argv = [
        "--labels", str(args.labels),
        "--splits-dir", str(args.splits_dir),
        "--allele-fasta", str(args.allele_fasta),
        "--variants", str(args.variants),
        "--g1-counts", str(args.g1_counts),
        "--exclude-alleles", str(args.exclusion),
        "--extra-drugs", CASE_JOINT_DRUG,
        "--outer-fold", args.fold,
        "--model", model,
        "--seeds", str(seed),
        "--batch-size", str(BATCH_SIZE),
        "--max-length", str(MAX_LENGTH),
        "--device", args.device,
    ]
    argv.append("--full-finetune" if mode == "full" else "--frozen-head-only")
    if getattr(args, "exclude_eval", False):
        argv.append("--exclude-eval")
    if getattr(args, "no_exclusion", False):
        argv.append("--no-exclusion")
    return argv


def resolve_settings(ft03, args, seed: int, model: str, mode: str):
    """ft03 settings namespace + the validated 19-task list (no training run)."""
    settings = ft03.build_parser().parse_args(reload_argv(args, seed, model, mode))
    mode_now = ft03.resolve_mode(settings)
    if mode_now != mode:
        raise ValueError(f"mode resolves to {mode_now!r}, expected {mode!r}")
    tasks = ft03.validate_args(settings, mode_now)
    if len(tasks) != N_TASKS:
        raise ValueError(f"ft03 resolved {len(tasks)} tasks != {N_TASKS}")
    return settings, tasks


def build_material(ft03, settings, tasks):
    """Rebuild the test material through ft03's own frozen-input functions."""
    s16 = ft03.kmer16()
    labels, _ = s16.split_module().load_labels(settings.labels)
    label_sha = s16.sha256_file(settings.labels)
    split, contract = s16.verified_split(
        Path(settings.splits_dir) / f"{settings.outer_fold}.npz", labels, label_sha)
    group_ids = split["group_ids"]
    excl_path, source = ft03.resolve_exclusion_path(settings.exclude_alleles,
                                                   settings.no_exclusion)
    excluded, excl_stats = ft03.load_exclusion_alleles(excl_path)
    index_tr, allele_stats = ft03.load_allele_index(settings.variants, settings.allele_fasta,
                                                    excluded)
    if excluded and not settings.exclude_eval:
        index_te, _ = ft03.load_allele_index(settings.variants, settings.allele_fasta)
        evalscope = "intact"
    else:
        index_te = index_tr
        evalscope = "stripped" if excluded else "n/a"
    carriers = (ft03.exclusion_carrier_genomes(settings.variants, settings.allele_fasta,
                                               excluded) if excluded else set())
    samples, skipped = ft03.build_multitask_samples(
        labels, split["test_idx"], group_ids, tasks, index_te)
    if not samples:
        raise ValueError("no test genome carries a usable allele sequence")
    per_task = [0] * len(tasks)
    rows = []
    for sample in samples:
        mask = [int(float(v) > 0) for v in sample["mask"]]
        for j, flag in enumerate(mask):
            per_task[j] += flag
        rows.append({
            "genome_id": str(sample["genome_id"]),
            "group_id": str(sample["group_id"]),
            "y": [int(v) for v in sample["y"]],
            "mask": mask,
            "carries_excluded_allele": str(sample["genome_id"]) in carriers,
            "sequences_sha256": [hashlib.sha256(seq.encode()).hexdigest()
                                 for seq in sample["seqs"]],
        })
    rows.sort(key=lambda r: r["genome_id"])
    info = {
        "n_test_genomes": len(samples),
        "n_skipped_no_allele_test": int(skipped),
        "n_split_test_raw": int(len(split["test_idx"])),
        "n_split_train_raw": int(len(split["train_idx"])),
        "per_task_n_test": per_task,
        "arrays_sha256": contract.get("arrays_sha256"),
        "group_key": contract.get("group_key"),
        "split_status": str(contract.get("status", "")),
        "exact_sequence_audit": dict(s16.EXACT_SEQUENCE_RUNTIME_AUDIT),
        "eval_allele_scope": evalscope,
        "exclusion_source": source,
        "exclusion_stats": excl_stats,
        "allele_stats": allele_stats,
        "n_carrier_genomes": len(carriers),
        "rows_sha256": rows_digest(rows),
    }
    return {"samples": samples, "rows": rows, "info": info}


def deterministic_forward(ft03, net):
    """Matmul genome pooling: identical math, no CUDA ``index_add_`` atomics.

    ``torch.Tensor.index_add_`` has no deterministic CUDA implementation and
    raises under ``use_deterministic_algorithms(True)``, so the reload path sums
    each genome's allele rows through a one-hot matmul in a fixed order instead of
    editing the pinned training script.
    """
    torch, _ = ft03._load_torch()

    def forward(input_ids, attention_mask, counts):
        out = net.backbone(input_ids=input_ids, attention_mask=attention_mask)
        h = out.last_hidden_state
        m = attention_mask.unsqueeze(-1).to(h.dtype)
        allele = (h * m).sum(dim=1) / m.sum(dim=1).clamp(min=1.0)
        n = int(allele.shape[0])
        weights = torch.zeros((len(counts), n), dtype=allele.dtype, device=allele.device)
        idx = torch.repeat_interleave(
            torch.arange(len(counts), device=allele.device),
            torch.as_tensor(list(counts), device=allele.device),
        )
        # Rows are genomes; columns are the flattened allele sequences.
        weights[idx, torch.arange(n, device=allele.device)] = 1.0
        genome = weights @ allele
        genome = genome / torch.as_tensor(list(counts), dtype=genome.dtype,
                                          device=genome.device).unsqueeze(1)
        return torch.cat([head(genome.float()) for head in net.heads], dim=1)

    return forward


def require_deterministic_env(env) -> list:
    return [check("env_cublas_workspace", env.get("CUBLAS_WORKSPACE_CONFIG") == WORKSPACE,
                  env.get("CUBLAS_WORKSPACE_CONFIG"))]


def digest_state(state) -> str:
    """Order-independent digest of a state dict (bf16-safe byte view)."""
    h = hashlib.sha256()
    for name in sorted(state):
        tensor = state[name]
        h.update(str(name).encode())
        h.update(str(tuple(getattr(tensor, "shape", ()))).encode())
        h.update(str(getattr(tensor, "dtype", "")).encode())
        flat = tensor.detach().cpu().contiguous()
        try:
            payload = flat.numpy().tobytes()
        except TypeError:  # bf16/fp8 have no numpy view; use an exact fp32 view
            payload = flat.float().numpy().tobytes()
        h.update(payload)
    return h.hexdigest()


def describe_checkpoint(path) -> dict:
    import importlib
    torch = importlib.import_module("torch")
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"checkpoint missing: {path}")
    payload = torch.load(path, map_location="cpu", weights_only=True)
    head_shapes, net_shapes, head_state = None, None, None
    if "heads" in payload:
        head_shapes = state_shapes(payload["heads"])
        head_state = payload["heads"]
    if "net" in payload:
        net_shapes = state_shapes(payload["net"])
        head_state = {k.split("heads.", 1)[1]: v for k, v in payload["net"].items()
                      if k.startswith("heads.")}
        head_shapes = state_shapes(head_state)
    return {"keys": sorted(payload), "mode": payload.get("mode"),
            "size_bytes": path.stat().st_size, "head_shapes": head_shapes,
            "net_shapes": net_shapes,
            "head_state_digest": digest_state(head_state or {}),
            "sha256": sha(path), "meta": payload.get("meta")}


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--fold", default="random", choices=list(FOLDS))
    p.add_argument("--labels", type=Path,
                   default=REPO / "results/date_sequence_repair_20261109_v2/"
                                   "labels_genome_drug.csv")
    p.add_argument("--splits-dir", type=Path,
                   default=REPO / "results/date_sequence_repair_20261109_v2/splits/splits")
    p.add_argument("--variants", type=Path,
                   default=REPO / "data/processed/amrfinder_variants.csv")
    p.add_argument("--allele-fasta", type=Path,
                   default=REPO / "data/processed/allele_seqs.fa")
    p.add_argument("--g1-counts", type=Path,
                   default=REPO / "data/processed/audit_v3/g1_counts_with_clones.csv")
    p.add_argument("--exclusion", type=Path,
                   default=REPO / "data/processed/study_b_d179y_exclusion.csv")
    p.add_argument("--no-exclusion", action="store_true",
                   help="the run used --no-exclusion (recorded, never assumed)")
    p.add_argument("--exclude-eval", action="store_true",
                   help="the run stripped excluded alleles on the test side too")
    p.add_argument("--seed-artifacts", action="append", default=[], metavar="SEED=DIR")
    p.add_argument("--checkpoint", action="append", default=[], metavar="SEED=PATH")
    p.add_argument("--meta", action="append", default=[], metavar="SEED=PATH",
                   help="meta.json beside the checkpoint; default <checkpoint>/../meta.json")
    p.add_argument("--log", action="append", default=[], metavar="SEED=PATH",
                   help="optional training log; absence is recorded, never assumed OK")
    p.add_argument("--model", default="esmc-300m", choices=list(MODELS))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--ft03", type=Path,
                   default=REPO / "scripts/ft_03_multitask_ordinal.py")
    p.add_argument("--device", default="cuda")
    p.add_argument("--seed", type=int, default=None, help="reload worker seed")
    p.add_argument("--audit-only", action="store_true",
                   help="audit the original artifacts and the checkpoint only")
    p.add_argument("--repeat", choices=("a", "b"), default=None)
    p.add_argument("--skip-gpu-check", action="store_true",
                   help="do not refuse on a busy GPU (recorded in state.json)")
    return p


def prepare_out(path: Path) -> Path:
    path = Path(path)
    if path.exists():
        if not path.is_dir():
            raise ValueError(f"output path exists and is not a directory: {path}")
        if any(path.iterdir()):
            raise ValueError(f"refusing to overwrite a non-empty output directory: {path}")
    path.mkdir(parents=True, exist_ok=True)
    return path


def input_shas(args) -> dict:
    return {"labels": sha(args.labels),
            f"splits_{args.fold}_npz": sha(Path(args.splits_dir) / f"{args.fold}.npz"),
            "g1_counts": sha(args.g1_counts),
            "variants": sha(args.variants),
            "allele_fasta": sha(args.allele_fasta),
            "exclusion": sha(args.exclusion),
            "ft03_script": sha(args.ft03),
            "acceptance_script": sha(Path(__file__))}


def verify_pins(args) -> list:
    pins = {"labels": (args.labels, PINS["labels_sha256"]),
            "splits": (Path(args.splits_dir) / f"{args.fold}.npz",
                       fold_pin(args.fold)["split_npz_sha256"]),
            "g1_counts": (args.g1_counts, PINS["g1_counts_sha256"]),
            "variants": (args.variants, PINS["variants_sha256"]),
            "allele_fasta": (args.allele_fasta, PINS["allele_fasta_sha256"]),
            "exclusion": (args.exclusion, PINS["exclusion_sha256"])}
    checks = []
    for name, (path, want) in pins.items():
        got = sha(path) if Path(path).is_file() else None
        checks.append(check(f"pin_{name}", got == want, got))
    return checks


def run_audit(args, tasks, pass_tasks, seeds_dir, ckpt_dir, meta_dir, log_map,
              material) -> dict:
    """Audit every seed's artifacts; returns the evidence bundle (written by caller)."""
    checks = verify_pins(args)
    m16 = load_script(REPO / "scripts/16_kmer_baseline.py", "amr_16_ft03_accept")
    labels, _ = m16.split_module().load_labels(args.labels)
    per_seed = {}
    for seed in SEEDS:
        folder = Path(seeds_dir[seed])
        names = (f"preds_{args.fold}.csv", f"metrics_{args.fold}.csv",
                 f"provenance_{args.fold}.json")
        missing = [n for n in names if not (folder / n).is_file()]
        checks.append(check(f"s{seed}_artifacts_present", not missing, missing))
        ckpt, meta_path = Path(ckpt_dir[seed]), Path(meta_dir[seed])
        missing_ck = [str(p) for p in (ckpt, meta_path) if not p.is_file()]
        checks.append(check(f"s{seed}_checkpoint_present", not missing_ck, missing_ck))
        if missing or missing_ck:
            continue
        prov = json.loads((folder / names[2]).read_text())
        mode = str(prov.get("mode"))
        metrics = metrics_by_cell(read_rows(folder / names[1]), args.fold, seed,
                                  args.model, mode, tasks, pass_tasks)
        prof = assert_one_net(metrics, seed)
        preds = preds_by_cell(read_rows(folder / names[0]), args.fold, seed)
        seed_checks = [check(f"s{seed}_metrics_heads", len(metrics) == N_TASKS,
                             len(metrics))]
        seed_checks += check_preds_against_metrics(preds, metrics, seed)
        seed_checks += check_material_n_test(metrics, material["info"]["per_task_n_test"],
                                            tasks, seed)
        problems = check_labels(preds, labels)
        seed_checks.append(check(f"s{seed}_labels_agree", not problems, problems))
        seed_checks += verify_provenance(prov, args.fold, seed, tasks, args.model, mode)
        descriptor = None
        try:
            descriptor = describe_checkpoint(ckpt)
        except ImportError:
            seed_checks.append(check(f"s{seed}_torch_available", False,
                                     "torch is not importable on the driver"))
        except OSError as exc:
            seed_checks.append(check(f"s{seed}_checkpoint_readable", False, str(exc)))
        else:
            try:
                layout = verify_checkpoint_layout(descriptor["keys"],
                                                  descriptor["head_shapes"],
                                                  descriptor["net_shapes"], mode,
                                                  args.model)
            except ValueError as exc:
                seed_checks.append(check(f"s{seed}_checkpoint_layout", False, str(exc)))
            else:
                seed_checks.append(check(f"s{seed}_checkpoint_layout", True, layout))
            meta = json.loads(meta_path.read_text())
            seed_checks += verify_meta(meta, descriptor["meta"], prof, prov, seed,
                                      args.fold, tasks, args.model, mode)
            seed_checks.append(check(f"s{seed}_meta_n_test_genomes",
                                     int(meta.get("n_test_genomes", -1))
                                     == material["info"]["n_test_genomes"],
                                     [meta.get("n_test_genomes"),
                                      material["info"]["n_test_genomes"]]))
        if seed in log_map:
            log_path = Path(log_map[seed])
            text = log_path.read_text(errors="replace") if log_path.is_file() else ""
            seed_checks.append(check(
                f"s{seed}_log_completion",
                bool(text) and "[done]" in text and "Traceback" not in text,
                str(log_path)))
        per_seed[seed] = {
            "checks": seed_checks, "passed": all_ok(seed_checks),
            "failed": [c["name"] for c in seed_checks if not c["ok"]],
            "mode": mode, "profile": prof,
            "shas": {name: sha(folder / name) for name in names},
            "checkpoint_sha256": sha(ckpt), "meta_sha256": sha(meta_path),
            "head_state_digest": (descriptor or {}).get("head_state_digest"),
            "checkpoint": {k: v for k, v in (descriptor or {}).items()
                           if k in ("keys", "mode", "size_bytes", "head_shapes",
                                    "head_state_digest", "sha256")},
        }
        checks += seed_checks
    return {"checks": checks, "passed": all_ok(checks), "n_checks": len(checks),
            "failed": [c["name"] for c in checks if not c["ok"]],
            "seeds": {str(k): v for k, v in per_seed.items()}}


def post_run_checks(args, seed, folder, audit_seed, receipt_a, receipt_b,
                    material_sha) -> list:
    """Original artifacts untouched and both repeats share identity/environment."""
    names = (f"preds_{args.fold}.csv", f"metrics_{args.fold}.csv",
             f"provenance_{args.fold}.json")
    unchanged = [check(f"s{seed}_untouched_{name}", sha(folder / name) == audit_seed["shas"][name],
                       sha(folder / name)) for name in names]
    env_same = all(receipt_a["environment"].get(key) == receipt_b["environment"].get(key)
                   for key in ("torch", "cuda", "device", "cublas_workspace", "numpy",
                               "pandas"))
    return unchanged + [
        check(f"s{seed}_repeat_deterministic_algorithms",
              bool(receipt_a["deterministic"]) and bool(receipt_b["deterministic"])),
        check(f"s{seed}_repeat_environment_identical", env_same),
        check(f"s{seed}_repeat_head_digest_matches",
              receipt_a["head_state_digest"] == receipt_b["head_state_digest"]
              == audit_seed["head_state_digest"],
              [receipt_a["head_state_digest"], receipt_b["head_state_digest"]]),
        check(f"s{seed}_repeat_material_sha_matches",
              receipt_a["material_rows_sha256"] == receipt_b["material_rows_sha256"]
              == material_sha,
              receipt_a["material_rows_sha256"]),
        check(f"s{seed}_repeat_checkpoint_sha_matches",
              receipt_a["checkpoint_sha256"] == audit_seed["checkpoint_sha256"],
              receipt_a["checkpoint_sha256"]),
    ]


def run_driver(args) -> int:
    out = prepare_out(args.out)
    tasks, pass_tasks = expected_tasks(args.g1_counts)
    seeds_dir = seed_path_map(args.seed_artifacts, "--seed-artifacts")
    ckpt_dir = seed_path_map(args.checkpoint, "--checkpoint")
    meta_dir = (seed_path_map(args.meta, "--meta") if args.meta else
                {seed: Path(ckpt_dir[seed]).parent / "meta.json" for seed in SEEDS})
    log_map = seed_path_map(args.log, "--log") if args.log else {}
    write_json(out / "inputs.json", input_shas(args))
    write_json(out / "tasks.json", {"tasks": [list(t) for t in tasks],
                                    "pass_tasks": [list(t) for t in pass_tasks],
                                    "n_tasks": len(tasks), "n_pass_tasks": len(pass_tasks),
                                    "n_case_only": len(tasks) - len(pass_tasks)})

    ft03 = load_ft03(args.ft03, forbid_training=True)
    seeds_status = {}
    for seed in SEEDS:
        prov_path = Path(seeds_dir[seed]) / f"provenance_{args.fold}.json"
        if prov_path.is_file():
            seeds_status[seed] = str(json.loads(prov_path.read_text()).get("mode"))
    missing_modes = sorted(set(SEEDS) - set(seeds_status))
    modes = {v for v in seeds_status.values() if v in MODES}
    if missing_modes or len(modes) != 1:
        write_json(out / "state.json", {
            "status": "FAILED_RETAINED_ARTIFACTS_OR_MODE",
            "missing_provenance_seeds": missing_modes,
            "modes": {str(k): v for k, v in seeds_status.items()}})
        print(f"[mode] provenance missing for {missing_modes}; modes={seeds_status}",
              flush=True)
        return 2
    mode = next(iter(modes))
    settings, resolved = resolve_settings(ft03, args, SEEDS[0], args.model, mode)
    if task_pairs(resolved) != task_pairs(tasks):
        raise ValueError("ft03 task assembly differs from the registered 19-head list")
    material = build_material(ft03, settings, resolved)

    audit = run_audit(args, tasks, pass_tasks, seeds_dir, ckpt_dir, meta_dir, log_map,
                      material)
    write_json(out / "audit_original.json", audit)
    if not audit["passed"]:
        write_json(out / "state.json", {"status": "FAILED_RETAINED_ORIGINAL_AUDIT",
                                        "failed": audit["failed"]})
        print(f"[audit] FAILED ({len(audit['failed'])} checks); evidence retained", flush=True)
        return 2
    print(f"[audit] OK {audit['n_checks']} checks", flush=True)
    if args.audit_only:
        write_json(out / "state.json", {"status": "AUDIT_ONLY_OK",
                                        "n_checks": audit["n_checks"]})
        return 0

    contract = {
        "acceptance_script_sha256": sha(Path(__file__)),
        "ft03_script_sha256": sha(args.ft03),
        "inputs_sha256": input_shas(args),
        "fold": args.fold, "model": args.model, "mode": mode, "seeds": list(SEEDS),
        "tasks": [list(t) for t in tasks],
        "target": {"n_tasks": len(tasks), "n_pass_tasks": len(pass_tasks),
                   "split_npz_sha256": fold_pin(args.fold)["split_npz_sha256"],
                   "split_arrays_sha256": fold_pin(args.fold)["split_arrays_sha256"],
                   "labels_sha256": PINS["labels_sha256"],
                   "split_status": material["info"]["split_status"]},
        "atol": ATOL, "rtol": RTOL, "workspace": WORKSPACE,
        "batch_size": BATCH_SIZE, "max_length": MAX_LENGTH,
        "repeats": ["a", "b"],
        "material_rows_sha256": material["info"]["rows_sha256"],
        "material_info": material["info"],
        "checkpoints_sha256": {str(seed): audit["seeds"][str(seed)]["checkpoint_sha256"]
                              for seed in SEEDS},
        "checkpoint_head_digests": {str(seed): audit["seeds"][str(seed)]["head_state_digest"]
                                    for seed in SEEDS},
        "training_argv": reload_argv(args, SEEDS[0], args.model, mode),
        "pooling_impl": "deterministic one-hot matmul segment sum replaces "
                        "torch.index_add_ (no deterministic CUDA kernel); identical "
                        "mathematics, fixed summation order",
        "policy": "two independent reload processes per seed over the frozen test "
                  "material; ft03.fit/make_step_fn/save_checkpoint fenced; no fitting, "
                  "no weight writes; repeat gate atol 1e-6 rtol 0 and the "
                  "drift-vs-original audit are reported separately",
    }
    write_json(out / "contract.json", contract)
    write_json(out / "material.json", {"info": material["info"], "rows": material["rows"]})

    if not args.skip_gpu_check:
        try:
            apps = subprocess.check_output(
                ["nvidia-smi", "--query-compute-apps=pid", "--format=csv,noheader"],
                text=True).strip()
        except (FileNotFoundError, subprocess.CalledProcessError):
            apps = ""
        if apps:
            write_json(out / "state.json", {"status": "STOPPED_GPU_BUSY",
                                            "compute_apps": apps})
            print(f"[gpu] busy: {apps}", flush=True)
            return 3

    env = os.environ.copy()
    env["CUBLAS_WORKSPACE_CONFIG"] = WORKSPACE
    base_argv = [a for a in sys.argv[1:] if a not in ("--audit-only",)]
    for seed in SEEDS:
        for repeat in ("a", "b"):
            repeat_out = out / f"s{seed}" / f"repeat_{repeat}"
            repeat_out.mkdir(parents=True)
            write_json(out / "state.json", {"status": "RELOADING", "seed": seed,
                                            "repeat": repeat, "updated_unix": time.time()})
            cmd = [sys.executable, "-u", str(Path(__file__).resolve()), *base_argv,
                   "--out", str(out), "--seed", str(seed), "--repeat", repeat]
            with (repeat_out / "reload.log").open("xb") as log:
                code = subprocess.run(cmd, env=env, stdout=log,
                                      stderr=subprocess.STDOUT).returncode
            if code:
                write_json(out / "state.json", {"status": "FAILED_RETAINED_RELOAD",
                                                "seed": seed, "repeat": repeat,
                                                "returncode": code})
                print(f"[reload-s{seed}-{repeat}] rc={code}; evidence retained", flush=True)
                return 4
            print(f"[reload-s{seed}-{repeat}] OK", flush=True)

    accepted = {}
    for seed in SEEDS:
        folder = Path(seeds_dir[seed])
        first = read_rows(out / f"s{seed}" / "repeat_a" / "predictions.csv")
        second = read_rows(out / f"s{seed}" / "repeat_b" / "predictions.csv")
        try:
            repeated = compare_prediction_rows(first, second, ATOL)
            drift_a = compare_prediction_rows(
                read_rows(folder / f"preds_{args.fold}.csv"), first, ATOL)
            drift_b = compare_prediction_rows(
                read_rows(folder / f"preds_{args.fold}.csv"), second, ATOL)
        except ValueError as exc:
            write_json(out / "state.json", {"status": "FAILED_RETAINED_COMPARISON",
                                            "seed": seed, "error": str(exc)})
            print(f"[compare-s{seed}] FAILED: {exc}", flush=True)
            return 5
        receipt_a = json.loads((out / f"s{seed}" / "repeat_a" / "receipt.json").read_text())
        receipt_b = json.loads((out / f"s{seed}" / "repeat_b" / "receipt.json").read_text())
        extra = post_run_checks(args, seed, folder, audit["seeds"][str(seed)],
                                receipt_a, receipt_b, contract["material_rows_sha256"])
        passed = repeated["passed"] and all_ok(extra)
        accepted[str(seed)] = {
            "fold": args.fold, "seed": seed, "model": args.model, "mode": mode,
            "repeat_comparison": repeated, "repeat_passed": repeated["passed"],
            "drift_vs_original": {"repeat_a": drift_a, "repeat_b": drift_b},
            "drift_passed": drift_a["passed"] and drift_b["passed"],
            "post_run_checks": extra, "passed": passed,
            "predictions_sha256": {
                "repeat_a": sha(out / f"s{seed}" / "repeat_a" / "predictions.csv"),
                "repeat_b": sha(out / f"s{seed}" / "repeat_b" / "predictions.csv")},
        }
        write_json(out / f"s{seed}" / "acceptance.json", accepted[str(seed)])

    summary_ok = all(v["passed"] for v in accepted.values())
    per_seed = {
        str(seed): {
            "status": ACCEPTED if accepted[str(seed)]["passed"] else FAILED,
            "n_rows": accepted[str(seed)]["repeat_comparison"]["n"],
            "repeat_max_abs": accepted[str(seed)]["repeat_comparison"]["max_abs"],
            "drift_max_abs": max(
                accepted[str(seed)]["drift_vs_original"]["repeat_a"]["max_abs"],
                accepted[str(seed)]["drift_vs_original"]["repeat_b"]["max_abs"]),
            "deterministic_reload_verified":
                accepted[str(seed)]["repeat_comparison"]["passed"],
        }
        for seed in SEEDS
    }
    summary = {
        "status": ACCEPTED if summary_ok else FAILED,
        "fold": args.fold, "model": args.model, "mode": mode, "seeds": list(SEEDS),
        "n_tasks": len(tasks), "n_pass_tasks": len(pass_tasks),
        "seeds_status": per_seed,
        "repeat_max_abs": max(v["repeat_max_abs"] for v in per_seed.values()),
        "drift_max_abs": max(v["drift_max_abs"] for v in per_seed.values()),
        "atol": ATOL, "rtol": RTOL,
        "deterministic_reload_verified": all(
            v["deterministic_reload_verified"] for v in per_seed.values()),
        "scope": f"ft03 multitask {args.model} {mode}, {args.fold} fold, "
                 f"{len(tasks)} heads, seeds {list(SEEDS)}",
        "limitations": [
            "the repeat gate proves same-platform/same-environment reload determinism "
            "only, not cross-hardware or bit-level training replay",
            "drift against the original run is audited and reported, never required to "
            "be zero (the run's CUDA index_add_ pooling is not deterministic)",
            "the reload path pools genomes with a one-hot matmul because index_add_ has "
            "no deterministic CUDA kernel; float summation order differs by design",
            "no G2/G4 gate, no TOST and no RQ5 conclusion is drawn here; the three-seed "
            "statistics live in experiments/ft03_statistics.py",
        ],
    }
    write_json(out / "summary.json", summary)
    write_json(out / "state.json", {"status": summary["status"], "seeds": list(SEEDS),
                                    "processes": 2})
    print(f"[done] {summary['status']} repeat_max_abs={summary['repeat_max_abs']:.3g} "
          f"drift_max_abs={summary['drift_max_abs']:.3g}", flush=True)
    return 0 if summary_ok else 6


# ---------------------------------------------------------------------------
# Reload worker
# ---------------------------------------------------------------------------


def repeat_prediction_rows(fold, seed, tasks, samples, y, probabilities, mask, carriers):
    """Export observed rows; empty/single-class heads have no estimable AUROC."""
    n, width = len(samples), len(tasks)
    for matrix in (y, probabilities, mask):
        if len(matrix) != n or any(len(row) != width for row in matrix):
            raise ValueError("reload matrices differ from the sample/task dimensions")
    rows, per_task_auroc = [], {}
    for j, cell in enumerate(tasks):
        labels, scores = [], []
        for i, sample in enumerate(samples):
            if mask[i][j] not in (0, 1):
                raise ValueError("reload observation mask must be binary")
            if not mask[i][j]:
                continue
            label, prob = y[i][j], float(probabilities[i][j])
            if label not in (0, 1) or not math.isfinite(prob) or not 0 <= prob <= 1:
                raise ValueError("invalid observed reload label/probability")
            labels.append(int(label))
            scores.append(prob)
            rows.append({"outer_fold": fold, "seed": seed, "species": cell[0],
                         "drug": cell[1], "genome_id": sample["genome_id"],
                         "group_id": sample["group_id"],
                         "carries_excluded_allele": str(sample["genome_id"]) in carriers,
                         "y_true": int(label), "y_prob": prob})
        per_task_auroc[cell_label(cell)] = auc(labels, scores) if len(set(labels)) == 2 else None
    return rows, per_task_auroc


def run_repeat(args) -> int:
    import importlib
    seed = int(args.seed)
    if seed not in SEEDS:
        raise SystemExit(f"seed {seed} outside {SEEDS}")
    out = Path(args.out)
    target = out / f"s{seed}" / f"repeat_{args.repeat}"
    target.mkdir(parents=True, exist_ok=True)
    if (target / "predictions.csv").exists():
        raise SystemExit(f"refusing to overwrite an existing repeat: {target}")
    checks = require_deterministic_env(os.environ)
    if not all_ok(checks):
        write_json(target / "receipt.json", {"status": "FAILED_ENV", "checks": checks})
        print("[env] CUBLAS_WORKSPACE_CONFIG=:4096:8 required before torch import",
              flush=True)
        return 2
    contract = json.loads((out / "contract.json").read_text())
    if sha(args.ft03) != contract["ft03_script_sha256"]:
        raise RuntimeError("ft_03 changed after the contract was frozen")
    if sha(Path(__file__)) != contract["acceptance_script_sha256"]:
        raise RuntimeError("acceptance script changed after the contract was frozen")
    if args.fold != contract["fold"] or args.model != contract["model"]:
        raise RuntimeError("fold/model differ from the frozen contract")
    expected = json.loads((out / "material.json").read_text())
    if expected["info"]["rows_sha256"] != contract["material_rows_sha256"]:
        raise RuntimeError("frozen material digest differs from the contract")
    inputs = contract["inputs_sha256"]
    for name, path in (("labels", args.labels),
                       (f"splits_{args.fold}_npz", Path(args.splits_dir)
                        / f"{args.fold}.npz"),
                       ("g1_counts", args.g1_counts), ("variants", args.variants),
                       ("allele_fasta", args.allele_fasta), ("exclusion", args.exclusion)):
        if sha(path) != inputs[name]:
            raise RuntimeError(f"frozen input changed after the contract: {name}")
    ckpt = seed_path_map(args.checkpoint, "--checkpoint")[seed]
    if sha(ckpt) != contract["checkpoints_sha256"][str(seed)]:
        raise RuntimeError("checkpoint changed after the contract was frozen")

    torch = importlib.import_module("torch")
    torch.use_deterministic_algorithms(True, warn_only=False)
    torch.backends.cudnn.benchmark = False
    torch.backends.cudnn.deterministic = True
    torch.manual_seed(0)

    ft03 = load_ft03(args.ft03, forbid_training=True)
    tasks = expected_tasks(args.g1_counts)[0]
    settings, resolved = resolve_settings(ft03, args, seed, args.model, contract["mode"])
    if task_pairs(resolved) != task_pairs(tasks):
        raise RuntimeError("ft03 task assembly differs from the registered 19-head list")
    built = build_material(ft03, settings, resolved)
    if built["info"]["rows_sha256"] != contract["material_rows_sha256"]:
        raise RuntimeError("rebuilt test material differs from the frozen material")
    if built["info"]["per_task_n_test"] != contract["material_info"]["per_task_n_test"]:
        raise RuntimeError("rebuilt per-task test counts differ from the frozen material")
    write_json(target / "material.json", {"info": built["info"],
                                          "n_test_genomes": built["info"]["n_test_genomes"]})

    payload = torch.load(ckpt, map_location="cpu", weights_only=True)
    mode = payload.get("mode")
    if mode != contract["mode"]:
        raise RuntimeError(f"checkpoint mode {mode!r} != contract {contract['mode']!r}")
    device = ft03.resolve_device(args.device)
    base = ft03.load_backbone(args.model, device, local_files_only=True)
    hidden = int(base.config.hidden_size)
    if hidden != MODEL_HIDDEN[args.model]:
        raise RuntimeError(f"backbone hidden {hidden} != pinned {MODEL_HIDDEN[args.model]}")
    heads = ft03.build_heads(hidden, len(tasks))
    net = ft03.build_net(base, heads).to(device)
    if mode == "full":
        net.load_state_dict(payload["net"], strict=True)
    else:
        ft03.freeze_backbone(base)
        net.heads.load_state_dict(payload["heads"], strict=True)
    net.eval()
    net.forward = deterministic_forward(ft03, net)

    from esm.models.esmc import EsmcTokenizer
    started = time.time()
    y, p, m = ft03.predict_multitask(settings, net, EsmcTokenizer(), built["samples"],
                                     device)
    seconds = time.time() - started
    if not torch.are_deterministic_algorithms_enabled():
        raise RuntimeError("deterministic algorithms became disabled during inference")

    carriers = {row["genome_id"] for row in built["rows"] if row["carries_excluded_allele"]}
    fields = ["outer_fold", "seed", "species", "drug", "genome_id", "group_id",
              "carries_excluded_allele", "y_true", "y_prob"]
    rows, per_task_auroc = repeat_prediction_rows(
        args.fold, seed, resolved, built["samples"], y, p, m, carriers)
    predictions = target / "predictions.csv"
    with predictions.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    head_state = payload["net"] if mode == "full" else payload["heads"]
    if mode == "full":
        head_state = {k.split("heads.", 1)[1]: v for k, v in head_state.items()
                      if k.startswith("heads.")}
    environment = {
        "torch": torch.__version__, "cuda": torch.version.cuda,
        "device": torch.cuda.get_device_name(device) if device.type == "cuda" else device.type,
        "python": platform.python_version(),
        "numpy": importlib.import_module("numpy").__version__,
        "pandas": importlib.import_module("pandas").__version__,
        "cublas_workspace": os.environ["CUBLAS_WORKSPACE_CONFIG"],
        "deterministic_algorithms": True, "cudnn_benchmark": False,
        "cudnn_deterministic": True, "batch_size": settings.batch_size,
        "max_length": settings.max_length, "seed": 0,
    }
    write_json(target / "environment.json", environment)
    write_json(target / "receipt.json", {
        "status": "OK", "repeat": args.repeat, "seed": seed, "fold": args.fold,
        "n_rows": len(rows), "n_test_genomes": built["info"]["n_test_genomes"],
        "per_task_auroc": per_task_auroc, "seconds": seconds,
        "predictions_sha256": sha(predictions),
        "material_rows_sha256": built["info"]["rows_sha256"],
        "checkpoint_sha256": sha(ckpt),
        "head_state_digest": digest_state(head_state),
        "deterministic": bool(torch.are_deterministic_algorithms_enabled()),
        "environment": environment, "target": contract["target"],
        "training_argv": reload_argv(args, seed, args.model, contract["mode"]),
        "pooling_impl": contract["pooling_impl"],
    })
    print(f"[repeat-s{seed}-{args.repeat}] {len(rows)} rows in {seconds:.1f}s", flush=True)
    return 0


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    if args.repeat:
        if args.seed is None:
            raise SystemExit("--repeat requires --seed")
        return run_repeat(args)
    return run_driver(args)


if __name__ == "__main__":
    raise SystemExit(main())
