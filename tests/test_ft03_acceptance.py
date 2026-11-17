"""Artifact checks and synthetic pooling tests for ft03 acceptance/reload.

Artifact checks need no torch or GPU. Synthetic CPU pooling tests use torch when
available; actual checkpoint reloads still run on the training host.
"""
import argparse
import json
import math
import sys
from pathlib import Path
from typing import NamedTuple

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "experiments"))
import ft03_acceptance as mod  # noqa: E402

G1 = REPO / "data/processed/audit_v3/g1_counts_with_clones.csv"
TASKS, PASS_TASKS = mod.expected_tasks(G1)
PASS_SET = set(PASS_TASKS)


@pytest.mark.parametrize("counts", [[2, 1, 3], [1, 1, 1], [4], [1, 3]])
def test_deterministic_pooling_matches_explicit_segment_means(counts):
    torch = pytest.importorskip("torch")
    from types import SimpleNamespace

    n = sum(counts)
    hidden = torch.arange(n * 3 * 2, dtype=torch.float32).reshape(n, 3, 2)
    mask = torch.ones(n, 3, dtype=torch.long)
    mask[::2, -1] = 0  # Padding must not contribute to allele means.
    head = torch.nn.Linear(2, 1, bias=False)
    with torch.no_grad():
        head.weight.copy_(torch.tensor([[0.25, -0.5]]))
    net = SimpleNamespace(
        backbone=lambda **kwargs: SimpleNamespace(last_hidden_state=hidden),
        heads=[torch.nn.Identity(), head],
    )
    ft03 = SimpleNamespace(_load_torch=lambda: (torch, None))
    actual = mod.deterministic_forward(ft03, net)(torch.zeros_like(mask), mask, counts)
    allele = (hidden * mask.unsqueeze(-1)).sum(1) / mask.sum(1).unsqueeze(-1)
    expected_genomes = []
    start = 0
    for count in counts:
        expected_genomes.append(allele[start:start + count].mean(0))
        start += count
    expected_genomes = torch.stack(expected_genomes)
    expected = torch.cat([expected_genomes, head(expected_genomes)], dim=1)
    torch.testing.assert_close(actual, expected)


class LabelRow(NamedTuple):
    genome_id: str
    species: str
    drug: str
    sir: str


class FakeLabels:
    """Minimal stand-in for the labels frame (``itertuples`` only)."""

    def __init__(self, rows):
        self._rows = rows

    def itertuples(self, index=False):  # noqa: ARG002 (same call shape as pandas)
        return iter(self._rows)


def metrics_row(cell, seed=42, fold="random", model="esmc-300m", mode="full",
                status="OK", n_train=100, n_valid=10, n_test=50, best_epoch=7,
                test_auroc=0.9, skipped=10):
    return {
        "outer_fold": fold, "seed": str(seed), "species": cell[0], "drug": cell[1],
        "model": model, "mode": mode,
        "cell_kind": "PASS" if cell in PASS_SET else "CASE_ONLY",
        "status": status, "n_train": str(n_train), "n_valid": str(n_valid),
        "n_test": str(n_test), "n_skipped_no_allele": str(skipped),
        "best_epoch": str(best_epoch), "valid_metric": "mean_cell_auroc",
        "best_valid_score": "0.95",
        "test_auroc": str(test_auroc) if status == "OK" else "nan",
    }


def metrics_rows(seed=42, **over):
    return [metrics_row(cell, seed=seed, **over) for cell in TASKS]


def preds_rows(cell, n=50, seed=42, fold="random"):
    labels = [i % 2 for i in range(n)]
    probs = [0.1 + 0.8 * (i / max(n - 1, 1)) for i in range(n)]
    if n % 2:  # keep both classes present
        labels[-1] = 1
    return [{"outer_fold": fold, "seed": str(seed), "species": cell[0], "drug": cell[1],
             "genome_id": f"G{i:04d}", "group_id": f"K{i:04d}",
             "carries_excluded_allele": "False", "y_true": str(labels[i]),
             "y_prob": str(probs[i])} for i in range(n)]


def provenance(**over):
    prov = {
        "labels_sha256": mod.PINS["labels_sha256"],
        "split_arrays_sha256": mod.fold_pin("random")["split_arrays_sha256"],
        "outer_fold": "random", "seeds": [42], "model": "esmc-300m", "mode": "full",
        "n_tasks": mod.N_TASKS, "n_pass_tasks": mod.N_PASS_TASKS,
        "tasks": [list(t) for t in TASKS],
        "extra_drugs": ["ceftazidime/avibactam"],
        "exclusion": {"enabled": True, "sha256": mod.PINS["exclusion_sha256"]},
        "exclude_eval": False, "eval_allele_scope": "intact",
        "exact_sequence_audit": {"random.npz": {"status": mod.EXACT_CLEAN}},
        "g2": "NOT_EVALUATED", "g4": "NOT_EVALUATED",
    }
    prov.update(over)
    return prov


def meta(**over):
    value = {
        "seed": 42, "outer_fold": "random", "model": "esmc-300m", "mode": "full",
        "tasks": [list(t) for t in TASKS],
        "labels_sha256": mod.PINS["labels_sha256"],
        "split_arrays_sha256": mod.fold_pin("random")["split_arrays_sha256"],
        "exclusion": {"enabled": True, "sha256": mod.PINS["exclusion_sha256"]},
        "exclude_eval": False, "eval_allele_scope": "intact",
        "best_epoch": 7, "best_valid_score": 0.95, "valid_metric": "mean_cell_auroc",
        "n_train_genomes": 100, "n_valid_genomes": 10, "n_test_genomes": 500,
        "n_skipped_no_allele": 10,
    }
    value.update(over)
    return value


def profile():
    return {"best_epoch": 7, "best_valid_score": 0.95,
            "valid_metric": "mean_cell_auroc", "n_skipped_no_allele": 10}


# ---------------------------------------------------------------------------
# 19-head gate
# ---------------------------------------------------------------------------


def test_head_constants_stay_pinned():
    assert mod.SEEDS == (42, 43, 44)
    assert (mod.N_TASKS, mod.N_PASS_TASKS, mod.N_CASE_TASKS) == (19, 17, 2)
    assert mod.ATOL == 1e-6 and mod.RTOL == 0.0 and mod.WORKSPACE == ":4096:8"
    assert mod.MODEL_HIDDEN == {"esmc-300m": 960, "esmc-600m": 1152}


def test_expected_tasks_from_the_registered_g1_table():
    assert len(TASKS) == 19 and len(PASS_TASKS) == 17
    assert set(TASKS) - PASS_SET == {
        ("Escherichia coli", "ceftazidime/avibactam"),
        ("Klebsiella pneumoniae", "ceftazidime/avibactam"),
    }
    assert ("Klebsiella pneumoniae", "meropenem") in TASKS


def test_expected_tasks_fails_closed(tmp_path):
    good = tmp_path / "g1.csv"
    good.write_text("species,drug,verdict\n"
                    + "".join(f"{s},{d},PASS\n" for s, d in PASS_TASKS)
                    + "Escherichia coli,ceftazidime/avibactam,CASE_ONLY\n"
                    + "Klebsiella pneumoniae,ceftazidime/avibactam,CASE_ONLY\n")
    tasks, pass_tasks = mod.expected_tasks(good)
    assert (len(tasks), len(pass_tasks)) == (19, 17)
    short = tmp_path / "short.csv"
    short.write_text("species,drug,verdict\n"
                     + "".join(f"{s},{d},PASS\n" for s, d in PASS_TASKS[:-1]))
    with pytest.raises(ValueError, match="17 G1 PASS"):
        mod.expected_tasks(short)
    no_extra = tmp_path / "no_extra.csv"
    no_extra.write_text("species,drug,verdict\n"
                        + "".join(f"{s},{d},PASS\n" for s, d in PASS_TASKS))
    with pytest.raises(ValueError, match="19 heads"):
        mod.expected_tasks(no_extra)


def test_seed_path_map_rejects_missing_duplicate_and_out_of_scope():
    ok = [f"{seed}=/tmp/s{seed}" for seed in mod.SEEDS]
    mapping = mod.seed_path_map(ok, "--seed-artifacts")
    assert sorted(mapping) == list(mod.SEEDS)
    with pytest.raises(ValueError, match="duplicate"):
        mod.seed_path_map(ok + ["42=/tmp/other"], "--seed-artifacts")
    with pytest.raises(ValueError, match="exactly seeds"):
        mod.seed_path_map(ok[:2], "--seed-artifacts")
    with pytest.raises(ValueError, match="outside"):
        mod.seed_path_map(ok + ["45=/tmp/s45"], "--seed-artifacts")
    with pytest.raises(ValueError, match="SEED=PATH"):
        mod.seed_path_map(["42"], "--seed-artifacts")


# ---------------------------------------------------------------------------
# metrics / preds cross-checks
# ---------------------------------------------------------------------------


def test_metrics_by_cell_happy_path_and_one_net():
    rows = metrics_rows()
    by_cell = mod.metrics_by_cell(rows, "random", 42, "esmc-300m", "full", TASKS,
                                  PASS_TASKS)
    assert len(by_cell) == 19
    prof = mod.assert_one_net(by_cell, 42)
    assert prof["best_epoch"] == 7 and prof["valid_metric"] == "mean_cell_auroc"


def test_metrics_by_cell_fails_closed():
    rows = metrics_rows()
    with pytest.raises(ValueError, match="metric rows"):
        mod.metrics_by_cell(rows[:-1], "random", 42, "esmc-300m", "full", TASKS,
                            PASS_TASKS)
    duplicated = rows[:-1] + [dict(rows[0])]  # same row count, one head twice
    with pytest.raises(ValueError, match="duplicate metric row"):
        mod.metrics_by_cell(duplicated, "random", 42, "esmc-300m", "full", TASKS,
                            PASS_TASKS)
    wrong_kind = [dict(r) for r in rows]
    wrong_kind[0]["cell_kind"] = "CASE_ONLY" if wrong_kind[0]["cell_kind"] == "PASS" \
        else "PASS"
    with pytest.raises(ValueError, match="cell_kind"):
        mod.metrics_by_cell(wrong_kind, "random", 42, "esmc-300m", "full", TASKS,
                            PASS_TASKS)
    nan_auroc = [dict(r) for r in rows]
    nan_auroc[0]["test_auroc"] = "nan"
    with pytest.raises(ValueError, match="test_auroc"):
        mod.metrics_by_cell(nan_auroc, "random", 42, "esmc-300m", "full", TASKS,
                            PASS_TASKS)
    wrong_seed = [dict(r) for r in rows]
    wrong_seed[3]["seed"] = "43"
    with pytest.raises(ValueError, match="metrics seed"):
        mod.metrics_by_cell(wrong_seed, "random", 42, "esmc-300m", "full", TASKS,
                            PASS_TASKS)


def test_assert_one_net_rejects_seed_level_disagreement():
    rows = metrics_rows()
    rows[5]["best_epoch"] = "9"
    by_cell = mod.metrics_by_cell(rows, "random", 42, "esmc-300m", "full", TASKS,
                                  PASS_TASKS)
    with pytest.raises(ValueError, match="best_epoch differs"):
        mod.assert_one_net(by_cell, 42)


def test_check_preds_against_metrics_recomputes_auroc():
    cell = TASKS[0]
    rows = preds_rows(cell, n=50)
    preds = mod.preds_by_cell(rows, "random", 42)
    metrics = {cell: metrics_row(cell, test_auroc=mod.auc(
        [int(r["y_true"]) for r in rows], [float(r["y_prob"]) for r in rows]))}
    checks = mod.check_preds_against_metrics(preds, metrics, 42)
    assert mod.all_ok(checks), [c for c in checks if not c["ok"]]
    broken = {cell: metrics_row(cell, test_auroc=0.5)}
    checks = mod.check_preds_against_metrics(preds, broken, 42)
    assert not mod.all_ok(checks)
    no_preds = {cell: metrics_row(cell)}
    checks = mod.check_preds_against_metrics({}, no_preds, 42)
    assert not mod.all_ok(checks)


def test_check_preds_against_metrics_rejects_two_classes_for_single_class_status():
    cell = TASKS[0]
    preds = mod.preds_by_cell(preds_rows(cell, n=50), "random", 42)
    metrics = {cell: metrics_row(cell, status="SINGLE_CLASS_TEST", n_test=50)}
    checks = mod.check_preds_against_metrics(preds, metrics, 42)
    assert not mod.all_ok(checks)


@pytest.mark.parametrize('n,label', [(0, 0), (1, 0), (1, 1), (5, 0), (5, 1)])
def test_single_class_predictions_are_retained_without_auc(n, label):
    cell = TASKS[0]
    rows = preds_rows(cell, n=n)
    for row in rows:
        row['y_true'] = str(label)
    preds = mod.preds_by_cell(rows, 'random', 42) if rows else {}
    metrics = {cell: metrics_row(cell, status='SINGLE_CLASS_TEST', n_test=n)}
    assert mod.all_ok(mod.check_preds_against_metrics(preds, metrics, 42))
    if rows:
        metrics[cell]['n_test'] = str(n + 1)
        assert not mod.all_ok(mod.check_preds_against_metrics(preds, metrics, 42))


@pytest.mark.parametrize('status', ['NO_DATA', 'UNAVAILABLE_TRAIN', 'NO_ALLELES'])
def test_non_prediction_status_still_rejects_rows(status):
    cell = TASKS[0]
    rows = preds_rows(cell, n=2)
    metrics = {cell: metrics_row(cell, status=status, n_test=2)}
    preds = mod.preds_by_cell(rows, 'random', 42)
    assert not mod.all_ok(mod.check_preds_against_metrics(preds, metrics, 42))


def test_preds_by_cell_rejects_duplicates_and_bad_values():
    cell = TASKS[0]
    rows = preds_rows(cell, n=10)
    with pytest.raises(ValueError, match="duplicate preds row"):
        mod.preds_by_cell(rows + [dict(rows[0])], "random", 42)
    bad_label = [dict(r) for r in rows]
    bad_label[0]["y_true"] = "2"
    with pytest.raises(ValueError, match="y_true"):
        mod.preds_by_cell(bad_label, "random", 42)
    bad_prob = [dict(r) for r in rows]
    bad_prob[0]["y_prob"] = "1.4"
    with pytest.raises(ValueError, match="probability"):
        mod.preds_by_cell(bad_prob, "random", 42)
    wrong_fold = [dict(r) for r in rows]
    wrong_fold[0]["outer_fold"] = "family"
    with pytest.raises(ValueError, match="seed/fold mismatch"):
        mod.preds_by_cell(wrong_fold, "random", 42)


def test_check_labels_matches_the_repair_labels():
    cell = TASKS[0]
    rows = preds_rows(cell, n=6)
    labels = FakeLabels([LabelRow(r["genome_id"], cell[0], cell[1],
                                  "R" if r["y_true"] == "1" else "S") for r in rows])
    preds = mod.preds_by_cell(rows, "random", 42)
    assert mod.check_labels(preds, labels) == []
    wrong = FakeLabels([LabelRow(r["genome_id"], cell[0], cell[1], "S") for r in rows])
    problems = mod.check_labels(preds, wrong)
    assert problems and "y_true mismatches" in problems[0]
    missing = FakeLabels([LabelRow("other", cell[0], cell[1], "S")])
    problems = mod.check_labels(preds, missing)
    assert problems and "absent from labels" in problems[0]


def test_check_material_n_test_pins_per_task_counts():
    cell = TASKS[0]
    metrics = {cell: metrics_row(cell, n_test=50)}
    per_task = [50] * 19
    assert mod.all_ok(mod.check_material_n_test(metrics, per_task, TASKS, 42))
    per_task[0] = 49
    assert not mod.all_ok(mod.check_material_n_test(metrics, per_task, TASKS, 42))


# ---------------------------------------------------------------------------
# provenance / meta
# ---------------------------------------------------------------------------


def test_verify_provenance_happy_path_and_pin_drift():
    checks = mod.verify_provenance(provenance(), "random", 42, TASKS, "esmc-300m", "full")
    assert mod.all_ok(checks), [c for c in checks if not c["ok"]]
    drifted = provenance(labels_sha256="0" * 64)
    assert not mod.all_ok(mod.verify_provenance(drifted, "random", 42, TASKS,
                                                "esmc-300m", "full"))
    two_seeds = provenance(seeds=[42, 43])
    assert not mod.all_ok(mod.verify_provenance(two_seeds, "random", 42, TASKS,
                                                "esmc-300m", "full"))
    dirty = provenance()
    dirty["exact_sequence_audit"] = {"random.npz": {"status": "EXACT_SEQUENCE_AMBIGUOUS"}}
    assert not mod.all_ok(mod.verify_provenance(dirty, "random", 42, TASKS,
                                                "esmc-300m", "full"))
    missing = provenance()
    missing.pop("tasks")
    assert not mod.all_ok(mod.verify_provenance(missing, "random", 42, TASKS,
                                                "esmc-300m", "full"))


def test_verify_meta_requires_identity_with_the_embedded_meta():
    value = meta()
    checks = mod.verify_meta(value, dict(value), profile(), provenance(), 42, "random",
                             TASKS, "esmc-300m", "full")
    assert mod.all_ok(checks), [c for c in checks if not c["ok"]]
    checks = mod.verify_meta(value, dict(value, seed=43), profile(), provenance(), 42,
                             "random", TASKS, "esmc-300m", "full")
    assert not mod.all_ok(checks)
    checks = mod.verify_meta(value, dict(value), dict(profile(), best_epoch=8),
                             provenance(), 42, "random", TASKS, "esmc-300m", "full")
    assert not mod.all_ok(checks)


# ---------------------------------------------------------------------------
# checkpoint completeness
# ---------------------------------------------------------------------------


def test_head_layout_is_19_groups_of_four_tensors():
    layout = mod.head_layout(960)
    assert len(layout) == 76
    assert layout["0.0.weight"] == (960, 960)
    assert layout["18.4.bias"] == (1,)


def test_verify_checkpoint_layout_accepts_frozen_heads_and_full_net():
    layout = mod.head_layout(960)
    detail = mod.verify_checkpoint_layout(["heads", "mode"], layout, None,
                                          "frozen-head", "esmc-300m")
    assert detail["branch"] == "heads" and detail["n_heads"] == 19
    backbone = {f"backbone.blocks.{i}.weight": (4, 4) for i in range(mod.MIN_BACKBONE_KEYS)}
    net = {**backbone, **{f"heads.{k}": v for k, v in layout.items()}}
    detail = mod.verify_checkpoint_layout(["net", "mode"], layout, net, "full", "esmc-300m")
    assert detail["branch"] == "net" and detail["n_backbone_tensors"] == mod.MIN_BACKBONE_KEYS


def test_verify_checkpoint_layout_refuses_incomplete_payloads():
    layout = mod.head_layout(960)
    with pytest.raises(ValueError, match="heads-only checkpoint"):
        mod.verify_checkpoint_layout(["heads", "mode"], layout, None, "full", "esmc-300m")
    with pytest.raises(ValueError, match="exactly one of"):
        mod.verify_checkpoint_layout(["net", "heads"], layout, layout, "full", "esmc-300m")
    incomplete = dict(layout)
    incomplete.pop("7.4.bias")
    with pytest.raises(ValueError, match="head state mismatch"):
        mod.verify_checkpoint_layout(["heads"], incomplete, None, "frozen-head",
                                     "esmc-300m")
    thin = {f"backbone.{i}": (2,) for i in range(3)}
    thin.update({f"heads.{k}": v for k, v in layout.items()})
    with pytest.raises(ValueError, match="backbone"):
        mod.verify_checkpoint_layout(["net"], layout, thin, "full", "esmc-300m")
    wrong_hidden = mod.head_layout(1152)
    with pytest.raises(ValueError, match="head shapes differ"):
        mod.verify_checkpoint_layout(["heads"], wrong_hidden, None, "frozen-head",
                                     "esmc-300m")


def test_state_shapes_accepts_tensors_and_tuples():
    class Fake:
        def __init__(self, shape):
            self.shape = shape

    assert mod.state_shapes({"a": Fake((2, 3)), "b": (4,)}) == {"a": (2, 3), "b": (4,)}


# ---------------------------------------------------------------------------
# prediction comparison
# ---------------------------------------------------------------------------


def test_compare_prediction_rows_gate_and_guards():
    cell = TASKS[0]
    base = preds_rows(cell, n=20)
    same = mod.compare_prediction_rows(base, [dict(r) for r in base])
    assert same["passed"] and same["max_abs"] == 0.0 and same["n"] == 20
    nudged = [dict(r) for r in base]
    nudged[0]["y_prob"] = str(float(nudged[0]["y_prob"]) + 1e-7)
    result = mod.compare_prediction_rows(base, nudged)
    assert result["passed"] and 0 < result["max_abs"] <= mod.ATOL
    drifted = [dict(r) for r in base]
    drifted[0]["y_prob"] = str(float(drifted[0]["y_prob"]) + 1e-4)
    result = mod.compare_prediction_rows(base, drifted)
    assert not result["passed"] and result["above_atol"] == 1
    with pytest.raises(ValueError, match="label differs"):
        mod.compare_prediction_rows(base, [dict(r, y_true="0" if r["y_true"] == "1"
                                                else "1") for r in base])
    with pytest.raises(ValueError, match="key sets differ"):
        mod.compare_prediction_rows(base, base[:-1])
    duplicate = base + [dict(base[0])]
    with pytest.raises(ValueError, match="duplicate"):
        mod.compare_prediction_rows(base, duplicate)


def test_compare_prediction_rows_counts_threshold_flips():
    cell = TASKS[0]
    base = preds_rows(cell, n=4)  # probabilities 0.1, 0.37, 0.63, 0.9
    moved = [dict(r) for r in base]
    moved[1]["y_prob"] = "0.55"
    result = mod.compare_prediction_rows(base, moved)
    assert result["threshold_05_flips"] == 1
    assert result["cells"][mod.cell_label(cell)]["flips"] == 1


def test_rows_digest_is_stable_for_identical_rows_and_content_sensitive():
    rows = [{"genome_id": "g1", "y": [0, 1]}, {"genome_id": "g2", "y": [1, 0]}]
    # callers sort rows before digesting, so the digest is only claimed to be
    # stable for identical input and sensitive to any content change
    assert mod.rows_digest(rows) == mod.rows_digest([dict(r) for r in rows])
    changed = [dict(rows[0], y=[1, 1]), rows[1]]
    assert mod.rows_digest(rows) != mod.rows_digest(changed)
    assert mod.rows_digest(rows) != mod.rows_digest(list(reversed(rows)))


def test_auc_is_tie_averaged_and_single_class_nan():
    assert mod.auc([0, 0, 1, 1], [0.1, 0.4, 0.35, 0.8]) == pytest.approx(0.75)
    assert mod.auc([0, 0, 1, 1], [0.5, 0.5, 0.5, 0.5]) == pytest.approx(0.5)
    assert math.isnan(mod.auc([0, 0], [0.1, 0.2]))


# ---------------------------------------------------------------------------
# CLI plumbing that must not need torch
# ---------------------------------------------------------------------------


def test_reload_argv_keeps_the_production_flags(tmp_path):
    args = argparse.Namespace(labels=tmp_path / "l.csv", splits_dir=tmp_path / "splits",
                              allele_fasta=tmp_path / "a.fa", variants=tmp_path / "v.csv",
                              g1_counts=tmp_path / "g1.csv", exclusion=tmp_path / "x.csv",
                              fold="time", device="cuda")
    argv = mod.reload_argv(args, 42, "esmc-300m", "full")
    assert "--extra-drugs" in argv and "ceftazidime/avibactam" in argv
    assert "--full-finetune" in argv and "--outer-fold" in argv and "time" in argv
    assert "--exclude-eval" not in argv and "--no-exclusion" not in argv
    frozen = mod.reload_argv(args, 43, "esmc-300m", "frozen-head")
    assert "--frozen-head-only" in frozen


def test_prepare_out_never_reuses_a_non_empty_directory(tmp_path):
    out = tmp_path / "run"
    assert mod.prepare_out(out) == out
    (out / "x.json").write_text("{}")
    with pytest.raises(ValueError, match="non-empty"):
        mod.prepare_out(out)


def test_fold_pin_and_drug_alias():
    assert mod.fold_pin("time")["split_npz_sha256"].startswith("31f856")
    assert mod.fold_pin("genome_clonal") == {
        "split_npz_sha256": "59404aade9adeb707c278e20ccb46619cb0b498ffe17661de88bc6ca5631260c",
        "split_arrays_sha256": "6577ec7d91345b697e3fa94130a68247f420f6ab9e0ad91854d70c0b879e7d46",
    }
    with pytest.raises(ValueError, match="unsupported fold"):
        mod.fold_pin("unregistered_fold")
    assert mod.canonical_drug("piperacillin-tazobactam") == "piperacillin/tazobactam"
    assert mod.canonical_drug("meropenem") == "meropenem"


def test_describe_checkpoint_is_lazy_about_torch(monkeypatch, tmp_path):
    payload_path = tmp_path / "checkpoint.pt"
    payload_path.write_bytes(b"stub")

    class FakeTorch:
        @staticmethod
        def load(path, map_location=None, weights_only=None):  # noqa: ARG004
            return {"mode": "frozen-head", "heads": {"0.0.weight": [[1.0]]},
                    "meta": {"seed": 42}}

    class FakeBytes:
        def tobytes(self):
            return b"\x00\x01"

    class FakeFp32:
        def numpy(self):
            return FakeBytes()

    class FakeShapes:
        shape = (1, 1)

        def detach(self):
            return self

        def cpu(self):
            return self

        def contiguous(self):
            return self

        def numpy(self):
            raise TypeError("bf16 has no numpy view")

        def float(self):
            return FakeFp32()

        def tobytes(self):
            return b"\x00"

    fake_module = type(sys)("torch")
    fake_module.load = FakeTorch.load
    monkeypatch.setitem(sys.modules, "torch", fake_module)
    payload = fake_module.load(payload_path, None, True)
    payload["heads"] = {"0.0.weight": FakeShapes()}
    monkeypatch.setattr(fake_module, "load", lambda *a, **k: payload)
    descriptor = mod.describe_checkpoint(payload_path)
    assert descriptor["mode"] == "frozen-head"
    assert descriptor["head_shapes"] == {"0.0.weight": (1, 1)}
    assert descriptor["meta"] == {"seed": 42}
    with pytest.raises(FileNotFoundError):
        mod.describe_checkpoint(tmp_path / "absent.pt")


def test_write_json_is_deterministic(tmp_path):
    target = tmp_path / "out.json"
    mod.write_json(target, {"b": 1, "a": [1, 2]})
    first = target.read_text()
    mod.write_json(target, {"b": 1, "a": [1, 2]})
    assert target.read_text() == first
    assert json.loads(first) == {"b": 1, "a": [1, 2]}


def test_reload_export_keeps_single_class_rows_and_empty_head_metadata():
    tasks = [('species', 'two_classes'), ('species', 'single_class'), ('species', 'empty')]
    samples = [{'genome_id': 'a', 'group_id': 'g1'}, {'genome_id': 'b', 'group_id': 'g2'}]
    y = [[0, 1, 0], [1, 1, 0]]
    p = [[0.1, 0.2, 0.9], [0.8, 0.7, 0.3]]
    mask = [[1, 1, 0], [1, 0, 0]]
    rows, aurocs = mod.repeat_prediction_rows('family', 42, tasks, samples, y, p, mask, {'a'})
    assert [(r['drug'], r['genome_id']) for r in rows] == [
        ('two_classes', 'a'), ('two_classes', 'b'), ('single_class', 'a')]
    assert aurocs == {'species|two_classes': 1.0, 'species|single_class': None, 'species|empty': None}
    assert rows[-1]['y_true'] == 1 and rows[-1]['carries_excluded_allele'] is True
    assert json.loads(json.dumps(aurocs, allow_nan=False)) == aurocs


@pytest.mark.parametrize('problem', ['shape', 'mask', 'label', 'probability'])
def test_reload_export_rejects_malformed_observed_arrays(problem):
    y, p, mask = [[1]], [[0.8]], [[1]]
    if problem == 'shape':
        p = [[]]
    elif problem == 'mask':
        mask = [[0.5]]
    elif problem == 'label':
        y = [[2]]
    else:
        p = [[float('nan')]]
    with pytest.raises(ValueError):
        mod.repeat_prediction_rows('family', 42, [('s', 'd')],
                                   [{'genome_id': 'a', 'group_id': 'g'}], y, p, mask, set())
