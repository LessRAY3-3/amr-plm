"""Queue integration without torch, real training or GPU access."""
import json
from pathlib import Path
import subprocess
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
import ft03_queue as mod  # noqa: E402


def test_real_child_failure_retains_exit_and_appends_logs(tmp_path):
    queue = mod.Queue(tmp_path / "queue", sys.executable, tmp_path / "old")
    command = [sys.executable, "-c", "print('failure evidence'); raise SystemExit(7)"]
    for _ in range(2):
        assert queue.run("train", command)[0] == 7
    assert (queue.logs / "train.log").read_text().count("failure evidence") >= 2
    events = [json.loads(x) for x in (queue.root / "events.jsonl").read_text().splitlines()]
    assert [x["rc"] for x in events] == [7, 7]


def test_stage_resume_checks_inputs_and_outputs_without_rerun(tmp_path):
    queue = mod.Queue(tmp_path / "queue", sys.executable, tmp_path / "old")
    source = tmp_path / "input"
    source.write_text("original")
    out = tmp_path / "out"
    command = [sys.executable, "-c",
               "from pathlib import Path; import sys; p=Path(sys.argv[1]); "
               "p.mkdir(); (p/'result').write_text('ok')", str(out)]
    def validate():
        assert (out / "result").read_text() == "ok"
    for _ in range(2):
        queue.sealed_stage("test", command, [source], out, validate)
    assert len((queue.root / "events.jsonl").read_text().splitlines()) == 1
    source.write_text("changed")
    with pytest.raises(RuntimeError, match="changed"):
        queue.sealed_stage("test", command, [source], out, validate)
    source.write_text("original")
    (out / "result").write_text("tampered")
    with pytest.raises(RuntimeError, match="changed"):
        queue.sealed_stage("test", command, [source], out, validate)


def test_failed_stage_is_unsealed_and_partial_is_not_overwritten(tmp_path):
    queue = mod.Queue(tmp_path / "queue", sys.executable, tmp_path / "old")
    out = tmp_path / "partial"
    command = [sys.executable, "-c", "from pathlib import Path; import sys; "
               "Path(sys.argv[1]).mkdir(); raise SystemExit(9)", str(out)]
    with pytest.raises(subprocess.CalledProcessError) as exc:
        queue.sealed_stage("bad", command, [], out, lambda: None)
    assert exc.value.returncode == 9
    assert not (queue.root / "seals/bad.json").exists()
    with pytest.raises(RuntimeError, match="unsealed"):
        queue.sealed_stage("bad", command, [], out, lambda: None)


def test_paths_keep_random_and_isolate_other_folds():
    assert str(mod.checkpoint_dir("random")) == "models/repair2_ft03_full"
    assert len({mod.checkpoint_dir(f) / "seed42" for f in mod.FOLDS}) == 3


def test_train_reuses_candidate_but_rejects_wrong_fold(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    queue = mod.Queue("queue", sys.executable, "legacy")
    labels = Path("repair_inputs/labels_genome_drug.csv")
    labels.parent.mkdir()
    labels.write_text("labels")
    out = Path("results/repair2_ft03_full/random/s42")
    out.mkdir(parents=True)
    for name in ("preds", "metrics", "joint_cazavi_meropenem", "joint_summary"):
        (out / f"{name}_random.csv").write_text("data")
    (out / "provenance_random.json").write_text("{}")
    ckpt = mod.checkpoint_dir("random") / "seed42"
    ckpt.mkdir(parents=True)
    (ckpt / "checkpoint.pt").write_text("candidate; not yet accepted")
    meta = {"outer_fold": "random", "seed": 42, "mode": "full", "model": "esmc-300m",
            "labels_sha256": mod.sha(labels)}
    mod.atomic_json(ckpt / "meta.json", meta)
    log = Path("legacy/logs/ft03_random_s42.log")
    log.parent.mkdir(parents=True)
    log.write_text("original log")
    monkeypatch.setattr(queue, "run", lambda *a, **k: pytest.fail("must not retrain"))
    assert queue.train("random", 42)[2] == log
    meta["outer_fold"] = "family"
    mod.atomic_json(ckpt / "meta.json", meta)
    with pytest.raises(RuntimeError, match="metadata mismatch"):
        queue.train("random", 42)


def test_busy_or_failed_gpu_query_never_starts_child(tmp_path, monkeypatch):
    queue = mod.Queue(tmp_path / "queue", sys.executable, tmp_path / "old")
    def busy():
        raise RuntimeError("GPU busy")
    monkeypatch.setattr(mod, "gpu_free", busy)
    with pytest.raises(RuntimeError, match="GPU busy"):
        queue.run("blocked", [sys.executable, "-c", "raise SystemExit(99)"], gpu=True)
    assert not (queue.root / "events.jsonl").exists()


def test_cli_defaults_to_no_execution(tmp_path):
    script = Path(mod.__file__).resolve()
    result = subprocess.run([sys.executable, str(script)], cwd=tmp_path,
                            capture_output=True, text=True)
    assert result.returncode == 0 and "No execution" in result.stdout
    assert not list(tmp_path.iterdir())


def test_main_preserves_child_exit_code(tmp_path, monkeypatch):
    def fail(self, folds):
        self.stage = "train_random_s42"
        raise subprocess.CalledProcessError(7, ["fake-training"])
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(mod.Queue, "execute", fail)
    monkeypatch.setattr(sys, "argv", ["queue", "--execute", "--root", "queue"])
    assert mod.main() == 7
    assert mod.read("queue/queue_state.json")["status"] == "FAILED_RETAINED"


@pytest.mark.parametrize("folds,device", [(mod.FOLDS, "cuda"), (("family", "time"), "cuda"),
                                          (("genome_clonal",), "mps")])
def test_queue_requested_runs_then_resume_and_reject_tamper(tmp_path, monkeypatch, folds, device):
    import ft03_acceptance as acceptance
    monkeypatch.chdir(tmp_path)
    queue = mod.Queue("queue", sys.executable, "legacy", device)
    for name in (
        "repair_inputs/labels_genome_drug.csv",
        "data/processed/amrfinder_variants.csv", "data/processed/allele_seqs.fa",
        "data/processed/study_b_d179y_exclusion.csv",
        "data/processed/audit_v3/g1_counts_with_clones.csv",
        "data/processed/audit_v3/gene_inventory.csv",
        "data/processed/genome_ani99/genome99_cluster.tsv",
        "data/processed/genome_ani99/genome99_cluster.provenance.json",
        "data/processed/exact_sequence_groups_v1.csv",
        "data/processed/ambiguous_collection_dates_v1.csv",
        "data/processed/exact_sequence_groups_v1.json",
        "data/processed/ambiguous_collection_dates_v1.json",
    ):
        path = Path(name)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("input")
    # Isolate queue orchestration; scientific acceptance has its own real-data gates/tests.
    monkeypatch.setattr(acceptance, "verify_pins", lambda args: [acceptance.check("fake_pin", True, "test") ])
    calls = []
    def fake_run(name, argv, gpu=False):
        calls.append(name)
        if gpu:
            assert argv[argv.index("--device") + 1] == device
        out = Path(argv[argv.index("--out-dir" if name.startswith("train") else "--out") + 1])
        out.mkdir(parents=True)
        if name.startswith("train"):
            fold, seed = argv[argv.index("--outer-fold") + 1], int(argv[argv.index("--seeds") + 1])
            ckpt = Path(argv[argv.index("--ckpt-dir") + 1]) / f"seed{seed}"
            ckpt.mkdir(parents=True)
            (ckpt / "checkpoint.pt").write_text(name)
            mod.atomic_json(ckpt / "meta.json", {
                "outer_fold": fold, "seed": seed, "mode": "full", "model": "esmc-300m",
                "labels_sha256": mod.sha("repair_inputs/labels_genome_drug.csv")})
            for prefix in ("preds", "metrics", "joint_cazavi_meropenem", "joint_summary"):
                (out / f"{prefix}_{fold}.csv").write_text(name)
            (out / f"provenance_{fold}.json").write_text("{}")
            (queue.logs / f"{name}.log").write_text(name)
        elif name.startswith("accept"):
            fold = argv[argv.index("--fold") + 1]
            mod.atomic_json(out / "summary.json", {"status": mod.ACCEPTED})
            mod.atomic_json(out / "contract.json", {"fold": fold, "model": "esmc-300m",
                                                    "seeds": list(mod.SEEDS)})
            for seed in mod.SEEDS:
                folder = out / f"s{seed}" / "repeat_a"
                folder.mkdir(parents=True)
                (folder / "predictions.csv").write_text("prediction")
                mod.atomic_json(out / f"s{seed}" / "acceptance.json", {
                    "repeat_passed": True,
                    "repeat_comparison": {"passed": True, "max_abs": 0, "rtol": 0},
                    "predictions_sha256": {"repeat_a": mod.sha(folder / "predictions.csv")}})
        else:
            fold = argv[argv.index("--fold") + 1]
            mod.atomic_json(out / "receipt.json", {
                "status": mod.STATS_COMPLETE, "fold": fold, "prediction_source": "repeat_a",
                "seeds": list(mod.SEEDS), "n_registered_heads": 19, "n_graded_cells": 17})
        return 0, 100
    monkeypatch.setattr(queue, "run", fake_run)
    queue.execute(folds)
    assert len(calls) == 5 * len(folds)
    assert len(list(Path("models").rglob("checkpoint.pt"))) == 3 * len(folds)
    assert mod.read(queue.root / "queue_complete.json")["all_g4_complete"] is False
    assert mod.read(queue.root / "queue_complete.json")["folds"] == list(folds)
    assert mod.read(queue.root / "queue_scope.json")["folds"] == list(folds)
    assert mod.read(queue.root / "queue_scope.json")["device"] == device
    cost_before = (queue.root / "seed_runs.tsv").read_text()
    queue.execute(folds)
    assert len(calls) == 5 * len(folds)  # no training, acceptance, or statistics rerun
    assert (queue.root / "seed_runs.tsv").read_text() == cost_before
    for fold in folds:
        lines = (queue.root / f"cost_{fold}.tsv").read_text().splitlines()
        assert len(lines) == 3 and all(line.startswith(fold + "\t") for line in lines)
    (queue.root / f"statistics_{folds[-1]}_repeat_a/receipt.json").write_text("{}")
    with pytest.raises(RuntimeError, match="changed"):
        queue.execute(folds)


@pytest.mark.parametrize("folds", [(), ("family", "family"), ("unregistered",)])
def test_invalid_scope_stops_before_scientific_work(tmp_path, folds):
    queue = mod.Queue(tmp_path / "queue", sys.executable, tmp_path / "legacy")
    with pytest.raises(ValueError, match="nonempty unique subset"):
        queue.execute(folds)
    assert not (queue.root / "queue_scope.json").exists()


@pytest.mark.parametrize("legacy", [False, True])
def test_existing_scope_cannot_be_narrowed(tmp_path, legacy):
    queue = mod.Queue(tmp_path / "queue", sys.executable, tmp_path / "legacy")
    if legacy:
        mod.atomic_json(queue.root / "queue_inputs.json", {})
    else:
        mod.atomic_json(queue.root / "queue_scope.json",
                        {"folds": list(mod.FOLDS), "seeds": list(mod.SEEDS)})
    with pytest.raises(RuntimeError, match="scope"):
        queue.execute(("family", "time"))


def test_mps_guard_rejects_other_python_jobs_before_child(tmp_path, monkeypatch):
    queue = mod.Queue(tmp_path / 'queue', sys.executable, tmp_path / 'old', 'mps')
    monkeypatch.setattr(mod.os, 'getpid', lambda: 100)
    monkeypatch.setattr(mod.os, 'getppid', lambda: 99)
    calls = []
    def snapshot(argv, **kwargs):
        calls.append(argv)
        return subprocess.CompletedProcess(argv, 0, stdout='100 /env/python\n101 /env/python3.12\n')
    monkeypatch.setattr(mod.subprocess, 'run', snapshot)
    with pytest.raises(RuntimeError, match='Other Python jobs'):
        queue.run('blocked', ['must-not-start'], gpu=True)
    assert calls == [['ps', '-axo', 'pid=,comm=']]
    assert not (queue.root / 'events.jsonl').exists()


def test_mps_guard_allows_own_launcher_and_desktop_processes(monkeypatch):
    monkeypatch.setattr(mod.os, 'getpid', lambda: 100)
    monkeypatch.setattr(mod.os, 'getppid', lambda: 99)
    def snapshot(argv, **kwargs):
        return subprocess.CompletedProcess(argv, 0, stdout='99 /env/python\n100 /env/python\n102 /System/WindowServer\n')
    monkeypatch.setattr(mod.subprocess, 'run', snapshot)
    mod.mps_free()


@pytest.mark.parametrize('legacy_scope', [False, True])
def test_device_switch_cannot_reuse_a_queue_root(tmp_path, legacy_scope):
    queue = mod.Queue(tmp_path / 'queue', sys.executable, tmp_path / 'old', 'mps')
    scope = {'folds': list(mod.FOLDS), 'seeds': list(mod.SEEDS)}
    if not legacy_scope:
        scope['device'] = 'cuda'
    mod.atomic_json(queue.root / 'queue_scope.json', scope)
    with pytest.raises(RuntimeError, match='scope/device'):
        queue.execute()
