"""End-to-end reliability tests for the G4 family/time fold queues (P1 补全).

The real queue scripts and their shared lib (copied into a tmp repo layout) are
executed against fake tier drivers, so the lock / done-marker / fail-stop /
fail-closed-merge semantics under test are the production shell code — only the
heavy training commands are faked. Fake drivers honor the per-fold artifact
contract (metrics_<fold>.csv / preds_<fold>.csv), write a file under --ckpt-dir,
and record their argv as JSON so every job command can be pinned exactly.

Covered: exact fold commands and per-fold out/ckpt trees (never the random
trees), stale done markers (missing / 0-byte artifact), lying drivers (missing /
empty artifact / non-zero rc), empty merge globs, the evidenced-NO_DATA preds
contract (<=1-byte preds_<fold>.csv accepted only when the sibling metrics
rows are all status=NO_DATA: excluded from the concat with count+paths
printed, all-NO_DATA roots emit a header-only standard-column preds table
instead of a 1-byte file, and 1-byte preds with OK metrics still fail closed),
--dry-run / DRY_RUN=1 with zero side effects, random-tree isolation across all
four queues, lock mutual-exclusion / independence / stale-lock steal, and
interpreter/conda resolution: dry-run never activates conda and never needs a
training interpreter (fq_slug is pure shell), while real runs fail closed
without conda/python and exit-0-with-stderr-errors is impossible.

CI-light rule (AGENTS): stdlib only at module level; pandas — needed by the
scripts' merge heredoc in the child interpreter — is gated per test with
pytest.importorskip("pandas").
"""
from __future__ import annotations

import json
import os
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
EXPERIMENTS = REPO / "experiments"
SCRIPT_NAMES = (
    "ft_queue_fold_lib.sh",
    "ft_queue_family.sh",
    "ft_queue_time.sh",
    "ft_queue_m3_family.sh",
    "ft_queue_m3_time.sh",
)
DRIVER_NAMES = ("ft_01_lora_esmc600m.py", "ft_02_fullft_esmc300m.py", "ft_03_multitask_ordinal.py")
EXCL = "data/processed/study_b_d179y_exclusion.csv"
SEEDS = (42, 43, 44)
CELLS = (
    ("Klebsiella pneumoniae", "meropenem", "klebsiella-pneumoniae-meropenem"),
    ("Klebsiella pneumoniae", "piperacillin/tazobactam", "klebsiella-pneumoniae-piperacillin-tazobactam"),
    ("Escherichia coli", "aztreonam", "escherichia-coli-aztreonam"),
    ("Escherichia coli", "ceftazidime", "escherichia-coli-ceftazidime"),
    ("Klebsiella pneumoniae", "ertapenem", "klebsiella-pneumoniae-ertapenem"),
)
QUEUES = {
    "win_family": ("ft_queue_family.sh", "win", "family"),
    "win_time": ("ft_queue_time.sh", "win", "time"),
    "m3_family": ("ft_queue_m3_family.sh", "m3", "family"),
    "m3_time": ("ft_queue_m3_time.sh", "m3", "time"),
}
RANDOM_TREES = (
    "results/ft01",
    "results/ft02",
    "results/ft03",
    "results/ft_tier1",
    "results/ft_tier4",
    "models/ft01",
    "models/ft02",
    "models/ft03",
    "models/ft_tier1",
    "models/ft_tier4",
)

# Fake tier driver: per-fold artifact contract + --ckpt-dir write + argv record.
FAKE_DRIVER = r'''
"""Fake tier driver for fold-queue reliability tests (writes fold artifacts)."""
import json
import os
import sys
import time
from pathlib import Path

argv = sys.argv
args = argv[1:]
runs = Path(os.environ["FAKE_RUNS"])
with runs.open("a") as fh:
    fh.write(json.dumps(argv) + "\n")


def opt(name):
    return args[args.index(name) + 1] if name in args else None


out_s = opt("--out-dir")
fold = opt("--outer-fold")
ckpt_s = opt("--ckpt-dir")
if not out_s or not fold or not ckpt_s:
    sys.exit("fake driver: --out-dir/--outer-fold/--ckpt-dir are required")
if fold not in ("family", "time"):
    sys.exit("fake driver: unexpected --outer-fold %r" % fold)
if opt("--exclude-alleles") != "data/processed/study_b_d179y_exclusion.csv":
    sys.exit("fake driver: --exclude-alleles must be the study_b D179Y CSV")
out = Path(out_s)
out.mkdir(parents=True, exist_ok=True)

gate = os.environ.get("FAKE_GATE")
if gate:
    deadline = time.time() + float(os.environ.get("FAKE_GATE_SECS", "120"))
    while not Path(gate).exists() and time.time() < deadline:
        time.sleep(0.02)

mode = os.environ.get("FAKE_MODE", "ok")
if mode == "fail":
    sys.exit(3)
if mode == "missing":
    sys.exit(0)  # rc=0 and writes nothing -> lying driver
cdir = Path(ckpt_s)
cdir.mkdir(parents=True, exist_ok=True)
(cdir / ("ckpt_%s.txt" % fold)).write_text("fake ckpt\n")
# NO_DATA modes mirror the real drivers: every cell unevaluable -> 1-byte
# preds (empty DataFrame to_csv = "\n") + metrics rows status=NO_DATA.
nodata = os.environ.get("FAKE_NO_DATA_ALL") == "1"
slugs = os.environ.get("FAKE_NO_DATA_SLUGS", "")
if slugs and any(s and s in out_s for s in slugs.split(",")):
    nodata = True
if nodata:
    (out / ("preds_%s.csv" % fold)).write_text("\n")
    (out / ("metrics_%s.csv" % fold)).write_text(
        "outer_fold,seed,species,drug,model,mode,status\n"
        "%s,%s,Klebsiella pneumoniae,meropenem,esmc-600m,lora,NO_DATA\n" % (fold, opt("--seeds"))
    )
elif os.environ.get("FAKE_EMPTY_PREDS") == "1":
    # the production blocker: 1-byte preds but metrics claim OK — not NO_DATA
    (out / ("preds_%s.csv" % fold)).write_text("\n")
    (out / ("metrics_%s.csv" % fold)).write_text(
        "outer_fold,seed,species,drug,model,mode,status\n"
        "%s,%s,Klebsiella pneumoniae,meropenem,esmc-600m,lora,OK\n" % (fold, opt("--seeds"))
    )
else:
    if os.environ.get("FAKE_NO_PREDS") != "1":
        (out / ("preds_%s.csv" % fold)).write_text("id,pred\n1,0.5\n")
    metrics = "" if mode == "empty" else "species,drug,auroc\nKp,mero,0.5\n"
    (out / ("metrics_%s.csv" % fold)).write_text(metrics)
'''


def expected_jobs(kind: str, fold: str) -> list[tuple[str, list[str]]]:
    """Exact (job-name, argv) inventory a queue must launch, in order."""
    jobs: list[tuple[str, list[str]]] = []
    if kind == "win":
        for seed in SEEDS:
            jobs.append(
                (
                    f"ft03_s{seed}",
                    [
                        "scripts/ft_03_multitask_ordinal.py",
                        "--seeds", str(seed),
                        "--outer-fold", fold,
                        "--exclude-alleles", EXCL,
                        "--extra-drugs", "ceftazidime/avibactam",
                        "--out-dir", f"results/ft03_{fold}/s{seed}",
                        "--ckpt-dir", f"models/ft03_{fold}",
                    ],
                )
            )
        for sp, dr, slug in CELLS:
            for seed in SEEDS:
                jobs.append(
                    (
                        f"ft01_{slug}_s{seed}",
                        [
                            "scripts/ft_01_lora_esmc600m.py",
                            "--seeds", str(seed),
                            "--outer-fold", fold,
                            "--species", sp,
                            "--drugs", dr,
                            "--exclude-alleles", EXCL,
                            "--confirm-lora-targets",
                            "--out-dir", f"results/ft01_{fold}/{slug}/s{seed}",
                            "--ckpt-dir", f"models/ft01_{fold}",
                        ],
                    )
                )
        for sp, dr, slug in CELLS:
            for seed in SEEDS:
                jobs.append(
                    (
                        f"ft02_{slug}_s{seed}",
                        [
                            "scripts/ft_02_fullft_esmc300m.py",
                            "--seeds", str(seed),
                            "--outer-fold", fold,
                            "--species", sp,
                            "--drugs", dr,
                            "--exclude-alleles", EXCL,
                            "--no-save-backbone",
                            "--out-dir", f"results/ft02_{fold}/{slug}/s{seed}",
                            "--ckpt-dir", f"models/ft02_{fold}",
                        ],
                    )
                )
        return jobs
    for sp, dr, slug in CELLS:
        for seed in SEEDS:
            jobs.append(
                (
                    f"ftt1_{slug}_s{seed}",
                    [
                        "scripts/ft_02_fullft_esmc300m.py",
                        "--seeds", str(seed),
                        "--outer-fold", fold,
                        "--species", sp,
                        "--drugs", dr,
                        "--exclude-alleles", EXCL,
                        "--frozen-head-only",
                        "--model", "esmc-600m",
                        "--no-save-backbone",
                        "--out-dir", f"results/ft_tier1_{fold}/{slug}/s{seed}",
                        "--ckpt-dir", f"models/ft_tier1_{fold}",
                    ],
                )
            )
    for sp, dr, slug in CELLS:
        for seed in SEEDS:
            jobs.append(
                (
                    f"ftt4_{slug}_s{seed}",
                    [
                        "scripts/ft_02_fullft_esmc300m.py",
                        "--seeds", str(seed),
                        "--outer-fold", fold,
                        "--species", sp,
                        "--drugs", dr,
                        "--exclude-alleles", EXCL,
                        "--full-finetune",
                        "--model", "esmc-600m",
                        "--no-save-backbone",
                        "--batch-size", "16",
                        "--grad-accum", "1",
                        "--compile",
                        "--out-dir", f"results/ft_tier4_{fold}/{slug}/s{seed}",
                        "--ckpt-dir", f"models/ft_tier4_{fold}",
                    ],
                )
            )
    return jobs


def opt_of(argv: list[str], flag: str) -> str:
    return argv[argv.index(flag) + 1]


def queue_names(kind: str, fold: str) -> tuple[str, str, str]:
    """(queue script name, QUEUE_NAME, done-markdir) for a queue."""
    prefix = "ft_queue" if kind == "win" else "ft_queue_m3"
    return f"{prefix}_{fold}.sh", f"{prefix}_{fold}", f"logs/{prefix}_{fold}_done"


@pytest.fixture
def repo(tmp_path):
    """Tmp repo layout with the real queue scripts + fake drivers/inputs."""
    root = tmp_path / "repo"
    (root / "experiments").mkdir(parents=True)
    (root / "scripts").mkdir()
    (root / "logs").mkdir()
    for name in SCRIPT_NAMES:
        shutil.copy(EXPERIMENTS / name, root / "experiments" / name)
    for name in DRIVER_NAMES:
        (root / "scripts" / name).write_text(FAKE_DRIVER)
    inputs = {
        EXCL: "allele\nKPC-2\n",
        "data/processed/splits/family.npz": "npz\n",
        "data/processed/splits/time.npz": "npz\n",
        "data/processed/allele_seqs.fa": ">a\nM\n",
        "data/processed/amrfinder_variants.csv": "g,a\n",
        "data/processed/audit_v3/g1_counts_with_clones.csv": "cell,n\n",
        "data/processed/audit_v3/labels_genome_drug.csv": "g,sp,dr,y\n",
    }
    for rel, content in inputs.items():
        path = root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)
    for stem in ("ft01", "ft02", "ft03", "ft_tier1", "ft_tier4"):
        (root / "results" / stem).mkdir(parents=True)
        (root / "results" / stem / "metrics_random.csv").write_text("sentinel\n")
        (root / "models" / stem).mkdir(parents=True)
        (root / "models" / stem / "ckpt_random.txt").write_text("sentinel\n")
    return root


# 2026-11-04 事故根因：pre-push 钩子注入 GIT_DIR（推送临时 worktree），os.environ.copy()
# 继承后传给夹具临时 repo 里跑的 autopilot，其 harvest 段 git add/commit 命中外部真实仓库
# ——必须清掉全部 GIT 定位变量，否则夹具子进程的 git 能改写仓库外的 git 状态。
GIT_ENV_VARS = (
    "GIT_DIR",
    "GIT_WORK_TREE",
    "GIT_INDEX_FILE",
    "GIT_OBJECT_DIRECTORY",
    "GIT_PREFIX",
    "GIT_INTERNAL_SUPERPARAMS",
)


def queue_env(root: Path, **extra) -> dict:
    env = os.environ.copy()
    env.update(
        {
            "CONDA_DEFAULT_ENV": "test",  # skip the conda activate block
            "PYTHON": sys.executable,
            "AMR_LOCK_MODE": "mkdir",  # pin the no-flock fallback (stable on CI too)
            "FAKE_RUNS": str(root / "logs" / "fake_runs.txt"),
        }
    )
    env.update(extra)
    # 清洗放在最后（连 extra 也覆盖）：夹具子进程永远看不到外部仓库的 GIT 定位。
    for name in GIT_ENV_VARS:
        env.pop(name, None)
    return env


# Tools a queue needs for dry-run string work (fq_slug = tr/sed) and shell
# plumbing — deliberately WITHOUT any python, to simulate m4air/CI boxes where
# neither conda nor a PATH python exists.
MIN_BIN_TOOLS = ("bash", "dirname", "tr", "sed", "cat", "mkdir", "rm", "date", "tee")


def minimal_env(root: Path, **extra) -> dict:
    """Env with no conda (empty HOME) and no python anywhere on PATH."""
    tmp = root.parent
    bin_dir = tmp / "minbin"
    bin_dir.mkdir(parents=True, exist_ok=True)
    for tool in MIN_BIN_TOOLS:
        src = shutil.which(tool)
        assert src, f"host lacks {tool}"
        link = bin_dir / tool
        if not link.exists():
            link.symlink_to(src)
    home = tmp / "home"  # empty: no ~/miniforge3
    home.mkdir(parents=True, exist_ok=True)
    env = {
        "PATH": str(bin_dir),
        "HOME": str(home),
        "FAKE_RUNS": str(root / "logs" / "fake_runs.txt"),
        "AMR_LOCK_MODE": "mkdir",
    }
    env.update(extra)
    return env


def make_repo_venv_stub(root: Path) -> Path:
    """A repo .venv/bin/python fallback (never executed by dry-run)."""
    stub = root / ".venv" / "bin" / "python"
    stub.parent.mkdir(parents=True, exist_ok=True)
    stub.write_text("#!/bin/sh\necho fake-python\nexit 0\n")
    stub.chmod(0o755)
    return stub


def run_script(root: Path, script: str, env: dict, timeout: int = 300, args: tuple = ()):
    return subprocess.run(
        ["bash", str(root / "experiments" / script), *args],
        cwd=root,
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout,
    )


def start_script(root: Path, script: str, env: dict, log_name: str):
    log = (root / "logs" / log_name).open("w")
    proc = subprocess.Popen(
        ["bash", str(root / "experiments" / script)],
        cwd=root,
        env=env,
        stdout=log,
        stderr=subprocess.STDOUT,
        start_new_session=True,
    )
    return proc, log


def wait_for(pred, timeout: float = 30.0) -> bool:
    """Poll a deterministic readiness condition (never a bare sleep race)."""
    deadline = time.time() + timeout
    while time.time() < deadline:
        if pred():
            return True
        time.sleep(0.02)
    return False


def kill_group(proc: subprocess.Popen) -> None:
    if proc.poll() is None:
        try:
            os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
        except (ProcessLookupError, PermissionError):
            pass
    try:
        proc.wait(timeout=10)
    except subprocess.TimeoutExpired:
        pass


def runs(root: Path) -> list[list[str]]:
    path = root / "logs" / "fake_runs.txt"
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def tree_state(root: Path, trees=RANDOM_TREES) -> dict:
    state = {}
    for tree in trees:
        base = root / tree
        if base.exists():
            for f in sorted(base.rglob("*")):
                if f.is_file():
                    state[str(f.relative_to(root))] = f.read_bytes()
    return state


def full_state(root: Path) -> dict:
    """Every file and directory under root (catches even empty-dir writes)."""
    state = {}
    for p in sorted(root.rglob("*")):
        rel = str(p.relative_to(root))
        if "__pycache__" in rel.split(os.sep):
            continue
        state[rel] = p.read_bytes() if p.is_file() else b"<dir>"
    return state


def merged_outputs(kind: str, fold: str) -> list[Path]:
    stems = ["ft03", "ft01", "ft02"] if kind == "win" else ["ft_tier1", "ft_tier4"]
    paths = []
    for stem in stems:
        for name in (f"metrics_{fold}.csv", f"preds_{fold}.csv"):
            paths.append(Path("results") / f"{stem}_{fold}" / name)
    return paths


# ---------------------------------------------------------------- commands


@pytest.mark.parametrize("queue", sorted(QUEUES))
def test_help_documents_fold_paths_and_dry_run(repo, queue):
    script, kind, fold = QUEUES[queue]
    _, queue_name, markdir = queue_names(kind, fold)
    res = run_script(repo, script, queue_env(repo), args=("--help",))
    assert res.returncode == 0, res.stdout + res.stderr
    out = res.stdout
    assert f"--outer-fold {fold}" in out
    assert f"--exclude-alleles {EXCL}" in out
    assert "--dry-run" in out and "DRY_RUN=1" in out
    assert f"logs/{queue_name}_done" in out
    assert f"logs/{queue_name}.lock" in out
    assert "ALL DONE" in out
    assert markdir.startswith("logs/")


@pytest.mark.parametrize("queue", ["win_family", "win_time"])
def test_win_queue_exact_fold_commands(repo, queue):
    pytest.importorskip("pandas")
    script, kind, fold = QUEUES[queue]
    _, queue_name, markdir = queue_names(kind, fold)
    before = tree_state(repo)
    res = run_script(repo, script, queue_env(repo))
    assert res.returncode == 0, res.stdout + res.stderr
    assert res.stderr == ""  # a clean run must not whisper errors on stderr
    expected = expected_jobs(kind, fold)
    assert runs(repo) == [argv for _, argv in expected]
    log = (repo / "logs" / f"{queue_name}_driver.log").read_text()
    for name, _ in expected:
        assert (repo / markdir / f"{name}.done").exists(), name
    assert log.count("[queue] SKIP") == 0
    assert "[queue] ALL DONE" in log
    for rel in merged_outputs(kind, fold):
        path = repo / rel
        assert path.exists() and path.stat().st_size > 0, rel
    # ft03 keeps the 19-head structure and one process per seed
    ft03 = [argv for name, argv in expected if name.startswith("ft03_")]
    assert len(ft03) == 3
    for argv in ft03:
        assert opt_of(argv, "--extra-drugs") == "ceftazidime/avibactam"
        assert opt_of(argv, "--seeds") in {"42", "43", "44"}
        assert opt_of(argv, "--ckpt-dir") == f"models/ft03_{fold}"
    # nothing may land in the random trees
    assert tree_state(repo) == before


@pytest.mark.parametrize("queue", ["m3_family", "m3_time"])
def test_m3_queue_exact_fold_commands(repo, queue):
    pytest.importorskip("pandas")
    script, kind, fold = QUEUES[queue]
    _, queue_name, markdir = queue_names(kind, fold)
    before = tree_state(repo)
    res = run_script(repo, script, queue_env(repo))
    assert res.returncode == 0, res.stdout + res.stderr
    assert res.stderr == ""  # a clean run must not whisper errors on stderr
    expected = expected_jobs(kind, fold)
    assert runs(repo) == [argv for _, argv in expected]
    log = (repo / "logs" / f"{queue_name}_driver.log").read_text()
    for name, _ in expected:
        assert (repo / markdir / f"{name}.done").exists(), name
    assert "[queue] ALL DONE" in log
    for rel in merged_outputs(kind, fold):
        path = repo / rel
        assert path.exists() and path.stat().st_size > 0, rel
    tier1 = [argv for name, argv in expected if name.startswith("ftt1_")]
    tier4 = [argv for name, argv in expected if name.startswith("ftt4_")]
    assert len(tier1) == 15 and len(tier4) == 15
    for argv in tier1:
        assert "--frozen-head-only" in argv and "--full-finetune" not in argv
        assert opt_of(argv, "--model") == "esmc-600m"
        assert opt_of(argv, "--ckpt-dir") == f"models/ft_tier1_{fold}"
    for argv in tier4:
        assert "--full-finetune" in argv and "--compile" in argv
        assert opt_of(argv, "--model") == "esmc-600m"
        assert opt_of(argv, "--batch-size") == "16"
        assert opt_of(argv, "--grad-accum") == "1"
        assert opt_of(argv, "--ckpt-dir") == f"models/ft_tier4_{fold}"
    assert tree_state(repo) == before


def test_random_and_cross_fold_isolation_all_queues(repo):
    pytest.importorskip("pandas")
    before = tree_state(repo)
    for queue in ("win_family", "m3_time", "win_time", "m3_family"):
        script, kind, fold = QUEUES[queue]
        res = run_script(repo, script, queue_env(repo))
        assert res.returncode == 0, queue + res.stdout + res.stderr
    assert tree_state(repo) == before  # random results/models byte-identical
    for argv in runs(repo):
        out_dir = opt_of(argv, "--out-dir")
        ckpt_dir = opt_of(argv, "--ckpt-dir")
        stem = out_dir.split("/")[1]
        fold = opt_of(argv, "--outer-fold")
        assert stem.endswith("_" + fold), argv
        assert out_dir.startswith(f"results/{stem}/"), argv
        assert ckpt_dir == f"models/{stem}", argv
        assert "/" not in ckpt_dir.removeprefix("models/")
    # family run must not create time trees and vice versa
    for tree in ("results/ft01_family", "results/ft02_time", "models/ft_tier1_time"):
        assert (repo / tree).exists(), tree
    assert not (repo / "results/ft03_genome_clonal").exists()


# ---------------------------------------------------------------- done markers


@pytest.mark.parametrize("queue", ["win_family", "m3_family"])
@pytest.mark.parametrize("artifact_state", ["missing", "empty"])
def test_stale_done_marker_reruns(repo, queue, artifact_state):
    pytest.importorskip("pandas")
    script, kind, fold = QUEUES[queue]
    _, queue_name, markdir = queue_names(kind, fold)
    expected = expected_jobs(kind, fold)
    name, argv = expected[0]
    artifact = repo / opt_of(argv, "--out-dir") / f"metrics_{fold}.csv"
    markdir_path = repo / markdir
    markdir_path.mkdir(parents=True, exist_ok=True)
    (markdir_path / f"{name}.done").write_text("")
    if artifact_state == "empty":
        artifact.parent.mkdir(parents=True)
        artifact.write_text("")
    res = run_script(repo, script, queue_env(repo))
    assert res.returncode == 0, res.stdout + res.stderr
    assert runs(repo)[0] == argv  # the stale job really reran
    assert len(runs(repo)) == len(expected)
    assert artifact.exists() and artifact.stat().st_size > 0
    assert (markdir_path / f"{name}.done").exists()
    log = (repo / "logs" / f"{queue_name}_driver.log").read_text()
    assert f"STALE {name}" in log
    assert "[queue] ALL DONE" in log


@pytest.mark.parametrize(
    "mode,fail_msg",
    [("missing", "done marker NOT written"), ("empty", "done marker NOT written"), ("fail", "queue stopped")],
)
def test_lying_or_failing_driver_never_gets_marker(repo, mode, fail_msg):
    script, kind, fold = QUEUES["win_time"]
    _, queue_name, markdir = queue_names(kind, fold)
    res = run_script(repo, script, queue_env(repo, FAKE_MODE=mode))
    assert res.returncode != 0
    assert len(runs(repo)) == 1  # fail-stop: the next job never started
    log = (repo / "logs" / f"{queue_name}_driver.log").read_text()
    assert fail_msg in log
    assert "queue stopped" in log
    assert not list((repo / markdir).glob("*.done"))
    assert "[queue] ALL DONE" not in log


def test_valid_markers_skip_without_rerun(repo):
    pytest.importorskip("pandas")
    script, kind, fold = QUEUES["m3_time"]
    _, queue_name, markdir = queue_names(kind, fold)
    expected = expected_jobs(kind, fold)
    markdir_path = repo / markdir
    markdir_path.mkdir(parents=True, exist_ok=True)
    for name, argv in expected:
        out = repo / opt_of(argv, "--out-dir")
        out.mkdir(parents=True, exist_ok=True)
        (out / f"metrics_{fold}.csv").write_text("species,drug,auroc\nKp,mero,0.5\n")
        (out / f"preds_{fold}.csv").write_text("id,pred\n1,0.5\n")
        (markdir_path / f"{name}.done").write_text("")
    res = run_script(repo, script, queue_env(repo))
    assert res.returncode == 0, res.stdout + res.stderr
    assert runs(repo) == []  # verified marker + non-empty artifact = skip
    log = (repo / "logs" / f"{queue_name}_driver.log").read_text()
    assert log.count("[queue] SKIP") == len(expected)
    assert "[queue] ALL DONE" in log
    for rel in merged_outputs(kind, fold):
        assert (repo / rel).exists() and (repo / rel).stat().st_size > 0, rel


# ---------------------------------------------------------------- merge guards


@pytest.mark.parametrize("queue", ["win_family", "m3_family"])
def test_merge_empty_glob_fail_closed(repo, queue):
    pytest.importorskip("pandas")
    script, kind, fold = QUEUES[queue]
    _, queue_name, markdir = queue_names(kind, fold)
    res = run_script(repo, script, queue_env(repo, FAKE_NO_PREDS="1"))
    assert res.returncode != 0
    assert "empty glob" in res.stderr
    log = (repo / "logs" / f"{queue_name}_driver.log").read_text()
    assert "MERGE FAILED" in log
    assert "[queue] ALL DONE" not in log
    # jobs finished and hold markers — but a done marker is never completion
    assert list((repo / markdir).glob("*.done"))
    first_stem = "ft03" if kind == "win" else "ft_tier1"
    assert (repo / "results" / f"{first_stem}_{fold}" / f"metrics_{fold}.csv").exists()
    assert not (repo / "results" / f"{first_stem}_{fold}" / f"preds_{fold}.csv").exists()


# ------------------------------------------------ merge evidenced NO_DATA

# Standard prediction columns the real drivers emit (scripts/ft_01|ft_02|ft_03
# pred_rows) — the all-NO_DATA header-only merged table must carry exactly these.
PRED_HEADER = (
    "outer_fold,seed,species,drug,genome_id,group_id,carries_excluded_allele,y_true,y_prob"
)


@pytest.mark.parametrize("queue", ["win_family", "m3_time"])
def test_merge_all_nodata_preds_header_only_and_all_done(repo, queue):
    """Production bug: every job Kp-not-evaluable -> 1-byte preds_<fold>.csv
    crashed the merge (EmptyDataError) and blocked ALL DONE. With evidenced
    NO_DATA the merge must succeed, print count+paths, and emit a header-only
    standard-column preds table — never a 1-byte file."""
    pytest.importorskip("pandas")
    script, kind, fold = QUEUES[queue]
    _, queue_name, markdir = queue_names(kind, fold)
    expected = expected_jobs(kind, fold)
    res = run_script(repo, script, queue_env(repo, FAKE_NO_DATA_ALL="1"))
    assert res.returncode == 0, res.stdout + res.stderr
    assert res.stderr == ""
    log = (repo / "logs" / f"{queue_name}_driver.log").read_text()
    assert "[queue] ALL DONE" in log
    assert len(list((repo / markdir).glob("*.done"))) == len(expected)
    n_roots = 3 if kind == "win" else 2
    assert res.stdout.count("[merge] NO_DATA preds excluded") == n_roots
    for rel in merged_outputs(kind, fold):
        path = repo / rel
        assert path.exists() and path.stat().st_size > 0, rel
        if rel.name == f"preds_{fold}.csv":
            assert path.stat().st_size > 1, f"{rel} must not be the 1-byte empty frame"
            assert path.read_text().splitlines() == [PRED_HEADER], rel
        else:
            assert "NO_DATA" in path.read_text(), rel  # metrics rows survive
    # count + every legal-NO_DATA preds path was printed
    nodata_lines = [ln for ln in res.stdout.splitlines() if ln.startswith("[merge]   NO_DATA ")]
    assert len(nodata_lines) == len(expected)  # one preds file per job


def test_merge_nodata_mixed_with_normal_preds(repo):
    """NO_DATA cells mixed with normal preds: NO_DATA files contribute no rows
    (count+paths printed), normal preds concat as usual, ALL DONE prints."""
    pd = pytest.importorskip("pandas")
    script, kind, fold = QUEUES["win_family"]  # ft03 (no slug) + ft01/ft02 slugs
    _, queue_name, _markdir = queue_names(kind, fold)
    slug = "klebsiella-pneumoniae-meropenem"
    res = run_script(repo, script, queue_env(repo, FAKE_NO_DATA_SLUGS=slug))
    assert res.returncode == 0, res.stdout + res.stderr
    assert res.stderr == ""
    assert "[queue] ALL DONE" in (repo / "logs" / f"{queue_name}_driver.log").read_text()
    assert res.stdout.count("[merge] NO_DATA preds excluded from results/ft01_family/") == 1
    assert res.stdout.count("[merge] NO_DATA preds excluded from results/ft02_family/") == 1
    assert "results/ft03_family" not in "".join(
        ln for ln in res.stdout.splitlines() if ln.startswith("[merge] NO_DATA")
    )
    nodata_lines = [ln for ln in res.stdout.splitlines() if ln.startswith("[merge]   NO_DATA ")]
    assert len(nodata_lines) == 6  # 3 seeds x (ft01 + ft02) for the one slug
    assert all(slug in ln for ln in nodata_lines)
    for stem, expect_rows in (("ft03", 3), ("ft01", 12), ("ft02", 12)):
        preds = repo / "results" / f"{stem}_{fold}" / f"preds_{fold}.csv"
        df = pd.read_csv(preds)
        assert len(df) == expect_rows, stem  # NO_DATA files contribute no rows
        assert list(df.columns) == ["id", "pred"], stem  # only normal preds concat


@pytest.mark.parametrize("queue", ["win_family", "m3_time"])
def test_merge_empty_preds_with_ok_metrics_fail_closed(repo, queue):
    """1-byte preds + metrics status=OK is NOT NO_DATA evidence: the merge
    must fail non-zero and withhold ALL DONE (the ft01/ft02_family blocker)."""
    script, kind, fold = QUEUES[queue]
    _, queue_name, markdir = queue_names(kind, fold)
    res = run_script(repo, script, queue_env(repo, FAKE_EMPTY_PREDS="1"))
    assert res.returncode != 0
    assert "1-byte preds" in res.stderr and "not all NO_DATA" in res.stderr
    log = (repo / "logs" / f"{queue_name}_driver.log").read_text()
    assert "MERGE FAILED" in log
    assert "[queue] ALL DONE" not in log
    # training jobs themselves succeeded and hold markers — merge is the gate
    assert list((repo / markdir).glob("*.done"))


# ---------------------------------------------------------------- input guards


@pytest.mark.parametrize("how", ["normal", "dry-run"])
def test_missing_input_fails_closed(repo, how):
    (repo / EXCL).unlink()
    args = ("--dry-run",) if how == "dry-run" else ()
    res = run_script(repo, "ft_queue_family.sh", queue_env(repo), args=args)
    assert res.returncode != 0
    assert "MISSING input" in res.stderr
    assert "input validation FAILED" in res.stderr
    assert runs(repo) == []
    assert not list((repo / "logs" / "ft_queue_family_done").glob("*.done"))
    assert not (repo / "logs" / "ft_queue_family_driver.log").exists()


# ---------------------------------------------------------------- dry-run


@pytest.mark.parametrize("queue", sorted(QUEUES))
@pytest.mark.parametrize("how", ["flag", "env"])
def test_dry_run_zero_side_effects(repo, queue, how):
    script, kind, fold = QUEUES[queue]
    _, queue_name, _markdir = queue_names(kind, fold)
    expected = expected_jobs(kind, fold)
    before = full_state(repo)
    env = queue_env(repo)
    args: tuple = ()
    if how == "flag":
        args = ("--dry-run",)
    else:
        env["DRY_RUN"] = "1"
    res = run_script(repo, script, env, args=args)
    assert res.returncode == 0, res.stdout + res.stderr
    assert res.stderr == ""  # exit 0 with stderr errors is never "success"
    out = res.stdout
    assert out.count("[dry-run] WOULD RUN") == len(expected)
    assert f"--outer-fold {fold}" in out
    assert f"--exclude-alleles {EXCL}" in out
    assert f"metrics_{fold}.csv" in out  # artifact + merge plan
    assert f"logs/{queue_name}_done" in out
    _, argv0 = expected[0]
    assert opt_of(argv0, "--ckpt-dir") in out
    assert "[queue] DRY-RUN OK" in out
    assert "ALL DONE" not in out  # never the harvest/completion trigger
    assert runs(repo) == []
    assert full_state(repo) == before  # no marker, no lock, no log, no dir


# ---------------------------------------------------------------- locks


def test_lock_exclusive_within_queue_independent_across_folds(repo):
    pytest.importorskip("pandas")
    gate = repo / "logs" / "release_gate"
    env = queue_env(repo, FAKE_GATE=str(gate), FAKE_GATE_SECS="120")
    holder, holder_log = start_script(repo, "ft_queue_family.sh", env, "holder.out")
    try:
        assert wait_for(lambda: len(runs(repo)) >= 1), "holder never started a job"
        lockdir = repo / "logs" / "ft_queue_family.lock.d"
        assert (lockdir / "pid").read_text().strip().isdigit()
        # same queue -> mutual exclusion
        res = run_script(repo, "ft_queue_family.sh", queue_env(repo))
        assert res.returncode != 0
        out = res.stdout + res.stderr + (repo / "logs" / "ft_queue_family_driver.log").read_text()
        assert "LOCK held" in out
        assert len(runs(repo)) == 1  # contender launched nothing
        # other fold -> independent lock, completes while family still holds
        res2 = run_script(repo, "ft_queue_time.sh", queue_env(repo))
        assert res2.returncode == 0, res2.stdout + res2.stderr
        assert (lockdir / "pid").exists()  # family lock untouched by the time queue
        assert "[queue] ALL DONE" in (repo / "logs" / "ft_queue_time_driver.log").read_text()
        assert len(list((repo / "logs" / "ft_queue_time_done").glob("*.done"))) == 33
    finally:
        gate.touch()
        try:
            holder.wait(timeout=240)
        except subprocess.TimeoutExpired:
            kill_group(holder)
        holder_log.close()
    assert holder.returncode == 0
    assert "[queue] ALL DONE" in (repo / "logs" / "ft_queue_family_driver.log").read_text()
    assert len(runs(repo)) == 33 + 33


def test_stale_lock_stolen_from_dead_owner(repo):
    pytest.importorskip("pandas")
    gate = repo / "logs" / "release_gate"
    env = queue_env(repo, FAKE_GATE=str(gate), FAKE_GATE_SECS="120")
    holder, holder_log = start_script(repo, "ft_queue_m3_time.sh", env, "holder.out")
    try:
        assert wait_for(lambda: len(runs(repo)) >= 1), "holder never started a job"
        lockdir = repo / "logs" / "ft_queue_m3_time.lock.d"
        assert (lockdir / "pid").read_text().strip().isdigit()
        kill_group(holder)  # crash: trap never runs, lock dir stays behind
        holder_log.close()
        assert lockdir.exists()
        res = run_script(repo, "ft_queue_m3_time.sh", queue_env(repo))
        assert res.returncode == 0, res.stdout + res.stderr
        out = res.stdout + res.stderr + (repo / "logs" / "ft_queue_m3_time_driver.log").read_text()
        assert "stale lock" in out
        assert "[queue] ALL DONE" in out
    finally:
        gate.touch()


# ---------------------------------------------------------------- slugs


@pytest.mark.parametrize(
    "sp,dr,slug",
    [
        ("Klebsiella pneumoniae", "meropenem", "klebsiella-pneumoniae-meropenem"),
        (
            "Klebsiella pneumoniae",
            "piperacillin/tazobactam",
            "klebsiella-pneumoniae-piperacillin-tazobactam",
        ),
        ("Escherichia coli", "ceftazidime", "escherichia-coli-ceftazidime"),
        ("Foo!", "bar?", "foo-bar"),
        ("  X  ", " Y ", "x-y"),
    ],
)
def test_fq_slug_matches_historical_python(sp, dr, slug):
    lib = EXPERIMENTS / "ft_queue_fold_lib.sh"
    res = subprocess.run(
        ["bash", "-c", 'source "$1"; fq_slug "$2" "$3"', "bash", str(lib), sp, dr],
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert res.returncode == 0, res.stderr
    assert res.stderr == ""
    assert res.stdout.strip() == slug


def test_queue_scripts_never_call_py_c_for_slug():
    lib = (EXPERIMENTS / "ft_queue_fold_lib.sh").read_text()
    assert "fq_slug()" in lib
    assert '"$PY" -c' not in lib and "$PY -c" not in lib
    for name in ("ft_queue_family.sh", "ft_queue_time.sh", "ft_queue_m3_family.sh", "ft_queue_m3_time.sh"):
        text = (EXPERIMENTS / name).read_text()
        assert '"$PY" -c' not in text, name
        assert "$PY -c" not in text, name
        assert "re.sub" not in text, name
        assert "fq_slug" in text, name


# ---------------------------------------------------------------- interpreter resolution


@pytest.mark.parametrize("queue", sorted(QUEUES))
def test_dry_run_without_conda_or_path_python_uses_repo_venv(repo, queue):
    """m4air-style box: no conda, no PATH python — dry-run still works, silently."""
    script, kind, fold = QUEUES[queue]
    _, queue_name, _markdir = queue_names(kind, fold)
    expected = expected_jobs(kind, fold)
    make_repo_venv_stub(repo)
    before = full_state(repo)
    res = run_script(repo, script, minimal_env(repo), args=("--dry-run",))
    assert res.returncode == 0, res.stdout + res.stderr
    assert res.stderr == ""  # no conda noise, no "command not found"
    out = res.stdout
    assert out.count("[dry-run] WOULD RUN") == len(expected)
    assert "interpreter=.venv/bin/python" in out
    assert f"--outer-fold {fold}" in out
    # slugs are computed without any interpreter
    assert "klebsiella-pneumoniae-piperacillin-tazobactam" in out
    assert "[queue] DRY-RUN OK" in out
    assert "ALL DONE" not in out
    assert runs(repo) == []
    assert full_state(repo) == before


def test_dry_run_without_any_interpreter_fails_closed(repo):
    before = full_state(repo)
    res = run_script(repo, "ft_queue_family.sh", minimal_env(repo), args=("--dry-run",))
    assert res.returncode != 0
    assert "no training interpreter" in res.stderr
    assert "[dry-run] WOULD RUN" not in res.stdout
    assert runs(repo) == []
    assert full_state(repo) == before  # fail-closed still writes nothing


def test_real_run_missing_conda_fails_closed(repo):
    """Real run (no PYTHON) on a box without ~/miniforge3 must die clearly."""
    res = run_script(repo, "ft_queue_time.sh", minimal_env(repo))
    assert res.returncode != 0
    assert "conda init script missing" in res.stderr
    assert runs(repo) == []  # resolved before any job
    assert not (repo / "logs" / "ft_queue_time_driver.log").exists()
    assert not list((repo / "logs" / "ft_queue_time_done").glob("*.done"))
    assert "[queue] ALL DONE" not in res.stdout


@pytest.mark.parametrize("scenario", ["no-path-python", "bad-explicit-python"])
def test_real_run_missing_interpreter_fails_closed(repo, scenario):
    if scenario == "no-path-python":
        env = minimal_env(repo, CONDA_DEFAULT_ENV="test")  # skip conda, no python
    else:
        env = queue_env(repo, PYTHON="/no/such/python")
    res = run_script(repo, "ft_queue_m3_family.sh", env)
    assert res.returncode != 0
    assert "FAIL" in res.stderr
    if scenario == "no-path-python":
        assert "no 'python' on PATH" in res.stderr
    else:
        assert "PYTHON='/no/such/python'" in res.stderr
    assert runs(repo) == []
    assert not list((repo / "logs" / "ft_queue_m3_family_done").glob("*.done"))
    assert "[queue] ALL DONE" not in res.stdout
