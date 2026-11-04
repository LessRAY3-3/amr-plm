"""End-to-end reliability tests for the 2-worker m3max time-fold queue.

The real scheduler (``experiments/ft_worker_m3_time.sh``), the serial queue it
twins (``ft_queue_m3_time.sh``), and their shared lib are copied byte-for-byte
into a tmp repo layout and executed against a fake tier driver, so the lock /
done-marker / fail-stop / fail-closed-merge semantics under test are the
production shell code — only the heavy training commands are faked. No
sleep-races: 2-way concurrency is proven by ready-files written by the fake
drivers while a gate file holds them, and every readiness wait is a polled
condition with a deadline.

Covered: the exact serial-queue task universe and argv (tier1 15 + tier4 15,
tier1 dispatched first, tier4 batch16/grad1/compile untouched), default
MAX_WORKERS=2 with real 2-way overlap (and MAX_WORKERS=1 serial fallback),
shared ``logs/ft_queue_m3_time_done`` marker resume (serial-queue completions
skip; stale markers rerun on a missing/0-byte metrics_time.csv), lock mutual
exclusion in BOTH directions with ``ft_queue_m3_time.sh``'s
``logs/ft_queue_m3_time.lock``, the evidenced-NO_DATA merge contract (header-
only preds + ALL DONE; 1-byte preds with OK metrics and empty globs fail
closed with no ALL DONE), fail-stop with the failing rc surviving the drain,
--dry-run / DRY_RUN=1 with zero side effects, bad MAX_WORKERS failing closed
before any write, --help, and random/family tree isolation.

SKIP_JOBS handoff: the operator-confirmed in-flight exclusion list is never
dispatched (no run, no worker-side artifact/marker check), unknown/duplicate
names fail closed with zero writes, the final merge is gated on the skip
markers (missing -> fail-fast touch-prompt, no merge, no ALL DONE; present ->
merge including the skip job's artifacts), and --dry-run prints the
exclusions prominently while writing nothing.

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
SCRIPT_NAMES = ("ft_queue_fold_lib.sh", "ft_queue_m3_time.sh", "ft_worker_m3_time.sh")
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
WORKER = "ft_worker_m3_time.sh"
SERIAL = "ft_queue_m3_time.sh"
WORKER_DRIVER_LOG = "logs/ft_worker_m3_time_driver.log"
SERIAL_DRIVER_LOG = "logs/ft_queue_m3_time_driver.log"
MARKDIR = "logs/ft_queue_m3_time_done"
LOCKDIR = "logs/ft_queue_m3_time.lock.d"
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

# Fake tier driver: per-fold artifact contract + --ckpt-dir write + argv record
# + optional ready-file/gate for concurrency proofs + failure injection.
FAKE_DRIVER = r'''
"""Fake tier driver for worker-m3-time reliability tests (writes fold artifacts)."""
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

# Ready file BEFORE the gate wait: while the gate is held, the number of ready
# files equals the number of simultaneously running jobs (no sleep races).
ready_dir = os.environ.get("FAKE_READY_DIR")
if ready_dir:
    rd = Path(ready_dir)
    rd.mkdir(parents=True, exist_ok=True)
    (rd / (out_s.replace("/", "_") + ".ready")).write_text(str(os.getpid()))

gate = os.environ.get("FAKE_GATE")
if gate:
    deadline = time.time() + float(os.environ.get("FAKE_GATE_SECS", "120"))
    while not Path(gate).exists() and time.time() < deadline:
        time.sleep(0.02)

fail_match = os.environ.get("FAKE_FAIL_OUT_MATCH")
if fail_match and fail_match in out_s:
    sys.exit(3)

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
if nodata:
    (out / ("preds_%s.csv" % fold)).write_text("\n")
    (out / ("metrics_%s.csv" % fold)).write_text(
        "outer_fold,seed,species,drug,model,mode,status\n"
        "%s,%s,Klebsiella pneumoniae,meropenem,esmc-600m,fullft,NO_DATA\n" % (fold, opt("--seeds"))
    )
elif os.environ.get("FAKE_EMPTY_PREDS") == "1":
    # 1-byte preds but metrics claim OK — NOT NO_DATA evidence
    (out / ("preds_%s.csv" % fold)).write_text("\n")
    (out / ("metrics_%s.csv" % fold)).write_text(
        "outer_fold,seed,species,drug,model,mode,status\n"
        "%s,%s,Klebsiella pneumoniae,meropenem,esmc-600m,fullft,OK\n" % (fold, opt("--seeds"))
    )
else:
    if os.environ.get("FAKE_NO_PREDS") != "1":
        (out / ("preds_%s.csv" % fold)).write_text("id,pred\n1,0.5\n")
    metrics = "" if mode == "empty" else "species,drug,auroc\nKp,mero,0.5\n"
    (out / ("metrics_%s.csv" % fold)).write_text(metrics)
'''


def expected_jobs() -> list[tuple[str, list[str]]]:
    """Exact (job-name, argv) inventory — byte-identical to ft_queue_m3_time.sh."""
    jobs: list[tuple[str, list[str]]] = []
    for tier in (1, 4):
        for sp, dr, slug in CELLS:
            for seed in SEEDS:
                if tier == 1:
                    name = f"ftt1_{slug}_s{seed}"
                    tail = [
                        "--frozen-head-only",
                        "--model", "esmc-600m",
                        "--no-save-backbone",
                        "--out-dir", f"results/ft_tier1_time/{slug}/s{seed}",
                        "--ckpt-dir", "models/ft_tier1_time",
                    ]
                else:
                    name = f"ftt4_{slug}_s{seed}"
                    tail = [
                        "--full-finetune",
                        "--model", "esmc-600m",
                        "--no-save-backbone",
                        "--batch-size", "16",
                        "--grad-accum", "1",
                        "--compile",
                        "--out-dir", f"results/ft_tier4_time/{slug}/s{seed}",
                        "--ckpt-dir", "models/ft_tier4_time",
                    ]
                argv = [
                    "scripts/ft_02_fullft_esmc300m.py",
                    "--seeds", str(seed),
                    "--outer-fold", "time",
                    "--species", sp,
                    "--drugs", dr,
                    "--exclude-alleles", EXCL,
                ] + tail
                jobs.append((name, argv))
    return jobs


def opt_of(argv: list[str], flag: str) -> str:
    return argv[argv.index(flag) + 1]


@pytest.fixture
def repo(tmp_path):
    """Tmp repo layout with the real queue/worker scripts + fake drivers/inputs."""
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


# 2026-11-04 事故根因同 test_queue_reliability.py：pre-push 钩子注入 GIT_DIR，
# os.environ.copy() 继承后子进程 git 会命中仓库外真实仓库——全部 GIT 定位变量必须清掉。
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


def merged_outputs() -> list[Path]:
    paths = []
    for stem in ("ft_tier1", "ft_tier4"):
        for name in ("metrics_time.csv", "preds_time.csv"):
            paths.append(Path("results") / f"{stem}_time" / name)
    return paths


def dispatch_names(root: Path) -> list[str]:
    """Job names in parent-side DISPATCH order (sequential, race-free)."""
    log = (root / WORKER_DRIVER_LOG).read_text()
    return [ln.split()[2] for ln in log.splitlines() if "[worker] DISPATCH " in ln]


def seed_valid_markers(root: Path) -> None:
    """Mark every job done with a non-empty artifact — what a completed
    serial-queue run leaves behind."""
    markdir = root / MARKDIR
    markdir.mkdir(parents=True, exist_ok=True)
    for name, argv in expected_jobs():
        out = root / opt_of(argv, "--out-dir")
        out.mkdir(parents=True, exist_ok=True)
        (out / "metrics_time.csv").write_text("species,drug,auroc\nKp,mero,0.5\n")
        (out / "preds_time.csv").write_text("id,pred\n1,0.5\n")
        (markdir / f"{name}.done").write_text("")


# ---------------------------------------------------------------- help / args


def test_help_documents_shared_lock_markers_and_workers(repo):
    before = full_state(repo)
    res = run_script(repo, WORKER, queue_env(repo), args=("--help",))
    assert res.returncode == 0, res.stdout + res.stderr
    out = res.stdout
    assert "--dry-run" in out and "DRY_RUN=1" in out
    assert "--outer-fold time" in out
    assert f"--exclude-alleles {EXCL}" in out
    assert "logs/ft_queue_m3_time.lock" in out
    assert f"{MARKDIR}" in out
    assert "MAX_WORKERS" in out and "ft_queue_m3_time.sh" in out
    assert "SKIP_JOBS" in out  # handoff env documented in --help
    assert "ALL DONE" in out
    assert full_state(repo) == before  # --help writes nothing


@pytest.mark.parametrize("how", ["flag", "env"])
def test_dry_run_zero_side_effects(repo, how):
    before = full_state(repo)
    env = queue_env(repo)
    args: tuple = ()
    if how == "flag":
        args = ("--dry-run",)
    else:
        env["DRY_RUN"] = "1"
    res = run_script(repo, WORKER, env, args=args)
    assert res.returncode == 0, res.stdout + res.stderr
    assert res.stderr == ""  # exit 0 with stderr errors is never "success"
    out = res.stdout
    assert out.count("[dry-run] WOULD RUN") == len(expected_jobs())  # all 30 commands
    assert "--outer-fold time" in out
    assert f"--exclude-alleles {EXCL}" in out
    assert "metrics_time.csv" in out  # artifact + merge plan
    assert "logs/ft_queue_m3_time_done" in out
    assert "logs/ft_queue_m3_time.lock" in out
    assert "WOULD TAKE LOCK" in out
    assert "max_workers=2" in out
    assert "[queue] DRY-RUN OK" in out
    assert "ALL DONE" not in out  # never the harvest/completion trigger
    assert runs(repo) == []
    assert full_state(repo) == before  # no marker, no lock, no log, no rc dir


@pytest.mark.parametrize("bad", ["0", "abc", "-1"])
def test_bad_max_workers_fails_closed_before_any_write(repo, bad):
    before = full_state(repo)
    res = run_script(repo, WORKER, queue_env(repo, MAX_WORKERS=bad))
    assert res.returncode == 2
    assert "MAX_WORKERS" in res.stderr
    assert runs(repo) == []
    assert full_state(repo) == before


# ---------------------------------------------------------------- task universe


def test_serial_fallback_exact_commands_and_path_isolation(repo):
    """MAX_WORKERS=1 runs the exact serial-queue argv in order (tier1 then
    tier4), applies the fail-closed path guard, and never touches the random
    trees."""
    pytest.importorskip("pandas")
    before = tree_state(repo)
    res = run_script(repo, WORKER, queue_env(repo, MAX_WORKERS="1"))
    assert res.returncode == 0, res.stdout + res.stderr
    assert res.stderr == ""  # a clean run must not whisper errors on stderr
    expected = expected_jobs()
    assert runs(repo) == [argv for _, argv in expected]  # exact order + content
    names = dispatch_names(repo)
    assert names == [name for name, _ in expected]  # tier1 15 first, tier4 15 after
    log = (repo / WORKER_DRIVER_LOG).read_text()
    for name, _ in expected:
        assert (repo / MARKDIR / f"{name}.done").exists(), name
        # one independent log file per job (shared with the serial queue)
        assert (repo / "logs" / f"ft_queue_m3_time_{name}.log").exists(), name
    assert log.count("[queue] SKIP") == 0
    assert "[queue] ALL DONE" in log
    for argv in runs(repo):
        out_dir = opt_of(argv, "--out-dir")
        ckpt_dir = opt_of(argv, "--ckpt-dir")
        fold = opt_of(argv, "--outer-fold")
        stem = out_dir.split("/")[1]
        assert fold == "time"
        assert stem.endswith("_time"), argv
        assert out_dir.startswith(f"results/{stem}/"), argv
        assert ckpt_dir == f"models/{stem}", argv
        assert "/" not in ckpt_dir.removeprefix("models/"), argv
        assert opt_of(argv, "--exclude-alleles") == EXCL
    tier4 = [argv for name, argv in expected if name.startswith("ftt4_")]
    for argv in tier4:
        assert opt_of(argv, "--batch-size") == "16"
        assert opt_of(argv, "--grad-accum") == "1"
        assert "--compile" in argv
    for rel in merged_outputs():
        path = repo / rel
        assert path.exists() and path.stat().st_size > 0, rel
    assert tree_state(repo) == before  # random results/models byte-identical


def test_default_two_worker_run_unique_universe(repo):
    """Default MAX_WORKERS=2: every job runs exactly once, dispatch order is
    still tier1-then-tier4, markers + merge + ALL DONE verified."""
    pytest.importorskip("pandas")
    before = tree_state(repo)
    res = run_script(repo, WORKER, queue_env(repo))
    assert res.returncode == 0, res.stdout + res.stderr
    assert res.stderr == ""
    expected = expected_jobs()
    argvs = runs(repo)
    assert len(argvs) == len(expected) == 30
    assert len({tuple(a) for a in argvs}) == 30  # no job runs twice
    assert {tuple(a) for a in argvs} == {tuple(argv) for _, argv in expected}
    assert dispatch_names(repo) == [name for name, _ in expected]
    log = (repo / WORKER_DRIVER_LOG).read_text()
    assert "max_workers=2" in log
    assert "[queue] ALL DONE" in log
    for name, _ in expected:
        assert (repo / MARKDIR / f"{name}.done").exists(), name
        assert (repo / "logs" / f"ft_queue_m3_time_{name}.log").exists(), name
    for rel in merged_outputs():
        path = repo / rel
        assert path.exists() and path.stat().st_size > 0, rel
    assert tree_state(repo) == before


# ---------------------------------------------------------------- concurrency


def test_two_way_concurrency_via_ready_files(repo):
    """With the gate held, exactly 2 fake jobs are in flight at once — a
    deterministic proof of 2-way dispatch (no sleep race). The two in-flight
    jobs are the first tier1 cell's seeds 42/43."""
    pytest.importorskip("pandas")
    gate = repo / "logs" / "release_gate"
    ready = repo / "logs" / "ready"
    env = queue_env(repo, FAKE_READY_DIR=str(ready), FAKE_GATE=str(gate), FAKE_GATE_SECS="120")
    proc, log = start_script(repo, WORKER, env, "worker.out")
    try:
        assert wait_for(
            lambda: ready.exists() and len(list(ready.glob("*.ready"))) >= 2, 60
        ), "2-way concurrency never observed"
        names = sorted(p.name for p in ready.glob("*.ready"))
        assert len(names) == 2  # gate held: slots cannot free, a 3rd cannot start
        assert names == sorted(
            [
                "results_ft_tier1_time_klebsiella-pneumoniae-meropenem_s42.ready",
                "results_ft_tier1_time_klebsiella-pneumoniae-meropenem_s43.ready",
            ]
        ), names  # tier1 dispatched first
        gate.touch()
        proc.wait(timeout=300)
        assert proc.returncode == 0, proc.returncode
    finally:
        gate.touch()
        if proc.poll() is None:
            kill_group(proc)
        log.close()
    assert "[queue] ALL DONE" in (repo / WORKER_DRIVER_LOG).read_text()
    assert len(runs(repo)) == 30


def test_max_workers_1_never_overlaps(repo):
    """MAX_WORKERS=1 serial fallback: while the gate holds the first job, no
    second job can ever start."""
    pytest.importorskip("pandas")
    gate = repo / "logs" / "release_gate"
    ready = repo / "logs" / "ready"
    env = queue_env(
        repo,
        MAX_WORKERS="1",
        FAKE_READY_DIR=str(ready),
        FAKE_GATE=str(gate),
        FAKE_GATE_SECS="120",
    )
    proc, log = start_script(repo, WORKER, env, "worker_serial.out")
    try:
        assert wait_for(
            lambda: ready.exists() and len(list(ready.glob("*.ready"))) >= 1, 60
        ), "first job never started"
        # MAX_WORKERS=1: the gated job cannot finish, so a second ready file
        # is impossible — assert immediately, deterministically.
        assert len(list(ready.glob("*.ready"))) == 1
        gate.touch()
        proc.wait(timeout=300)
        assert proc.returncode == 0, proc.returncode
    finally:
        gate.touch()
        if proc.poll() is None:
            kill_group(proc)
        log.close()
    assert "[queue] ALL DONE" in (repo / WORKER_DRIVER_LOG).read_text()
    assert len(runs(repo)) == 30


# ---------------------------------------------------------------- done markers


def test_serial_queue_markers_skip_without_rerun(repo):
    """Markers written by the serial ft_queue_m3_time.sh are shared: a fully
    completed serial run means the worker launches zero jobs and still
    merges + ALL DONE."""
    pytest.importorskip("pandas")
    seed_valid_markers(repo)
    res = run_script(repo, WORKER, queue_env(repo))
    assert res.returncode == 0, res.stdout + res.stderr
    assert runs(repo) == []  # verified marker + non-empty metrics_time.csv = skip
    log = (repo / WORKER_DRIVER_LOG).read_text()
    assert log.count("[queue] SKIP") == len(expected_jobs())
    # fork-free resume: completed jobs are skipped in the parent BEFORE any
    # fork — zero DISPATCH lines (no subshell ever touched the async-rc poll)
    assert dispatch_names(repo) == []
    assert "[queue] ALL DONE" in log
    # rc dir is cleaned on exit (no cross-run residue)
    assert not (repo / "logs" / "ft_worker_m3_time_rc").exists()
    for rel in merged_outputs():
        assert (repo / rel).exists() and (repo / rel).stat().st_size > 0, rel


@pytest.mark.parametrize("artifact_state", ["missing", "empty"])
def test_stale_marker_reruns(repo, artifact_state):
    """A marker lying about a missing/0-byte metrics_time.csv is dropped and
    exactly that job reruns."""
    pytest.importorskip("pandas")
    seed_valid_markers(repo)
    name, argv = expected_jobs()[0]
    artifact = repo / opt_of(argv, "--out-dir") / "metrics_time.csv"
    if artifact_state == "missing":
        artifact.unlink()
    else:
        artifact.write_text("")
    res = run_script(repo, WORKER, queue_env(repo))
    assert res.returncode == 0, res.stdout + res.stderr
    assert runs(repo) == [argv]  # the stale job really reran
    assert artifact.exists() and artifact.stat().st_size > 0
    assert (repo / MARKDIR / f"{name}.done").exists()
    log = (repo / WORKER_DRIVER_LOG).read_text()
    assert f"STALE {name}" in log
    assert "[queue] ALL DONE" in log


# ---------------------------------------------------------------- locks


def test_lock_serial_holder_worker_contender(repo):
    """The serial queue holds logs/ft_queue_m3_time.lock: the worker must
    refuse to start (launching nothing), and after the queue finishes the
    worker resumes on shared markers only."""
    pytest.importorskip("pandas")
    gate = repo / "logs" / "release_gate"
    env = queue_env(repo, FAKE_GATE=str(gate), FAKE_GATE_SECS="120")
    holder, holder_log = start_script(repo, SERIAL, env, "holder.out")
    try:
        assert wait_for(lambda: len(runs(repo)) >= 1), "holder never started a job"
        assert (repo / LOCKDIR / "pid").read_text().strip().isdigit()
        res = run_script(repo, WORKER, queue_env(repo))
        assert res.returncode != 0
        out = res.stdout + res.stderr + (repo / WORKER_DRIVER_LOG).read_text()
        assert "LOCK held" in out
        assert len(runs(repo)) == 1  # contender launched nothing
        gate.touch()
        holder.wait(timeout=300)
        assert holder.returncode == 0, holder.returncode
        assert "[queue] ALL DONE" in (repo / SERIAL_DRIVER_LOG).read_text()
        assert len(list((repo / MARKDIR).glob("*.done"))) == 30
        # shared markers: the worker now skips every job and still completes
        before = len(runs(repo))
        res2 = run_script(repo, WORKER, queue_env(repo))
        assert res2.returncode == 0, res2.stdout + res2.stderr
        assert len(runs(repo)) == before
        assert "[queue] ALL DONE" in (repo / WORKER_DRIVER_LOG).read_text()
    finally:
        gate.touch()
        if holder.poll() is None:
            kill_group(holder)
        holder_log.close()


def test_lock_worker_holder_serial_contender(repo):
    """The worker holds the shared lock with 2 jobs in flight: the serial
    queue must refuse; after the worker completes, the serial queue resumes
    on the worker's markers only."""
    pytest.importorskip("pandas")
    gate = repo / "logs" / "release_gate"
    ready = repo / "logs" / "ready"
    env = queue_env(repo, FAKE_GATE=str(gate), FAKE_GATE_SECS="120", FAKE_READY_DIR=str(ready))
    holder, holder_log = start_script(repo, WORKER, env, "holder.out")
    try:
        assert wait_for(
            lambda: ready.exists() and len(list(ready.glob("*.ready"))) >= 2, 60
        ), "worker never started 2 jobs"
        assert (repo / LOCKDIR / "pid").read_text().strip().isdigit()
        res = run_script(repo, SERIAL, queue_env(repo))
        assert res.returncode != 0
        out = res.stdout + res.stderr + (repo / SERIAL_DRIVER_LOG).read_text()
        assert "LOCK held" in out
        assert len(runs(repo)) == 2  # contender launched nothing
        gate.touch()
        holder.wait(timeout=300)
        assert holder.returncode == 0, holder.returncode
        assert "[queue] ALL DONE" in (repo / WORKER_DRIVER_LOG).read_text()
        assert len(list((repo / MARKDIR).glob("*.done"))) == 30
        before = len(runs(repo))
        res2 = run_script(repo, SERIAL, queue_env(repo))
        assert res2.returncode == 0, res2.stdout + res2.stderr
        assert len(runs(repo)) == before
        assert "[queue] ALL DONE" in (repo / SERIAL_DRIVER_LOG).read_text()
    finally:
        gate.touch()
        if holder.poll() is None:
            kill_group(holder)
        holder_log.close()


# ---------------------------------------------------------------- merge guards

# Standard prediction columns the real drivers emit (scripts/ft_01|ft_02/03
# pred_rows) — the all-NO_DATA header-only merged table must carry exactly these.
PRED_HEADER = (
    "outer_fold,seed,species,drug,genome_id,group_id,carries_excluded_allele,y_true,y_prob"
)


def test_merge_all_nodata_preds_header_only_and_all_done(repo):
    """Every job unevaluable -> 1-byte preds_time.csv must not crash the
    merge: evidenced NO_DATA is excluded with count+paths printed, both roots
    get a header-only standard-column preds table, and ALL DONE prints."""
    pytest.importorskip("pandas")
    res = run_script(repo, WORKER, queue_env(repo, FAKE_NO_DATA_ALL="1"))
    assert res.returncode == 0, res.stdout + res.stderr
    assert res.stderr == ""
    log = (repo / WORKER_DRIVER_LOG).read_text()
    assert "[queue] ALL DONE" in log
    assert len(list((repo / MARKDIR).glob("*.done"))) == len(expected_jobs())
    assert res.stdout.count("[merge] NO_DATA preds excluded") == 2  # tier1 + tier4 roots
    for rel in merged_outputs():
        path = repo / rel
        assert path.exists() and path.stat().st_size > 0, rel
        if rel.name == "preds_time.csv":
            assert path.stat().st_size > 1, f"{rel} must not be the 1-byte empty frame"
            assert path.read_text().splitlines() == [PRED_HEADER], rel
        else:
            assert "NO_DATA" in path.read_text(), rel  # metrics rows survive
    nodata_lines = [ln for ln in res.stdout.splitlines() if ln.startswith("[merge]   NO_DATA ")]
    assert len(nodata_lines) == len(expected_jobs())  # one preds file per job


def test_merge_empty_preds_with_ok_metrics_fail_closed(repo):
    """1-byte preds + metrics status=OK is NOT NO_DATA evidence: the merge
    must fail non-zero and withhold ALL DONE."""
    pytest.importorskip("pandas")
    res = run_script(repo, WORKER, queue_env(repo, FAKE_EMPTY_PREDS="1"))
    assert res.returncode != 0
    assert "1-byte preds" in res.stderr and "not all NO_DATA" in res.stderr
    log = (repo / WORKER_DRIVER_LOG).read_text()
    assert "MERGE FAILED" in log
    assert "[queue] ALL DONE" not in log
    # training jobs themselves succeeded and hold markers — merge is the gate
    assert len(list((repo / MARKDIR).glob("*.done"))) == len(expected_jobs())


def test_merge_empty_glob_fail_closed(repo):
    """Missing preds_time.csv everywhere -> empty glob aborts non-zero, no
    ALL DONE, but job markers survive (resume unit is the job, not the merge)."""
    pytest.importorskip("pandas")
    res = run_script(repo, WORKER, queue_env(repo, FAKE_NO_PREDS="1"))
    assert res.returncode != 0
    assert "empty glob" in res.stderr
    log = (repo / WORKER_DRIVER_LOG).read_text()
    assert "MERGE FAILED" in log
    assert "[queue] ALL DONE" not in log
    assert list((repo / MARKDIR).glob("*.done"))
    assert not (repo / "results" / "ft_tier1_time" / "preds_time.csv").exists()


# ---------------------------------------------------------------- fail-stop


@pytest.mark.parametrize("workers,expected_runs", [("2", 2), ("1", 1)])
def test_fail_stop_rc_survives_the_drain(repo, workers, expected_runs):
    """The first job fails rc=3. Dispatch stops (no 3rd job even with 2
    workers), the in-flight success is drained WITHOUT masking the failure
    rc, and there is no merge / no ALL DONE."""
    env = queue_env(
        repo,
        MAX_WORKERS=workers,
        # only the very first job fails; with 2 workers its neighbour succeeds
        FAKE_FAIL_OUT_MATCH="results/ft_tier1_time/klebsiella-pneumoniae-meropenem/s42",
    )
    res = run_script(repo, WORKER, env)
    assert res.returncode == 3, res.stdout + res.stderr  # failure rc not swallowed
    assert len(runs(repo)) == expected_runs  # fail-stop: the queue never reached job 3
    log = (repo / WORKER_DRIVER_LOG).read_text()
    assert "[worker] FAIL ftt1_klebsiella-pneumoniae-meropenem_s42 rc=3" in log
    assert "[queue] ALL DONE" not in log
    # merge never ran: no root-level merged tables
    assert not (repo / "results" / "ft_tier1_time" / "metrics_time.csv").exists()
    assert not (repo / "results" / "ft_tier4_time" / "metrics_time.csv").exists()
    # the failed job never gets a marker
    assert not (repo / MARKDIR / "ftt1_klebsiella-pneumoniae-meropenem_s42.done").exists()


def test_lying_driver_rc0_empty_artifact_never_gets_marker(repo):
    """rc=0 but metrics_time.csv never written: fail-stop, no marker, no
    ALL DONE."""
    res = run_script(repo, WORKER, queue_env(repo, MAX_WORKERS="1", FAKE_MODE="missing"))
    assert res.returncode != 0
    assert len(runs(repo)) == 1  # fail-stop on the first job
    log = (repo / WORKER_DRIVER_LOG).read_text()
    assert "done marker NOT written" in log
    assert "[queue] ALL DONE" not in log
    assert not list((repo / MARKDIR).glob("*.done"))


# ---------------------------------------------------------------- SKIP_JOBS

# The canonical in-flight handoff job: the first tier1 job of the serial
# queue (the one still training under the old parent when switching).
SKIP_NAME, SKIP_ARGV = expected_jobs()[0]


def test_skip_jobs_excluded_from_start_others_run_two_way(repo):
    """SKIP_JOBS job is never dispatched (no run, no ready file) from the
    very first slot; the other 29 jobs still overlap 2-wide; with its marker
    already present the final merge succeeds and ALL DONE prints."""
    pytest.importorskip("pandas")
    markdir = repo / MARKDIR
    markdir.mkdir(parents=True, exist_ok=True)
    (markdir / f"{SKIP_NAME}.done").write_text("")  # operator already completed it
    gate = repo / "logs" / "release_gate"
    ready = repo / "logs" / "ready"
    env = queue_env(
        repo,
        SKIP_JOBS=SKIP_NAME,
        FAKE_READY_DIR=str(ready),
        FAKE_GATE=str(gate),
        FAKE_GATE_SECS="120",
    )
    proc, log = start_script(repo, WORKER, env, "worker.out")
    try:
        assert wait_for(
            lambda: ready.exists() and len(list(ready.glob("*.ready"))) >= 2, 60
        ), "2-way concurrency never observed"
        names = sorted(p.name for p in ready.glob("*.ready"))
        assert len(names) == 2  # gate held: slots cannot free, a 3rd cannot start
        # the excluded job never started; the two in-flight are the NEXT jobs
        assert names == sorted(
            [
                "results_ft_tier1_time_klebsiella-pneumoniae-meropenem_s43.ready",
                "results_ft_tier1_time_klebsiella-pneumoniae-meropenem_s44.ready",
            ]
        ), names
        gate.touch()
        proc.wait(timeout=300)
        assert proc.returncode == 0, proc.returncode
    finally:
        gate.touch()
        if proc.poll() is None:
            kill_group(proc)
        log.close()
    argvs = runs(repo)
    assert SKIP_ARGV not in argvs  # excluded from the start, never ran
    assert len(argvs) == 29
    assert len({tuple(a) for a in argvs}) == 29
    assert dispatch_names(repo) == [n for n, _ in expected_jobs() if n != SKIP_NAME]
    dlog = (repo / WORKER_DRIVER_LOG).read_text()
    assert f"[worker]   SKIP-JOB {SKIP_NAME}" in dlog  # prominent in driver log
    assert "[queue] ALL DONE" in dlog
    for rel in merged_outputs():
        path = repo / rel
        assert path.exists() and path.stat().st_size > 0, rel


def test_skip_jobs_missing_marker_blocks_merge_fail_fast(repo):
    """All dispatched jobs finish but the SKIP_JOBS marker is absent (child
    still training): the worker fails non-zero with a touch-prompt, runs no
    merge, and withholds ALL DONE — fail fast, never busy-wait. The other 29
    jobs ran exactly once and keep their own markers for resume."""
    # No pandas needed: the gate exits before fq_run_merge is ever invoked.
    env = queue_env(repo, SKIP_JOBS=SKIP_NAME)
    res = run_script(repo, WORKER, env)
    assert res.returncode != 0
    argvs = runs(repo)
    assert SKIP_ARGV not in argvs
    assert len(argvs) == 29  # everyone else ran exactly once
    out = res.stdout + res.stderr
    assert "SKIP_JOBS marker(s) still missing" in out
    assert SKIP_NAME in out  # the prompt names the missing job
    assert "touch" in out and MARKDIR in out  # and the exact recovery command
    dlog = (repo / WORKER_DRIVER_LOG).read_text()
    assert f"[worker]   SKIP-JOB {SKIP_NAME}" in dlog  # exclusion printed up front
    assert "[queue] ALL DONE" not in dlog
    # merge never ran: no root-level merged tables
    assert not (repo / "results" / "ft_tier1_time" / "metrics_time.csv").exists()
    assert not (repo / "results" / "ft_tier4_time" / "metrics_time.csv").exists()
    # the dispatched jobs still hold their markers (resume unit intact)
    assert len(list((repo / MARKDIR).glob("*.done"))) == 29
    assert not (repo / MARKDIR / f"{SKIP_NAME}.done").exists()  # worker never forges it


def test_skip_jobs_marker_touched_then_rerun_merges(repo):
    """After the in-flight child finishes the operator touches the marker;
    the rerun dispatches nothing new, passes the gate, merges (including the
    skip job's artifacts) and prints ALL DONE."""
    pd = pytest.importorskip("pandas")
    markdir = repo / MARKDIR
    markdir.mkdir(parents=True, exist_ok=True)
    for name, argv in expected_jobs():
        if name == SKIP_NAME:
            continue  # still in flight under the old parent
        out = repo / opt_of(argv, "--out-dir")
        out.mkdir(parents=True, exist_ok=True)
        (out / "metrics_time.csv").write_text("species,drug,auroc\nKp,mero,0.5\n")
        (out / "preds_time.csv").write_text("id,pred\n1,0.5\n")
        (markdir / f"{name}.done").write_text("")
    # child still running: no skip marker -> gate fails, no merge
    res = run_script(repo, WORKER, queue_env(repo, SKIP_JOBS=SKIP_NAME))
    assert res.returncode != 0
    assert runs(repo) == []  # 29 markers already valid: nothing re-ran
    assert "SKIP_JOBS marker(s) still missing" in res.stdout
    assert not (repo / "results" / "ft_tier1_time" / "metrics_time.csv").exists()
    # child finished: artifact non-empty, operator writes the marker
    skip_out = repo / opt_of(SKIP_ARGV, "--out-dir")
    skip_out.mkdir(parents=True, exist_ok=True)
    (skip_out / "metrics_time.csv").write_text("species,drug,auroc\nKp,mero,0.5\n")
    (skip_out / "preds_time.csv").write_text("id,pred\n1,0.5\n")
    (markdir / f"{SKIP_NAME}.done").write_text("")
    res2 = run_script(repo, WORKER, queue_env(repo, SKIP_JOBS=SKIP_NAME))
    assert res2.returncode == 0, res2.stdout + res2.stderr
    assert runs(repo) == []  # still nothing dispatched; exclusion holds
    dlog = (repo / WORKER_DRIVER_LOG).read_text()
    assert "[queue] ALL DONE" in dlog
    for rel in merged_outputs():
        path = repo / rel
        assert path.exists() and path.stat().st_size > 0, rel
    # the skip job's artifacts were merged in (operator-produced, 15+15 rows)
    df = pd.read_csv(repo / "results" / "ft_tier1_time" / "metrics_time.csv")
    assert len(df) == 15
    df4 = pd.read_csv(repo / "results" / "ft_tier4_time" / "metrics_time.csv")
    assert len(df4) == 15


@pytest.mark.parametrize("kind", ["unknown", "duplicate"])
def test_skip_jobs_unknown_or_duplicate_fails_closed(repo, kind):
    """A SKIP_JOBS name outside the 30-job universe (or repeated) fails
    closed with exit 2 BEFORE fq_init — zero writes, zero jobs."""
    bad = "ftt1_definitely_not_a_job_s99" if kind == "unknown" else f"{SKIP_NAME} {SKIP_NAME}"
    before = full_state(repo)
    res = run_script(repo, WORKER, queue_env(repo, SKIP_JOBS=bad))
    assert res.returncode == 2
    assert "SKIP_JOBS" in res.stderr
    assert kind in res.stderr  # "unknown" / "duplicate"
    assert runs(repo) == []
    assert full_state(repo) == before  # validated before any mkdir/lock/marker


def test_dry_run_shows_skip_exclusions_zero_side_effects(repo):
    """--dry-run with SKIP_JOBS: still prints all 30 commands, prominently
    lists the exclusion (header + per-job annotation), and writes nothing."""
    before = full_state(repo)
    res = run_script(
        repo, WORKER, queue_env(repo, SKIP_JOBS=SKIP_NAME), args=("--dry-run",)
    )
    assert res.returncode == 0, res.stdout + res.stderr
    assert res.stderr == ""
    out = res.stdout
    assert out.count("[dry-run] WOULD RUN") == 30  # every command still printed
    assert "skip_jobs=1" in out
    assert f"[dry-run]   SKIP-JOB {SKIP_NAME}" in out
    assert f"{SKIP_NAME} EXCLUDED by SKIP_JOBS" in out
    assert "[queue] DRY-RUN OK" in out
    assert "ALL DONE" not in out
    assert runs(repo) == []
    assert full_state(repo) == before
