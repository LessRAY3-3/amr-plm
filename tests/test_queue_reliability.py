"""End-to-end reliability tests for the fine-tuning queue / autopilot shell scripts.

The real scripts (copied byte-for-byte into a tmp repo layout) are executed with
a fake training driver, so the lock / done-marker / merge / harvest semantics
under test are the production shell code — only the heavy training commands are
faked. No sleep-races: readiness is a written marker file polled with a deadline.

CI-light rule (AGENTS): stdlib only at module level; pandas — needed by the
scripts' merge/harvest heredocs in the child interpreter — is gated per test
with pytest.importorskip("pandas").
"""
from __future__ import annotations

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
SCRIPT_NAMES = ("ft_queue.sh", "ft_queue_m3.sh", "ft_worker2.sh", "m3_autopilot.sh")
DRIVER_NAMES = ("ft_01_lora_esmc600m.py", "ft_02_fullft_esmc300m.py", "ft_03_multitask_ordinal.py")

CELL_SLUGS = (
    "klebsiella-pneumoniae-meropenem",
    "klebsiella-pneumoniae-piperacillin-tazobactam",
    "escherichia-coli-aztreonam",
    "escherichia-coli-ceftazidime",
    "klebsiella-pneumoniae-ertapenem",
)

# Fake tier driver: honors the real per-seed artifact contract
# (metrics_<fold>.csv / preds_<fold>.csv / ft_03 joint tables under --out-dir).
FAKE_DRIVER = r'''
"""Fake tier driver for queue reliability tests (writes real artifacts)."""
import os
import sys
import time
from pathlib import Path

args = sys.argv[1:]
out = Path(args[args.index("--out-dir") + 1])
out.mkdir(parents=True, exist_ok=True)
runs = Path(os.environ["FAKE_RUNS"])
with runs.open("a") as fh:
    fh.write(out.as_posix() + "\n")

gate = os.environ.get("FAKE_GATE")
if gate:
    deadline = time.time() + float(os.environ.get("FAKE_GATE_SECS", "120"))
    while not Path(gate).exists() and time.time() < deadline:
        time.sleep(0.02)

mode = os.environ.get("FAKE_MODE", "ok")
if mode == "fail":
    sys.exit(3)
if os.environ.get("FAKE_NO_PREDS") != "1":
    (out / "preds_random.csv").write_text("id,pred\n1,0.5\n")
metrics = "" if mode == "empty" else "species,drug,auroc\nKp,mero,0.5\n"
(out / "metrics_random.csv").write_text(metrics)
if os.environ.get("FAKE_NO_JOINT") != "1":
    (out / "joint_cazavi_meropenem_random.csv").write_text("id,j\n1,0\n")
    (out / "joint_summary_random.csv").write_text("k,v\nn,1\n")
'''

# Fake paired-delta producer: writes one delta CSV per requested family unless
# the family is withheld via FAKE_DELTA_FAMILIES (used to test fail-closed
# harvest on a missing tier).
FAKE_PAIRED_DELTA = r'''
"""Fake scripts/24_ft_paired_delta.py for autopilot harvest tests."""
import os
import sys
from pathlib import Path

fam = sys.argv[sys.argv.index("--family") + 1]
runs = Path(os.environ["FAKE_RUNS"])
with runs.open("a") as fh:
    fh.write("24:" + fam + "\n")
allowed = [x for x in os.environ.get("FAKE_DELTA_FAMILIES", "").split(",") if x]
if fam not in allowed:
    raise SystemExit(0)
out = Path("results/ft_paired_delta")
out.mkdir(parents=True, exist_ok=True)
(out / ("paired_delta_%s_vs_presence.csv" % fam)).write_text(
    "species,drug,auroc_ft,auroc_presence,delta_auroc,delta_ci_lo,delta_ci_hi,status\n"
    "Klebsiella pneumoniae,meropenem,0.7000,0.6500,0.0500,0.0200,0.0800,OK\n"
    "Escherichia coli,aztreonam,0.6000,0.6200,-0.0200,-0.0500,0.0100,OK\n"
)
'''


@pytest.fixture
def repo(tmp_path):
    """Tmp repo layout with the real scripts + fake drivers (fake commands only)."""
    root = tmp_path / "repo"
    (root / "experiments").mkdir(parents=True)
    (root / "scripts").mkdir()
    (root / "logs").mkdir()
    for name in SCRIPT_NAMES:
        shutil.copy(EXPERIMENTS / name, root / "experiments" / name)
    for name in DRIVER_NAMES:
        (root / "scripts" / name).write_text(FAKE_DRIVER)
    (root / "logs" / "ft_worker2_driver.log").write_text("")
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


def run_script(root: Path, script: str, env: dict, timeout: int = 240):
    return subprocess.run(
        ["bash", str(root / "experiments" / script)],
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


def runs_list(root: Path):
    path = root / "logs" / "fake_runs.txt"
    return path.read_text().splitlines() if path.exists() else []


def write_log_header(root: Path) -> Path:
    log = root / "experiments" / "LOG.md"
    log.write_text(
        "# 实验日志（test fixture）\n\n"
        "> **维护约定**：Newest first；每条含 commit 字段。\n\n"
        "## 2026-10-25 · 旧条目（应保持在新条目之下）\n\n- 旧内容。\n"
    )
    return log


DELTA_CSV = (
    "species,drug,auroc_ft,auroc_presence,delta_auroc,delta_ci_lo,delta_ci_hi,status\n"
    "Klebsiella pneumoniae,meropenem,0.7000,0.6500,0.0500,0.0200,0.0800,OK\n"
    "Escherichia coli,aztreonam,0.6000,0.6200,-0.0200,-0.0500,0.0100,OK\n"
)


def seed_delta_csvs(root: Path, families) -> None:
    """Simulate paired-delta outputs produced before the harvest runs.

    The harvest re-invokes 24 only for ft_tier1/ft_tier4; the other tiers'
    delta CSVs come from earlier pipeline stages and must already exist.
    """
    out = root / "results" / "ft_paired_delta"
    out.mkdir(parents=True, exist_ok=True)
    for fam in families:
        (out / f"paired_delta_{fam}_vs_presence.csv").write_text(DELTA_CSV)


# ---------------------------------------------------------------- done markers


@pytest.mark.parametrize("artifact_state", ["missing", "empty"])
def test_stale_done_marker_reruns(repo, artifact_state):
    pytest.importorskip("pandas")
    markdir = repo / "logs" / "ft_queue_m3_done"
    markdir.mkdir(parents=True, exist_ok=True)
    name = f"ftt1_{CELL_SLUGS[0]}_s42"
    artifact = repo / "results" / "ft_tier1" / CELL_SLUGS[0] / "s42" / "metrics_random.csv"
    (markdir / f"{name}.done").write_text("")
    if artifact_state == "empty":
        artifact.parent.mkdir(parents=True)
        artifact.write_text("")
    res = run_script(repo, "ft_queue_m3.sh", queue_env(repo))
    assert res.returncode == 0, res.stdout + res.stderr
    assert f"results/ft_tier1/{CELL_SLUGS[0]}/s42" in runs_list(repo)
    assert artifact.exists() and artifact.stat().st_size > 0
    assert (markdir / f"{name}.done").exists()
    log = (repo / "logs" / "ft_queue_m3_driver.log").read_text()
    assert f"STALE {name}" in log
    assert "[queue] ALL DONE" in log


def test_zero_byte_artifact_writes_no_done_marker(repo):
    markdir = repo / "logs" / "ft_queue_m3_done"
    res = run_script(repo, "ft_queue_m3.sh", queue_env(repo, FAKE_MODE="empty"))
    assert res.returncode != 0
    log = (repo / "logs" / "ft_queue_m3_driver.log").read_text()
    assert "done marker NOT written" in log
    assert not list(markdir.glob("*.done"))
    assert "[queue] ALL DONE" not in log


# ---------------------------------------------------------------- merge guards


def test_merge_empty_glob_fails_m3_queue(repo):
    pytest.importorskip("pandas")
    res = run_script(repo, "ft_queue_m3.sh", queue_env(repo, FAKE_NO_PREDS="1"))
    assert res.returncode != 0
    assert "empty glob" in res.stderr
    log = (repo / "logs" / "ft_queue_m3_driver.log").read_text()
    assert "MERGE FAILED" in log
    assert "[queue] ALL DONE" not in log


def test_merge_empty_glob_fails_win_queue(repo):
    pytest.importorskip("pandas")
    res = run_script(repo, "ft_queue.sh", queue_env(repo, FAKE_NO_JOINT="1"))
    assert res.returncode != 0
    assert "empty glob" in res.stderr
    log = (repo / "logs" / "ft_queue_driver.log").read_text()
    assert "MERGE FAILED" in log
    assert "[queue] ALL DONE" not in log


# ---------------------------------------------------------------- worker2


def test_worker2_stale_marker_reruns_and_valid_markers_skip(repo):
    pytest.importorskip("pandas")
    markdir = repo / "logs" / "ft_queue_m3_done"
    markdir.mkdir(parents=True, exist_ok=True)
    for slug in CELL_SLUGS:
        for seed in (42, 43, 44):
            out = repo / "results" / "ft_tier4" / slug / f"s{seed}"
            out.mkdir(parents=True)
            (out / "metrics_random.csv").write_text("species,drug,auroc\nKp,mero,0.5\n")
            (out / "preds_random.csv").write_text("id,pred\n1,0.5\n")
            (markdir / f"ftt4_{slug}_s{seed}.done").write_text("")
    # one marker lies about a missing artifact, one about a 0-byte artifact
    (repo / "results" / "ft_tier4" / CELL_SLUGS[0] / "s42" / "metrics_random.csv").unlink()
    (repo / "results" / "ft_tier4" / CELL_SLUGS[2] / "s43" / "metrics_random.csv").write_text("")
    res = run_script(repo, "ft_worker2.sh", queue_env(repo))
    assert res.returncode == 0, res.stdout + res.stderr
    expected = {
        f"results/ft_tier4/{CELL_SLUGS[0]}/s42",
        f"results/ft_tier4/{CELL_SLUGS[2]}/s43",
    }
    assert set(runs_list(repo)) == expected
    log = (repo / "logs" / "ft_worker2_driver.log").read_text()
    assert f"STALE ftt4_{CELL_SLUGS[0]}_s42" in log
    assert f"STALE ftt4_{CELL_SLUGS[2]}_s43" in log
    assert "[worker2] ALL DONE" in log
    assert not (repo / "logs" / "ft_worker2_FAIL").exists()


def test_worker2_refuses_to_start_while_fail_flag_present(repo):
    (repo / "logs" / "ft_worker2_FAIL").write_text("previous failure")
    res = run_script(repo, "ft_worker2.sh", queue_env(repo))
    assert res.returncode != 0
    log = (repo / "logs" / "ft_worker2_driver.log").read_text()
    assert "refusing to start" in log
    assert runs_list(repo) == []


# ---------------------------------------------------------------- locks


def test_queue_m3_and_worker2_share_exclusive_lock(repo):
    pytest.importorskip("pandas")
    gate = repo / "logs" / "release_gate"
    env = queue_env(repo, FAKE_MODE="block", FAKE_GATE=str(gate), FAKE_GATE_SECS="120")
    holder, holder_log = start_script(repo, "ft_queue_m3.sh", env, "holder.out")
    try:
        assert wait_for(lambda: len(runs_list(repo)) >= 1), "holder never started a job"
        res = run_script(repo, "ft_worker2.sh", queue_env(repo))
        assert res.returncode != 0
        assert "LOCK held" in (res.stdout + res.stderr + (repo / "logs" / "ft_worker2_driver.log").read_text())
        assert len(runs_list(repo)) == 1  # contender launched nothing
        assert not list((repo / "logs" / "ft_queue_m3_done").glob("ftt4_*.done"))
    finally:
        gate.touch()
        try:
            holder.wait(timeout=240)
        except subprocess.TimeoutExpired:
            kill_group(holder)
        holder_log.close()
    assert holder.returncode == 0
    assert "[queue] ALL DONE" in (repo / "logs" / "ft_queue_m3_driver.log").read_text()
    # shared marker dir: worker2 now skips every tier4 job and still completes
    before = len(runs_list(repo))
    res = run_script(repo, "ft_worker2.sh", queue_env(repo))
    assert res.returncode == 0, res.stdout + res.stderr
    assert len(runs_list(repo)) == before
    assert "[worker2] ALL DONE" in (repo / "logs" / "ft_worker2_driver.log").read_text()


def test_mkdir_lock_stolen_from_dead_owner(repo):
    pytest.importorskip("pandas")
    gate = repo / "logs" / "release_gate"
    env = queue_env(repo, FAKE_MODE="block", FAKE_GATE=str(gate), FAKE_GATE_SECS="120")
    holder, holder_log = start_script(repo, "ft_queue_m3.sh", env, "holder.out")
    try:
        assert wait_for(lambda: len(runs_list(repo)) >= 1), "holder never started a job"
        lockdir = repo / "logs" / "ft_queue_m3.lock.d"
        assert (lockdir / "pid").read_text().strip().isdigit()
        kill_group(holder)  # crash: trap never runs, lock dir stays behind
        holder_log.close()
        assert lockdir.exists()
        res = run_script(repo, "ft_worker2.sh", queue_env(repo))
        assert res.returncode == 0, res.stdout + res.stderr
        out = res.stdout + res.stderr + (repo / "logs" / "ft_worker2_driver.log").read_text()
        assert "stale lock" in out
        assert "[worker2] ALL DONE" in out
    finally:
        gate.touch()


def test_autopilot_single_instance(repo):
    env = queue_env(
        repo,
        M3_AUTOPILOT_SUPERVISE="0",
        M3_AUTOPILOT_MAX_LOOPS="2",
        M3_AUTOPILOT_TICK_SLEEP="30",
    )
    first, first_log = start_script(repo, "m3_autopilot.sh", env, "autopilot_first.out")
    try:
        lockdir = repo / "logs" / "autopilot" / "autopilot.lock.d"
        assert wait_for(lambda: (lockdir / "pid").exists()), "first autopilot never took the lock"
        res = run_script(
            repo,
            "m3_autopilot.sh",
            queue_env(
                repo,
                M3_AUTOPILOT_SUPERVISE="0",
                M3_AUTOPILOT_MAX_LOOPS="1",
                M3_AUTOPILOT_TICK_SLEEP="0",
            ),
        )
        assert res.returncode != 0
        assert "LOCK held" in (repo / "logs" / "autopilot.log").read_text()
    finally:
        kill_group(first)
        first_log.close()


# ---------------------------------------------------------------- autopilot harvest


def test_autopilot_help_documents_fail_recovery(repo):
    res = subprocess.run(
        ["bash", str(repo / "experiments" / "m3_autopilot.sh"), "--help"],
        cwd=repo,
        env=queue_env(repo),
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert res.returncode == 0, res.stdout + res.stderr
    assert "FAIL 恢复" in res.stdout
    assert "rm -f logs/ft_worker2_FAIL logs/autopilot/FAIL_FLAG" in res.stdout
    worker2 = (repo / "experiments" / "ft_worker2.sh").read_text()
    assert "FAIL 恢复" in worker2 and "rm -f logs/ft_worker2_FAIL" in worker2


def test_old_all_done_does_not_trigger_harvest(repo):
    (repo / "logs" / "ft_worker2_driver.log").write_text(
        "2026-10-20 01:00:00 [worker2] ALL DONE (old run)\n"
    )
    res = run_script(
        repo,
        "m3_autopilot.sh",
        queue_env(
            repo,
            M3_AUTOPILOT_SUPERVISE="0",
            M3_AUTOPILOT_MAX_LOOPS="1",
            M3_AUTOPILOT_TICK_SLEEP="0",
        ),
    )
    assert res.returncode == 0, res.stdout + res.stderr
    state = repo / "logs" / "autopilot"
    assert not (state / "HARVEST_ATTEMPTED").exists()
    assert not (state / "ALL_DONE_SEEN").exists()
    assert not (repo / "experiments" / "g4_tiers_summary.md").exists()
    assert runs_list(repo) == []  # paired-delta never invoked


def test_harvest_missing_tier_delta_fails_closed(repo):
    pytest.importorskip("pandas")
    (repo / "scripts" / "24_ft_paired_delta.py").write_text(FAKE_PAIRED_DELTA)
    write_log_header(repo)
    seed_delta_csvs(repo, ("ft01", "ft02"))  # tier5/ft03 delta CSV missing
    (repo / "logs" / "ft_worker2_driver.log").write_text("[worker2] ALL DONE 2026-10-26\n")
    env = queue_env(
        repo,
        M3_AUTOPILOT_SUPERVISE="0",
        M3_AUTOPILOT_MAX_LOOPS="1",
        M3_AUTOPILOT_TICK_SLEEP="0",
        M3_AUTOPILOT_DRIVER_POS="0",  # explicit rescan: treat the whole log as the window
        FAKE_DELTA_FAMILIES="ft_tier1,ft_tier4",  # harvest re-invokes 24 only for these
    )
    res = run_script(repo, "m3_autopilot.sh", env)
    assert res.returncode == 0, res.stdout + res.stderr
    log = (repo / "logs" / "autopilot.log").read_text()
    assert "tier5_multitask (ft03)" in log and "missing/empty" in log
    assert "paired-delta/summary failed" in log
    assert not (repo / "experiments" / "g4_tiers_summary.md").exists()
    assert not (repo / "logs" / "autopilot" / "HARVEST_DONE").exists()
    assert (repo / "logs" / "autopilot" / "HARVEST_ATTEMPTED").exists()
    assert "24:ft_tier4" in runs_list(repo)


def test_harvest_complete_writes_summary_and_log_entry_with_commit(repo):
    pytest.importorskip("pandas")
    (repo / "scripts" / "24_ft_paired_delta.py").write_text(FAKE_PAIRED_DELTA)
    log_path = write_log_header(repo)
    seed_delta_csvs(repo, ("ft01", "ft02", "ft03"))
    (repo / "logs" / "ft_worker2_driver.log").write_text("[worker2] ALL DONE 2026-10-26\n")
    env = queue_env(
        repo,
        M3_AUTOPILOT_SUPERVISE="0",
        M3_AUTOPILOT_MAX_LOOPS="1",
        M3_AUTOPILOT_TICK_SLEEP="0",
        M3_AUTOPILOT_DRIVER_POS="0",
        FAKE_DELTA_FAMILIES="ft_tier1,ft_tier4",
    )
    res = run_script(repo, "m3_autopilot.sh", env)
    assert res.returncode == 0, res.stdout + res.stderr
    summary = (repo / "experiments" / "g4_tiers_summary.md").read_text()
    assert "五档合计" in summary and "（终版）" in summary
    lines = log_path.read_text().splitlines()
    assert lines[0].startswith("# ")  # H1 stays on top, never buried
    assert not any(ln.startswith("# ") for ln in lines[1:])
    entry_idx = next(i for i, ln in enumerate(lines) if "G4 五档收官" in ln)
    old_idx = next(i for i, ln in enumerate(lines) if "旧条目" in ln)
    conv_idx = next(i for i, ln in enumerate(lines) if ln.startswith("> "))
    assert conv_idx < entry_idx < old_idx
    entry = "\n".join(lines[entry_idx:old_idx])
    assert "- **commit**：pending (base " in entry


def test_harvest_git_env_cannot_escape_to_external_repo(repo, tmp_path, monkeypatch):
    """2026-11-04 事故回归：GIT_* 不得让 harvest 命中外部真实仓库。

    事故事实：pre-push 钩子把 GIT_DIR 指到推送用的临时 worktree，pytest 经
    os.environ.copy() 继承；夹具临时 repo 没有 .git，harvest 的 git add/commit
    因此写进了外部仓库（5 个夹具假数据提交，一度推上 main）。本测试同时从
    进程环境和 queue_env(extra) 两条路径塞 GIT_*，断言清洗后外部哨兵仓库零改动。
    """
    pytest.importorskip("pandas")
    clean = {k: v for k, v in os.environ.items() if k not in GIT_ENV_VARS}
    clean.update(
        {
            "GIT_AUTHOR_NAME": "amr-plm test",
            "GIT_AUTHOR_EMAIL": "test@localhost",
            "GIT_COMMITTER_NAME": "amr-plm test",
            "GIT_COMMITTER_EMAIL": "test@localhost",
        }
    )

    def git(cwd: Path, *args: str):
        return subprocess.run(
            ["git", *args],
            cwd=cwd,
            env=clean,
            capture_output=True,
            text=True,
            timeout=60,
        )

    # 外部哨兵仓库：一次初始提交 + 干净 status；任何追加都意味防线漏了。
    # 刻意让哨兵也含 experiments/g4_tiers_summary.md + LOG.md（与真实仓库同构），
    # 这样若清洗失效，harvest 的 git add 会真的 stage/commit 到这里（事故原样）。
    sentinel = tmp_path / "external_sentinel"
    sentinel.mkdir()
    init = git(sentinel, "init", "-q", "-b", "main")
    assert init.returncode == 0, init.stdout + init.stderr
    (sentinel / "experiments").mkdir()
    (sentinel / "experiments" / "g4_tiers_summary.md").write_text("哨兵：外部仓库既有总表\n")
    (sentinel / "experiments" / "LOG.md").write_text("# 外部仓库 LOG 哨兵\n")
    add = git(sentinel, "add", "-A")
    assert add.returncode == 0, add.stdout + add.stderr
    commit = git(
        sentinel, "-c", "commit.gpgsign=false", "commit", "-q", "-m", "sentinel baseline"
    )
    assert commit.returncode == 0, commit.stdout + commit.stderr
    before = git(sentinel, "status", "--porcelain")
    assert before.returncode == 0 and before.stdout == "", before.stdout
    baseline = git(sentinel, "rev-parse", "HEAD").stdout.strip()
    assert baseline
    sentinel_head_text = (sentinel / "experiments" / "LOG.md").read_text()

    # 与 test_harvest_complete_writes_summary_and_log_entry_with_commit 同款夹具
    (repo / "scripts" / "24_ft_paired_delta.py").write_text(FAKE_PAIRED_DELTA)
    write_log_header(repo)
    seed_delta_csvs(repo, ("ft01", "ft02", "ft03"))
    driver_log = repo / "logs" / "ft_worker2_driver.log"
    driver_log.write_text("[worker2] ALL DONE 2026-11-04\n")
    # 路径一：事故现场——钩子把 GIT 定位写进 pytest 进程环境（被 copy 继承）
    monkeypatch.setenv("GIT_DIR", str(sentinel / ".git"))
    monkeypatch.setenv("GIT_WORK_TREE", str(sentinel))
    monkeypatch.setenv("GIT_INDEX_FILE", str(sentinel / ".git" / "index"))
    env = queue_env(
        repo,
        M3_AUTOPILOT_SUPERVISE="0",
        M3_AUTOPILOT_MAX_LOOPS="1",
        M3_AUTOPILOT_TICK_SLEEP="0",
        M3_AUTOPILOT_DRIVER_POS="0",
        FAKE_DELTA_FAMILIES="ft_tier1,ft_tier4",
        # 路径二：调用方显式把 GIT_* 传进 env（也必须被清洗覆盖）
        GIT_DIR=str(sentinel / ".git"),
        GIT_WORK_TREE=str(sentinel),
        GIT_INDEX_FILE=str(sentinel / ".git" / "index"),
    )
    assert not any(name in env for name in GIT_ENV_VARS), "queue_env 未清 GIT_*"
    res = run_script(repo, "m3_autopilot.sh", env)
    assert res.returncode == 0, res.stdout + res.stderr

    # fail-closed：夹具条件确实走到了 harvest（不是空跑）
    assert (repo / "logs" / "autopilot" / "HARVEST_ATTEMPTED").exists()
    assert (repo / "experiments" / "g4_tiers_summary.md").exists()

    after = git(sentinel, "status", "--porcelain")
    assert after.returncode == 0, after.stdout + after.stderr
    assert after.stdout == "", "外部哨兵仓库被改动（事故复现）：\n" + after.stdout
    staged = git(sentinel, "diff", "--cached", "--quiet")
    assert staged.returncode == 0, "外部哨兵仓库出现 staged 变更"
    head = git(sentinel, "rev-parse", "HEAD").stdout.strip()
    assert head == baseline, "外部哨兵仓库被追加提交"
    log_sentinel = sentinel / "experiments" / "LOG.md"
    assert log_sentinel.read_text() == sentinel_head_text, "外部哨兵仓库 LOG 被改写"
    # 子进程看不到外部 HEAD，harvest 只能写 unknown（不泄漏外部 commit hash）
    assert "pending (base unknown)" in (repo / "experiments" / "LOG.md").read_text()
    # 夹具 repo 下不得凭空出现 .git
    assert not (repo / ".git").exists()