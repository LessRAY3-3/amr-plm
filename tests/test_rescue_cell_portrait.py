"""Regression: rescue-cell portrait pure logic + output-scope guard.

The load-bearing logic (Wilson intervals, fixed buckets, the outcome ladder,
the exact delta decomposition, lineage dominance, the rank statistic with its
bootstrap interval, and the partition-coverage check) runs through the
``--self-check`` subprocess against synthetic data only. Nothing here imports
the script, so no SCRIPTS_UNDER_TEST / RULE6_ARTIFACT_LOADS entry is needed and
a fresh CI checkout never touches a gitignored artifact.

A second test exercises the write-scope guard: the script must refuse an
``--out-dir`` outside ``results/rescue_cell_portrait/`` before reading any
product, which keeps the "zero overwrite of existing results" red line
mechanical rather than documentary.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("numpy")
pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "experiments" / "rescue_cell_portrait.py"


def _run(args: list[str], hashseed: str) -> subprocess.CompletedProcess:
    env = dict(os.environ, PYTHONHASHSEED=hashseed)
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True, text=True, env=env, cwd=REPO, timeout=300,
        check=False,
    )


def _self_check(hashseed: str) -> str:
    proc = _run(["--self-check"], hashseed)
    assert proc.returncode == 0, proc.stderr
    return proc.stdout.strip()


def test_self_check_passes_and_is_hash_seed_independent():
    assert SCRIPT.is_file(), f"missing {SCRIPT}"
    runs = {_self_check("0"), _self_check("424242")}
    assert len(runs) == 1, f"self-check output differs across hash seeds: {runs}"
    assert runs.pop() == "SELF-CHECK OK"


def test_self_check_is_reproducible_across_repeats():
    """The bootstrap carries an explicit seed; two identical invocations must
    agree so the reported intervals are reproducible from the CLI alone."""
    assert _self_check("1") == _self_check("1")


def test_refuses_out_dir_outside_the_portrait_directory(tmp_path: Path):
    target = tmp_path / "elsewhere"
    proc = _run(["--out-dir", str(target)], "0")
    assert proc.returncode != 0
    assert "refusing to write outside" in proc.stderr
    assert not target.exists()