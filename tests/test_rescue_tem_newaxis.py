"""Regression: B4b.2b TEM new-axis pure logic via subprocess self-check.

The load-bearing logic of the frozen TEM new-axis confirmation (presence-margin
axis, lineage one-hot design + cell-demeaned OLS contrasts, stratified bootstrap
CIs, two-sided SIGNAL/FAIL_NULL rules, small-n degeneracy and arm-level rollup)
is exercised via subprocess CLI rather than an importlib load, following the
test_rescue_dose_response / test_rescue_lineage_catalog precedent: the script
lives under experiments/, so ``test_ci_hygiene`` rule 4's whitelist is untouched.

``--self-check`` runs the pure-logic helpers under two different hash seeds
against synthetic inputs only; no gitignored artifact is read, so no rule-6
inventory entry is needed (the confirm/preflight paths are never invoked here).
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
SCRIPT = REPO / "experiments" / "rescue_tem_newaxis_eval.py"


def _self_check(hashseed: str) -> str:
    env = dict(os.environ, PYTHONHASHSEED=hashseed)
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "--self-check"],
        capture_output=True, text=True, env=env, cwd=REPO, timeout=600,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    return proc.stdout.strip()


def test_self_check_passes_and_is_hash_seed_independent():
    assert SCRIPT.is_file(), f"missing {SCRIPT}"
    runs = {_self_check("0"), _self_check("424242")}
    assert len(runs) == 1, f"self-check output differs across hash seeds: {runs}"
    assert runs.pop() == "SELF-CHECK OK"
