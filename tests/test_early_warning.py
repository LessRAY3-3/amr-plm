"""Regression: B4a / B4a.2 early-warning pure-logic helpers via subprocess self-check.

The load-bearing logic of the B4a retrospective early-warning simulation
(family/year masks, deterministic train cap, fail-closed invariants, the
figure-1 comparison table and its discount column) and of the B4a.2 discount
curve (tier resolution, test-side identity, time-to-value crossings, anchor
sign guards, lineage window coverage) is exercised via subprocess CLI rather
than a direct importlib load, following the test_era_matched.py /
test_rescue_decomposition.py precedent (the scripts live under scripts/ and
experiments/; test_ci_hygiene rule 4's whitelist is deliberately untouched).

``--self-check`` runs the pure-logic helpers under two different hash seeds
against synthetic inputs only; no gitignored artifact is read, so no rule-6
inventory entry is needed.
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
SPLIT_SCRIPT = REPO / "scripts" / "33_early_warning_splits.py"
EVAL_SCRIPT = REPO / "experiments" / "early_warning_eval.py"
CURVE_EVAL_SCRIPT = REPO / "experiments" / "early_warning_curve_eval.py"


def _self_check(script: Path, hashseed: str) -> str:
    env = dict(os.environ, PYTHONHASHSEED=hashseed)
    proc = subprocess.run(
        [sys.executable, str(script), "--self-check"],
        capture_output=True, text=True, env=env, cwd=REPO, timeout=300, check=False,
    )
    assert proc.returncode == 0, proc.stderr
    return proc.stdout.strip()


@pytest.mark.parametrize("script", [SPLIT_SCRIPT, EVAL_SCRIPT, CURVE_EVAL_SCRIPT],
                         ids=["splits", "eval", "curve_eval"])
def test_self_check_passes_and_is_hash_seed_independent(script):
    assert script.is_file(), f"missing {script}"
    runs = {_self_check(script, "0"), _self_check(script, "424242")}
    assert len(runs) == 1, f"self-check output differs across hash seeds: {runs}"
    assert runs.pop() == "SELF-CHECK OK"
