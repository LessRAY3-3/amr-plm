"""Regression: non-bla family-holdout pipeline (rescue-law generalization).

The H2 rescue rule was established in the beta-lactamase space; checking
whether it generalises runs through scripts/37..40 and
experiments/rescue_law_generalization_eval.py.

Like tests/test_era_matched.py, the load-bearing logic is exercised through the
subprocess CLI rather than by importing those scripts. Each script's self-check
runs on synthetic inputs only and reads no repository artifact, so this test is
green on a fresh checkout. Each check runs under two different hash seeds and
must print byte-identical output, which catches iteration-order dependence in
the frozen split and in the verdict helpers.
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
SCRIPTS = [
    REPO / "scripts" / "37_nonbla_amr_calls.py",
    REPO / "scripts" / "38_nonbla_space.py",
    REPO / "scripts" / "39_nonbla_embeddings.py",
    REPO / "scripts" / "40_nonbla_holdout_splits.py",
    REPO / "experiments" / "rescue_law_generalization_eval.py",
]
IDS = ["amr_calls", "space", "embeddings", "holdout_splits", "eval"]


def _self_check(script: Path, hashseed: str) -> str:
    """Run one script's pure-logic self-check under a given hash seed."""
    proc = subprocess.run(
        [sys.executable, str(script), "--self-check"],
        capture_output=True,
        text=True,
        cwd=REPO,
        timeout=300,
        env=dict(os.environ, PYTHONHASHSEED=hashseed),
    )
    assert proc.returncode == 0, (
        f"{script.name} --self-check rc={proc.returncode}\n"
        f"stdout:\n{proc.stdout}\nstderr:\n{proc.stderr}"
    )
    return proc.stdout.strip()


@pytest.mark.parametrize("script", SCRIPTS, ids=IDS)
def test_self_check_passes_and_is_hash_seed_independent(script: Path) -> None:
    assert script.is_file(), f"missing {script}"
    runs = {_self_check(script, "0"), _self_check(script, "424242")}
    assert len(runs) == 1, f"self-check output differs across hash seeds: {runs}"
    assert runs.pop() == "SELF-CHECK OK"
