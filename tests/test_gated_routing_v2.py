"""Regression: A4 three-way routing pure-logic helpers via subprocess self-check.

Mirrors test_gated_routing.py (A3): the load-bearing logic (margin gate on
t=-1, secondary zs thresholds, three-way route application, n_mut helpers)
is exercised via subprocess CLI rather than a direct importlib load so the
script stays free of test-time import coupling and test_ci_hygiene's
whitelist is deliberately untouched.

``--self-check`` runs under two PYTHONHASHSEED values against synthetic
inputs only; no gitignored artifact is read.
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
SCRIPT = REPO / "scripts" / "fusion_07_three_way_routing.py"


def _self_check(hashseed: str) -> str:
    env = dict(os.environ, PYTHONHASHSEED=hashseed)
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "--self-check"],
        capture_output=True, text=True, env=env, cwd=REPO, timeout=300, check=False,
    )
    assert proc.returncode == 0, proc.stderr
    return proc.stdout.strip()


def test_self_check_passes_and_is_hash_seed_independent():
    assert SCRIPT.is_file(), f"missing {SCRIPT}"
    runs = {_self_check("0"), _self_check("424242")}
    assert len(runs) == 1, f"self-check output differs across hash seeds: {runs}"
    assert runs.pop() == "SELF-CHECK OK"
