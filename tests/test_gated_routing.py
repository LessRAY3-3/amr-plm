"""Regression: gated-routing (A3) pure-logic helpers via subprocess self-check.

The load-bearing logic of the novelty-gated router (gate-feature derivation,
threshold grid + OOF threshold learning incl. the degenerate-novelty
fallback, soft-weight shape, hard/soft routing, embedding cosine diagnostics)
is exercised via subprocess CLI rather than a direct importlib load, following
the test_rescue_decomposition.py / test_era_matched.py precedent (the script
lives under scripts/; test_ci_hygiene rule 4's whitelist is deliberately
untouched).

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
SCRIPT = REPO / "scripts" / "fusion_06_gated_routing.py"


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
