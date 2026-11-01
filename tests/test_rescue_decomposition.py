"""Regression: rescue_decomposition pure-logic helpers via subprocess self-check.

The gene-family parse (inventory family column + gene_symbol fallback), the
known/novel-family OOV classification and the rescue_class verdict are the
load-bearing logic of the Task-B rescue decomposition; a parse regression there
would silently move whole families between "rescued" and "not rescued".

The script lives under experiments/ (not scripts/), so per the
test_time_mechanism_oov.py / Batch F precedent it is exercised via subprocess
CLI rather than a direct importlib load (test_ci_hygiene rule 4 only whitelists
scripts/ — the whitelist is deliberately untouched). ``--self-check`` runs the
pure-logic helpers twice under different hash seeds against synthetic inputs
only; no gitignored artifact is read, so no rule-6 inventory entry is needed.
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
SCRIPT = REPO / "experiments" / "rescue_decomposition.py"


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
