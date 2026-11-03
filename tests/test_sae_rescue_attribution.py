"""Regression: H4 SAE latent rescue attribution pure-logic via subprocess self-check.

The load-bearing logic (flip-rule cell membership from stored paired-delta CSVs,
equal-split latent activation aggregation, pooled-BH bookkeeping, the w-by-dict
decomposition identity, and AMRFinder functional-class parsing) is exercised via
subprocess CLI rather than a direct importlib load, following the
test_rescue_lineage_catalog / test_rescue_dose_response precedent (experiments/
scripts; test_ci_hygiene rule 4's whitelist is untouched).

``--self-check`` runs pure-logic helpers under two hash seeds against synthetic
inputs only; no gitignored artifact (embeddings, SAE weights, per-genome scores)
is read.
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
SCRIPT = REPO / "experiments" / "sae_rescue_attribution.py"


def _self_check(hashseed: str) -> str:
    env = dict(os.environ, PYTHONHASHSEED=hashseed)
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "--self-check"],
        capture_output=True, text=True, env=env, cwd=REPO, timeout=300,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    return proc.stdout.strip()


def test_self_check_passes_and_is_hash_seed_independent():
    assert SCRIPT.is_file(), f"missing {SCRIPT}"
    runs = {_self_check("0"), _self_check("424242")}
    assert len(runs) == 1, f"self-check output differs across hash seeds: {runs}"
    assert runs.pop() == "SELF-CHECK OK"
