"""Regression: the rescue-router artifact + deployment replay stay self-consistent.

Both carriers are exercised through their ``--self-check`` CLI in a subprocess
(same convention as test_gated_routing_v3.py) so the scripts keep zero test-time
import coupling and tests/test_ci_hygiene.py's whitelist stays untouched. The
self-checks read no gitignored repository artifact, so they run identically in
CI; running under two PYTHONHASHSEED values guards the dict/set-derived feature
and family orderings the router depends on.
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
SCRIPTS = (
    REPO / "scripts" / "36_rescue_router_predict.py",
    REPO / "experiments" / "router_deployment_replay.py",
)


def _self_check(script: Path, hashseed: str) -> str:
    env = dict(os.environ, PYTHONHASHSEED=hashseed)
    proc = subprocess.run(
        [sys.executable, str(script), "--self-check"],
        capture_output=True, text=True, env=env, cwd=REPO, timeout=600, check=False,
    )
    assert proc.returncode == 0, f"{script.name} self-check failed:\n{proc.stderr}"
    return proc.stdout.strip()


@pytest.mark.parametrize("script", SCRIPTS, ids=lambda p: p.name)
def test_self_check_passes_and_is_hash_seed_independent(script: Path):
    assert script.is_file(), f"missing {script}"
    runs = {_self_check(script, "0"), _self_check(script, "424242")}
    assert len(runs) == 1, f"self-check output differs across hash seeds: {runs}"
    assert runs.pop() == "SELF-CHECK OK"


@pytest.mark.parametrize("script", SCRIPTS, ids=lambda p: p.name)
def test_top_level_imports_stay_light(script: Path):
    """Router scripts load sklearn/scipy/xgboost lazily, never at import time."""
    import ast

    tree = ast.parse(script.read_text(encoding="utf-8"), filename=str(script))
    heavy = {"sklearn", "scipy", "xgboost", "torch"}
    at_import = set()
    for node in tree.body:
        if isinstance(node, ast.Import):
            at_import |= {a.name.split(".")[0] for a in node.names}
        elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
            at_import.add(node.module.split(".")[0])
    assert not (at_import & heavy), f"heavy top-level import in {script.name}: {at_import}"
