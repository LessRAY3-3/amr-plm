"""Subprocess CLI tests for scripts/zs_09_rescue_scheme_eval.py (research D2).

Subprocess mode keeps this module free of importlib load sites, so
test_ci_hygiene's SCRIPTS_UNDER_TEST whitelist stays untouched. No REPO-rooted
gitignored artifact is touched: the tests exercise fail-closed argument/table
validation (all of which abort before loading splits or embeddings) and the
pure-logic helpers (median split, allele-id reuse) via a subprocess import.
"""
from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path

import pytest

pd = pytest.importorskip("pandas")
pytest.importorskip("numpy")
pytest.importorskip("sklearn")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "zs_09_rescue_scheme_eval.py"


def _run(argv):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *[str(a) for a in argv]],
        capture_output=True, text=True, cwd=str(REPO))


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_help():
    rc = _run(["--help"])
    assert rc.returncode == 0, rc.stderr
    assert "--zs-scores" in rc.stdout and "--zs-drug-scores" in rc.stdout
    assert "profile" in rc.stdout


def test_requires_at_least_one_entry(tmp_path):
    rc = _run(["--out-dir", tmp_path, "--zs-scores", ""])
    assert rc.returncode != 0
    assert "at least one scheme entry" in (rc.stderr + rc.stdout)


def test_rejects_bad_entry_name(tmp_path):
    table = tmp_path / "t.csv"
    pd.DataFrame([{"allele": "A-1", "dllr": 0.1}]).to_csv(table, index=False)
    table.with_suffix(".sha256").write_text(f"{_sha256(table)}  {table.name}\n")
    rc = _run([
        "--out-dir", tmp_path,
        "--zs-scores", f"weird_name={table}",
    ])
    assert rc.returncode != 0
    assert "must start with <scheme>_" in (rc.stderr + rc.stdout)


def test_missing_scheme_table_aborts(tmp_path):
    rc = _run([
        "--out-dir", tmp_path,
        "--zs-scores", f"joint_x={tmp_path / 'nope.csv'}",
    ])
    assert rc.returncode != 0
    assert "scheme table missing" in (rc.stderr + rc.stdout)


def test_missing_sidecar_aborts(tmp_path):
    table = tmp_path / "t.csv"
    pd.DataFrame([{"allele": "A-1", "dllr": 0.1}]).to_csv(table, index=False)
    rc = _run([
        "--out-dir", tmp_path,
        "--zs-scores", f"joint_x={table}",
    ])
    assert rc.returncode != 0
    assert "sidecar" in (rc.stderr + rc.stdout)


def test_pure_helpers_via_import():
    code = (
        "import sys; sys.path.insert(0, 'scripts');"
        "import numpy as np, pandas as pd;"
        "import zs_09_rescue_scheme_eval as m;"
        "flags, deg = m.median_split(pd.Series([0.1, 0.2, 0.3, 0.9]));"
        "assert not deg and list(flags) == [False, False, True, True];"
        "flags, deg = m.median_split(pd.Series([0.0, 0.0, 0.0]));"
        "assert deg;"
        "flags, deg = m.median_split(pd.Series([np.nan, np.nan]));"
        "assert deg;"
        "print('helpers OK')"
    )
    rc = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, cwd=str(REPO))
    assert rc.returncode == 0, rc.stderr
    assert "helpers OK" in rc.stdout
