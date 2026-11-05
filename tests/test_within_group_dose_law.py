"""Tests for experiments/within_group_dose_law.py.

The script lives outside ``scripts/``, so the repo's "no imports outside the
package" rule is unaffected here; every check drives the script through its
real CLI in a subprocess instead of importing it. Product checks against
``results/within_group_dose_law`` skip when that directory is absent, because
``results/`` is gitignored and a fresh checkout has no regenerated products.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "experiments" / "within_group_dose_law.py"
OUT = REPO / "results" / "within_group_dose_law"

ARTIFACTS = (
    "family_group_fe.csv",
    "lineage_slopes.csv",
    "pooled_stats.json",
    "provenance.json",
    "report.md",
)


def test_help() -> None:
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "--help"],
        capture_output=True,
        text=True,
        cwd=str(REPO),
        timeout=600,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    for flag in ("--B", "--seed", "--prereg", "--out"):
        assert flag in proc.stdout


def test_artifacts() -> None:
    for name in ARTIFACTS:
        if not (OUT / name).exists():
            pytest.skip(f"{name} not in git; regenerate via experiments/within_group_dose_law.py")

    fe = pd.read_csv(OUT / "family_group_fe.csv")
    assert set(fe.columns) == {
        "family",
        "model",
        "beta",
        "ci_lo",
        "ci_hi",
        "n_rows",
        "n_genomes",
        "n_groups",
        "n_fit",
    }
    assert len(fe) == 6
    assert set(fe["family"]) == {"ctxm", "shv", "tem"}
    assert set(fe["model"]) == {"group_fe_raw", "group_fe_z"}
    assert fe[["beta", "ci_lo", "ci_hi"]].notna().all().all()
    assert ((fe["ci_lo"] <= fe["beta"]) & (fe["beta"] <= fe["ci_hi"])).all()

    lin = pd.read_csv(OUT / "lineage_slopes.csv")
    assert set(lin.columns) == {
        "family",
        "lineage",
        "n_genomes",
        "beta",
        "ci_lo",
        "ci_hi",
        "degenerate",
    }
    assert len(lin) == 8
    assert (lin["n_genomes"] >= 10).all()
    assert lin[["beta", "ci_lo", "ci_hi"]].notna().all().all()
    assert ((lin["ci_lo"] <= lin["beta"]) & (lin["beta"] <= lin["ci_hi"])).all()
    assert "none" not in set(lin["lineage"])

    for name in ARTIFACTS:
        assert (OUT / (name + ".sha256")).exists()