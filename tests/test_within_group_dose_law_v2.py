"""Within-group dose law v2: power/equivalence audit artifacts.

Subprocess-style tests (repo convention): the experiment CLI is invoked, never
imported; real-product tests skip-guard on gitignored ``results/`` paths.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "experiments" / "within_group_dose_law_v2.py"
OUT_DIR = REPO / "results" / "within_group_dose_law_v2"

PRODUCTS = (
    "equivalence_bounds.csv",
    "tem_downsampling.csv",
    "main_protocol_runs.csv",
    "main_protocol_summary.csv",
    "pooled_stats_v2.json",
    "report.md",
    "provenance.json",
)


def test_real_artifacts_present():
    if not OUT_DIR.exists():
        pytest.skip("results/within_group_dose_law_v2 not in git; regenerate via experiments/within_group_dose_law_v2.py")
    for name in PRODUCTS:
        assert (OUT_DIR / name).is_file(), name
        assert (OUT_DIR / f"{name}.sha256").is_file(), f"{name}.sha256"


def test_refuses_overwrite(tmp_path):
    (tmp_path / "report.md").write_text("sentinel\n")
    res = subprocess.run(
        [sys.executable, str(SCRIPT), "--out", str(tmp_path)],
        cwd=str(REPO), capture_output=True, text=True, timeout=600,
    )
    assert res.returncode != 0
    assert "refusing to overwrite" in res.stderr
    assert (tmp_path / "report.md").read_text() == "sentinel\n"
