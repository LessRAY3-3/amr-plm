"""Regression: knee x V>=2 cross-check via subprocess CLI.

The load-bearing logic of the descriptive C/B cross-check (tie-aware Spearman,
the seeded bootstrap interval, drug-axis Jaccard, the B-rule counterfactual
selector, the three-way linkage verdict, and the report builder) runs through
``experiments/knee_v2_crosscheck.py``. Following ``test_rescue_cell_portrait.py``
the script lives under ``experiments/``, so the CI-hygiene rule-4 whitelist
(which only covers ``scripts/``) stays untouched, and nothing here importlib-
loads the script: every test drives it as a subprocess.

``--self-check`` and ``--dry-run`` both build synthetic tables, so CI never
reads a gitignored ``results/`` artifact. A separate test pins the write-scope
guard: the script refuses any ``--out`` that is neither its own results
directory nor a temp dir, which keeps "zero overwrite of existing results"
mechanical rather than documentary.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "experiments" / "knee_v2_crosscheck.py"


def _run(args: list[str], hashseed: str = "0", timeout: int = 300):
    env = dict(os.environ, PYTHONHASHSEED=hashseed)
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True, text=True, env=env, cwd=REPO, timeout=timeout,
        check=False,
    )


def _self_check(hashseed: str) -> str:
    proc = _run(["--self-check"], hashseed)
    assert proc.returncode == 0, proc.stderr
    return proc.stdout.strip()


def test_self_check_passes_and_is_hash_seed_independent():
    assert SCRIPT.is_file(), f"missing {SCRIPT}"
    runs = {_self_check("0"), _self_check("424242")}
    assert len(runs) == 1, f"self-check output differs across hash seeds: {runs}"
    assert runs.pop() == "SELF-CHECK OK"


def test_self_check_is_reproducible_across_repeats():
    """The bootstrap carries an explicit seed, so two identical CLI invocations
    must agree — the reported intervals are reproducible from the CLI alone."""
    assert _self_check("1") == _self_check("1")


def test_dry_run_writes_the_three_products(tmp_path: Path):
    """Synthetic end-to-end: both CSVs parse, the verdict line is emitted, and
    the column contract documented in the stats sidecar matches the headers."""
    proc = _run(["--dry-run"])
    assert proc.returncode == 0, proc.stderr
    line = proc.stdout.strip().splitlines()[-1]
    assert line.startswith("DRY-RUN OK out="), line
    assert "verdict=" in line, line

    out = Path(line.split("out=", 1)[1].split(" verdict=")[0])
    for name in ("report.md", "cell_overlap.csv", "rank_correlation.csv"):
        assert (out / name).is_file(), f"missing product {name}"

    overlap = pd.read_csv(out / "cell_overlap.csv")
    assert {"knee_cell", "b_flip_cell", "drug_axis"} == set(overlap["record_type"])
    assert len(overlap) == 3 + 2 + 4  # synthetic knee / flips / C drug axis
    assert overlap["match_code"].notna().all()

    corr = pd.read_csv(out / "rank_correlation.csv")
    assert len(corr) == 16
    assert corr["rho"].notna().all()
    assert set(corr["scope"]) == {"c18_model_cell", "c6_drug"}

    report = (out / "report.md").read_text(encoding="utf-8")
    assert "## 0. 一句话判定" in report and "## 9." in report


def test_refuses_out_dir_outside_the_crosscheck_directory():
    """Red line: the script may only write its own results directory or a temp
    dir. The probe path lives outside the repo and is refused before any mkdir,
    so a denied run leaves nothing behind."""
    probe = Path(REPO.anchor) / "knee_v2_crosscheck_out_probe"
    proc = _run(["--out", str(probe), "--dry-run"])
    assert proc.returncode != 0, proc.stdout
    assert "refusing --out" in proc.stderr, proc.stderr
    assert not probe.exists(), f"guard failed open: {probe} was created"