"""Regression: risk-coverage curve + operating-point menu via subprocess CLI.

Load-bearing logic of the descriptive H3 deployment replay addendum (per-cell
30% budget replay, the three score orderings, the labelled-row coverage axis,
the four coverage tiers, the knee rule and the deployable OOF counterpart) is
exercised through ``experiments/risk_coverage_menu.py``, following
``test_gyra_site_novelty.py``: the script lives under ``experiments/``, so
``test_ci_hygiene`` rule 4's whitelist stays untouched.

``--self-check`` and ``--dry-run`` both run on synthetic inputs only, so no
gitignored artifact is read and CI needs no rule-6 inventory entry.
``--no-figures`` keeps the run importable without matplotlib (CI has none).
"""
from __future__ import annotations

import importlib.util
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("numpy")
pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "experiments" / "risk_coverage_menu.py"

PRODUCTS = (
    "report.md",
    "curve_data.csv",
    "operating_points.csv",
    "provenance.json",
)
FIGURES = ("fig_risk_coverage.png", "fig_operating_menu.png")


def _run(args, hashseed: str = "0") -> subprocess.CompletedProcess:
    env = dict(os.environ, PYTHONHASHSEED=hashseed)
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True, text=True, env=env, cwd=REPO, timeout=600,
        check=False,
    )


def _dry_run(args=("--dry-run",)) -> Path:
    proc = _run(list(args))
    assert proc.returncode == 0, proc.stderr
    assert "DRY-RUN OK" in proc.stdout
    marker = "out="
    assert marker in proc.stdout
    out = Path(proc.stdout.split(marker)[-1].strip())
    assert out.is_dir(), f"dry-run out dir missing: {out}"
    return out


def test_self_check_passes_and_is_hash_seed_independent():
    assert SCRIPT.is_file(), f"missing {SCRIPT}"
    runs = {_run(["--self-check"], seed).stdout.strip() for seed in ("0", "424242")}
    assert len(runs) == 1, f"self-check output differs across hash seeds: {runs}"
    assert runs.pop() == "SELF-CHECK OK"


def test_dry_run_writes_products_and_sidecars():
    out = _dry_run()
    tmp_root = out.parent
    try:
        missing = [name for name in PRODUCTS if not (out / name).is_file()]
        missing_side = [name for name in PRODUCTS if not (out / (name + ".sha256")).is_file()]
        assert not missing, f"missing products: {missing}"
        assert not missing_side, f"missing sha256 sidecars: {missing_side}"

        curve_header = (out / "curve_data.csv").read_text(encoding="utf-8").splitlines()[0]
        for col in ("coverage_frac_labelled_rows", "n_sig_regressed", "score_name"):
            assert col in curve_header, f"curve_data.csv missing {col}"

        op_header = (out / "operating_points.csv").read_text(encoding="utf-8").splitlines()[0]
        for col in ("tier", "selection", "role"):
            assert col in op_header, f"operating_points.csv missing {col}"
        op_rows = (out / "operating_points.csv").read_text(encoding="utf-8").splitlines()[1:]
        assert len(op_rows) == 8, f"expected 4 tiers x 2 selections, got {len(op_rows)}"

        report = (out / "report.md").read_text(encoding="utf-8")
        assert "descriptive" in report and "knee" in report
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)


def test_figures_are_optional_and_sidecar_bound():
    out = _dry_run(("--dry-run", "--no-figures"))
    tmp_root = out.parent
    try:
        assert not [name for name in FIGURES if (out / name).exists()]
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)

    if importlib.util.find_spec("matplotlib") is None:
        pytest.skip("matplotlib not installed; --no-figures path covered above")

    out = _dry_run()
    tmp_root = out.parent
    try:
        for name in FIGURES:
            assert (out / name).is_file(), f"missing figure {name}"
            sidecar = out / (name + ".sidecar.json")
            assert sidecar.is_file(), f"missing sidecar for {name}"
            assert (out / (name + ".sha256")).is_file()
            assert (out / (name + ".sidecar.json.sha256")).is_file()
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)