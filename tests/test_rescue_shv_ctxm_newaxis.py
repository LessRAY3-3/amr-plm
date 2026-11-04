"""Regression: B4b.2c SHV/CTX-M new-axis confirmation via subprocess CLI.

The load-bearing logic of the frozen SHV/CTX-M extrapolation plan is exercised
through the CLI rather than an importlib load, following
``test_rescue_tem_newaxis.py`` / ``test_gyra_site_novelty.py``: the script lives
under ``experiments/``, so ``test_ci_hygiene`` rule 4's whitelist stays
untouched.

Covered here:
  * ``--self-check`` — pure logic (presence-margin axis, per-arm gate-axis
    rollup, the frozen extrapolation ladder L_FAMILY / L_PARTIAL_A /
    L_PARTIAL_B / L_TEM_ONLY / L_DEGENERATE / L_UNCLASSIFIED, functional-class
    parsing + priority, CTX-M median-identity group assignment with its
    ``unassigned`` fallback, small-n class degeneracy, cell-demeaned one-hot
    OLS contrast recovery) under two different hash seeds;
  * ``--dry-run`` — the whole analysis + product-write path on an in-memory
    synthetic face (8 products + sha256 sidecars, verdict vocabulary present,
    CTX-M lineage axis stamped descriptive and out of the verdict).

Both modes run on synthetic inputs only, so no gitignored artifact is read and
CI needs no rule-6 inventory entry.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("numpy")
pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "experiments" / "rescue_shv_ctxm_newaxis_eval.py"

PRODUCTS = (
    "shv_ctxm_newaxis_confirmation_fits.csv",
    "shv_ctxm_newaxis_class_effects.csv",
    "shv_ctxm_newaxis_arm_verdict.csv",
    "shv_ctxm_newaxis_extrapolation.csv",
    "shv_ctxm_newaxis_per_genome.csv",
    "shv_ctxm_newaxis_report.md",
    "shv_ctxm_newaxis_deviations.md",
    "shv_ctxm_newaxis_provenance.json",
)


def _run(args, hashseed: str = "0") -> subprocess.CompletedProcess:
    env = dict(os.environ, PYTHONHASHSEED=hashseed)
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True, text=True, env=env, cwd=REPO, timeout=900,
        check=False,
    )


def test_self_check_passes_and_is_hash_seed_independent():
    assert SCRIPT.is_file(), f"missing {SCRIPT}"
    runs = {_run(["--self-check"], seed).stdout.strip()
            for seed in ("0", "424242")}
    assert len(runs) == 1, f"self-check output differs across hash seeds: {runs}"
    assert runs.pop() == "SELF-CHECK OK"


def test_dry_run_writes_all_products_with_sidecars():
    proc = _run(["--dry-run", "--n-boot", "200"])
    assert proc.returncode == 0, proc.stderr
    assert "DRY-RUN OK" in proc.stdout
    marker = "out="
    assert marker in proc.stdout
    tmp_root = Path(proc.stdout.split(marker)[-1].strip()).parent
    try:
        out = tmp_root  # the printed path is <tmp>/out/<provenance>.json
        missing = [n for n in PRODUCTS if not (out / n).is_file()]
        missing_side = [n for n in PRODUCTS
                        if not (out / (n + ".sha256")).is_file()]
        assert not missing, f"missing products: {missing}"
        assert not missing_side, f"missing sha256 sidecars: {missing_side}"

        report = (out / "shv_ctxm_newaxis_report.md").read_text(encoding="utf-8")
        for token in ("外推等级", "descriptive", "CTX-M", "谱系律",
                      "cell-level 非独立"):
            assert token in report, f"report lost frozen token {token}"

        extrap = (out / "shv_ctxm_newaxis_extrapolation.csv").read_text(
            encoding="utf-8").splitlines()
        assert "extrapolation_level" in extrap[0]
        assert "ctxm_lineage_axis_status" in extrap[0]
        assert "descriptive_downgraded_at_prereg" in extrap[1]
        level = extrap[1].split(",")[0]
        assert level.startswith("L_"), level
        assert level in report, f"report does not carry realized level {level}"

        header = (out / "shv_ctxm_newaxis_arm_verdict.csv").read_text(
            encoding="utf-8").splitlines()[0]
        for col in ("arm_key", "arm_verdict", "signal_axes", "H2_gate_role"):
            assert col in header, f"arm_verdict.csv lost column {col}"

        fits_header = (out / "shv_ctxm_newaxis_confirmation_fits.csv").read_text(
            encoding="utf-8").splitlines()[0]
        for col in ("in_verdict", "gate_role", "arm_key"):
            assert col in fits_header, f"fits.csv lost column {col}"
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)