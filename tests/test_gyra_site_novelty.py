"""Regression: gyrA site-level novelty (fq domain) via subprocess CLI.

Load-bearing logic of the frozen gyrA site-novelty plan (site parsing, V1/V2
reference vocabularies, the four novelty counters, presence-only vs augmented
arms, cell-macro AUROC with grouped genome bootstrap, verdict rules including
the empty-support ``FAIL_NULL_DEGENERATE`` gate, plan<->code sha binding) is
exercised through the CLI, following ``test_rescue_tem_newaxis.py``: the script
lives under ``experiments/``, so ``test_ci_hygiene`` rule 4's whitelist stays
untouched.

``--self-check`` and ``--dry-run`` both run on synthetic inputs only, so no
gitignored artifact is read and CI needs no rule-6 inventory entry.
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
SCRIPT = REPO / "experiments" / "gyra_site_novelty_eval.py"

PRODUCTS = (
    "gyra_token_census.csv",
    "novelty_census.csv",
    "arm_cells.csv",
    "paired_delta_macro.csv",
    "paired_delta_cells.csv",
    "arm_verdicts.csv",
    "dose_response.csv",
    "dose_response_stats.json",
    "gyra_site_novelty_report.md",
    "gyra_site_novelty_deviations.md",
    "provenance_gyra_site_novelty.json",
)


def _run(args, hashseed: str = "0") -> subprocess.CompletedProcess:
    env = dict(os.environ, PYTHONHASHSEED=hashseed)
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True, text=True, env=env, cwd=REPO, timeout=600,
        check=False,
    )


def test_self_check_passes_and_is_hash_seed_independent():
    assert SCRIPT.is_file(), f"missing {SCRIPT}"
    runs = {_run(["--self-check"], seed).stdout.strip() for seed in ("0", "424242")}
    assert len(runs) == 1, f"self-check output differs across hash seeds: {runs}"
    assert runs.pop() == "SELF-CHECK OK"


def test_dry_run_writes_all_products_and_sidecars():
    proc = _run(["--dry-run", "--n-boot", "200"])
    assert proc.returncode == 0, proc.stderr
    assert "DRY-RUN OK" in proc.stdout
    marker = "out="
    assert marker in proc.stdout
    tmp_root = Path(proc.stdout.split(marker)[-1].strip()).parent
    try:
        out = tmp_root / "out"
        missing = [name for name in PRODUCTS if not (out / name).is_file()]
        missing_side = [name for name in PRODUCTS if not (out / (name + ".sha256")).is_file()]
        assert not missing, f"missing products: {missing}"
        assert not missing_side, f"missing sha256 sidecars: {missing_side}"
        header = (out / "arm_verdicts.csv").read_text(encoding="utf-8").splitlines()[0]
        assert "verdict_code" in header and "contrast" in header
        report = (out / "gyra_site_novelty_report.md").read_text(encoding="utf-8")
        assert "gyrA" in report and "FAIL_NULL_DEGENERATE" in report
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)


def test_plan_code_sha_mismatch_fails_closed(tmp_path):
    plan = tmp_path / "prereg.md"
    plan.write_text(
        "代码 sha256（实值，回填于分析跑之前）：`" + "0" * 64 + "`\n", encoding="utf-8")
    proc = _run(["--mode", "all", "--prereg", str(plan), "--out-dir", str(tmp_path / "out")])
    assert proc.returncode != 0
    assert "plan<->code sha mismatch" in proc.stderr
    assert not (tmp_path / "out").exists()