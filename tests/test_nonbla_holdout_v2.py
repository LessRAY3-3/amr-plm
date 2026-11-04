"""Regression: the H2 extension (v2) non-bla holdout + dose-response chain.

Covers scripts/41_nonbla_holdout_splits_v2.py (new-symbol era-matched holdouts),
experiments/rescue_law_generalization_v2_eval.py (thin driver that rebinds the
frozen v1 protocol onto the v2 arms) and
experiments/rescue_law_generalization_v2_dose_response.py (diversity vs
rescue-amplitude dose-response over all 22 arms).

Like tests/test_nonbla_holdout.py, the load-bearing logic is exercised through
the subprocess CLI instead of by importing those scripts, so nothing here adds a
SCRIPTS_UNDER_TEST or RULE6_ARTIFACT_LOADS entry and no gitignored artifact is
touched: every self-check runs on synthetic inputs only and reads no repository
product, which keeps this green on a fresh CI checkout. Each check runs under
two different hash seeds and must print byte-identical output, which catches
iteration-order dependence in the split builder, in the rebind table and in the
rank-statistic bootstraps.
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
SCRIPTS = [
    REPO / "scripts" / "41_nonbla_holdout_splits_v2.py",
    REPO / "experiments" / "rescue_law_generalization_v2_eval.py",
    REPO / "experiments" / "rescue_law_generalization_v2_dose_response.py",
]
IDS = ["holdout_splits_v2", "eval_v2_driver", "dose_response_v2"]


def _self_check(script: Path, hashseed: str) -> str:
    """Run one script's pure-logic self-check under a given hash seed."""
    proc = subprocess.run(
        [sys.executable, str(script), "--self-check"],
        capture_output=True,
        text=True,
        cwd=REPO,
        timeout=300,
        env=dict(os.environ, PYTHONHASHSEED=hashseed),
    )
    assert proc.returncode == 0, (
        f"{script.name} --self-check rc={proc.returncode}\n"
        f"stdout:\n{proc.stdout}\nstderr:\n{proc.stderr}"
    )
    return proc.stdout.strip()


@pytest.mark.parametrize("script", SCRIPTS, ids=IDS)
def test_self_check_passes_and_is_hash_seed_independent(script: Path) -> None:
    assert script.is_file(), f"missing {script}"
    runs = {_self_check(script, "0"), _self_check(script, "424242")}
    assert len(runs) == 1, f"self-check output differs across hash seeds: {runs}"
    assert next(iter(runs)).splitlines()[-1] == "SELF-CHECK OK"


def test_dose_response_self_check_is_seed_stable_across_repeats() -> None:
    """The rank statistics carry an explicit seed; two identical invocations
    must agree, so the reported CIs and permutation p-values are reproducible
    from the command line alone."""
    script = REPO / "experiments" / "rescue_law_generalization_v2_dose_response.py"
    first = _self_check(script, "1")
    assert _self_check(script, "1") == first


def test_v2_scripts_do_not_rewrite_the_frozen_v1_products() -> None:
    """Red line: the extension is additive. Neither v2 script may name a v1
    output path as a write target -- they read them, and write only under the
    v2 directory with *_v2 / dose_response names."""
    forbidden = {
        "paired_delta_nonbla.csv",
        "cross_domain_replication.csv",
        "era_matching_quality_nonbla.csv",
        "novelty_census_nonbla.json",
        "provenance_generalization.json",
    }
    for script in SCRIPTS:
        text = script.read_text()
        for name in sorted(forbidden):
            if name in text:
                # allowed only inside a read-only comment/docstring context:
                # assert it is never passed to a write call
                for line in text.splitlines():
                    if name in line:
                        assert "write_text" not in line and "to_csv" not in line, (
                            f"{script.name} writes frozen v1 artifact {name}: {line}"
                        )
