"""Tests for experiments/unified_crosscheck.py.

The script lives outside ``scripts/``, so the repo's "no imports outside the
package" rule is unaffected here; every check drives the script through its
real CLI in a subprocess instead of importing it. The script exposes no
``--dry-run`` or ``--self-check`` switch, so the end-to-end test simply runs it
with ``--out <tmp_path>`` and inspects the products. Product checks against
``results/unified_crosscheck`` skip when that directory is absent, because
``results/`` is gitignored and a fresh checkout has no regenerated products.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "experiments" / "unified_crosscheck.py"
OUT = REPO / "results" / "unified_crosscheck"

ARTIFACTS = (
    "unified_cell_overlap.csv",
    "rank_correlation.csv",
    "overlap_stats.json",
    "provenance.json",
    "report.md",
)

CELL_COLUMNS = (
    "record_type", "unit_id", "species", "drug", "model", "aggregation", "knee_rank",
    "in_knee", "in_flip", "c_status", "c_n_test", "c_n_test_R", "c_n_test_S",
    "c_presence", "c_embedding", "c_delta_embedding", "c_delta_route", "b_family",
    "b_n_vec_cell", "b_n_test", "b_n_test_R", "b_n_test_S", "b_presence", "b_delta",
    "b_flip", "v_gate_pass", "b_families_n", "b_families_v2_n", "b_flips_n",
    "b_flips_n_v2", "b_presence_med", "b_delta_med", "match_code", "note",
)

CORR_COLUMNS = (
    "record_type", "aggregation", "w_presence", "w_delta", "n_cells", "n_distinct_x",
    "n_distinct_y", "rho", "ci_lo", "ci_hi", "n_boot_used", "verdict", "baseline_ref",
)


def _run(args, hashseed="0", timeout=300):
    env = dict(os.environ, PYTHONHASHSEED=hashseed)
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        env=env,
        cwd=REPO,
        timeout=timeout,
        check=False,
    )


@pytest.fixture(scope="module")
def out():
    if not OUT.exists():
        pytest.skip("results/ is gitignored; regenerate via experiments/unified_crosscheck.py")
    return OUT


def test_cli_writes_all_products_to_tmp_out(tmp_path):
    proc = _run(["--out", str(tmp_path)])
    assert proc.returncode == 0, proc.stderr
    for name in ARTIFACTS:
        path = tmp_path / name
        assert path.exists(), f"missing product {name}"
        assert path.stat().st_size > 0, f"empty product {name}"
        sidecar = tmp_path / f"{name}.sha256"
        assert sidecar.exists(), f"missing sidecar {name}.sha256"
        assert sidecar.stat().st_size > 0, f"empty sidecar {name}.sha256"
    assert "routable cells: 18" in proc.stdout
    assert "overlap verdict = partial" in proc.stdout
    assert "rank verdict = inconclusive" in proc.stdout


def test_column_contract(out):
    cells = pd.read_csv(out / "unified_cell_overlap.csv")
    corr = pd.read_csv(out / "rank_correlation.csv")
    assert tuple(cells.columns) == CELL_COLUMNS
    assert tuple(corr.columns) == CORR_COLUMNS


def test_cell_rows_group_by_record_type(out):
    # ``cell`` rows and ``family``/``aggregate`` rows use different ``match_code``
    # vocabularies, so a global drop_duplicates count would undercount.
    cells = pd.read_csv(out / "unified_cell_overlap.csv")
    counts = cells["record_type"].value_counts().to_dict()
    assert counts.get("cell") == 18
    assert counts.get("family", 0) > 0
    assert counts.get("aggregate", 0) > 0
    assert sum(counts.values()) == len(cells) == 69

    cell_codes = set(cells.loc[cells["record_type"] == "cell", "match_code"])
    assert cell_codes <= {"same_drug_credible_flip", "same_drug_no_flip"}
    assert cell_codes == {"same_drug_credible_flip", "same_drug_no_flip"}

    other_codes = set(cells.loc[cells["record_type"] != "cell", "match_code"])
    assert other_codes <= {"drug_in_knee", "drug_not_in_knee", "drug_axis_row"}


def test_rank_correlation_rows(out):
    corr = pd.read_csv(out / "rank_correlation.csv")
    assert len(corr) == 3
    grids = set(zip(corr["w_presence"].tolist(), corr["w_delta"].tolist()))
    assert grids == {(1.0, 1.0), (1.0, 2.0), (2.0, 1.0)}
    assert set(corr["n_cells"]) == {18}
    assert set(corr["verdict"]) == {"inconclusive"}
    assert corr["n_boot_used"].max() <= 2000
    assert set(corr["n_distinct_x"]) == {6}
    assert set(corr["n_distinct_y"]) == {18}


def test_overlap_stats_values(out):
    payload = json.loads((out / "overlap_stats.json").read_text())
    assert payload["n_routable_cells"] == 18
    assert payload["n_knee_cells_from_op"] == 7
    assert payload["verdict"] == "partial"
    assert payload["post_hoc"] is True
    assert payload["drug_axis"]["jaccard"] == pytest.approx(2 / 3)
    assert payload["exact_cell_hit"]["match_code"] == "n/a_c_has_no_family_axis"
    boot = payload["bootstrap"]
    assert boot["n"] == 2000
    assert boot["seed"] == 42
    assert boot["main_result"] is False
    assert boot["note"]


def test_provenance_contract(out):
    payload = json.loads((out / "provenance.json").read_text())
    expected = {
        "generated_by", "generated_at", "post_hoc", "post_hoc_note", "units_note",
        "bootstrap", "replay_status_breakdown", "routable_status_breakdown",
        "b_cells_total", "b_v_gate_note", "inputs", "columns", "sha256",
    }
    assert expected <= set(payload)
    assert payload["bootstrap"]["main_result"] is False
    assert re.fullmatch(r"[0-9a-f]{64}", payload["sha256"])
    rows = sorted(v["rows"] for v in payload["inputs"].values())
    assert rows == [8, 49, 66]
    for value in payload["inputs"].values():
        assert Path(value["path"]).name


def test_refuses_out_dir_outside_the_results_directory():
    probe = Path(REPO.anchor) / "unified_crosscheck_out_probe"
    proc = _run(["--out", str(probe)])
    assert "refusing --out" in proc.stderr, proc.stderr
    assert not probe.exists()