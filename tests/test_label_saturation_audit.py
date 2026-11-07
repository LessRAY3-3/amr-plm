"""Regression: label saturation audit thresholds via the real CLI on a synthetic fixture."""

import csv
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "experiments" / "label_saturation_audit.py"

PER_GENOME_COLUMNS = ["family", "cell", "y", "presence_margin", "rescue_contrib"]


def _as_bool(text):
    return text.strip().lower() in {"true", "1"}


def _write_csv(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=header)
        writer.writeheader()
        writer.writerows(rows)


def _fixture_rows():
    rows = []

    def add(family, cell, labels):
        for i, y in enumerate(labels):
            rows.append(
                {
                    "family": family,
                    "cell": cell,
                    "y": y,
                    "presence_margin": round(0.10 + 0.01 * i, 4),
                    "rescue_contrib": round(0.001 * (i + 1), 6),
                }
            )

    add("ctxm", "Escherichia coli|ampicillin", [0] * 5)
    add("ctxm", "Klebsiella pneumoniae|ceftriaxone", [1] * 5)
    add("shv", "Escherichia coli|ampicillin", [0] * 19 + [1])
    add("shv", "Klebsiella pneumoniae|ceftazidime", [1] * 19 + [0])
    add("tem", "Escherichia coli|ampicillin", [0] * 5 + [1] * 5)
    return rows


def test_cli_thresholds_on_synthetic_cells(tmp_path):
    per_genome = tmp_path / "per_genome.csv"
    _write_csv(per_genome, PER_GENOME_COLUMNS, _fixture_rows())
    cells = tmp_path / "cells_annotated.csv"
    _write_csv(cells, ["family", "cell", "raw_within_cell_beta"], [])
    out_dir = tmp_path / "out"

    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--per-genome",
            str(per_genome),
            "--cells-annotated",
            str(cells),
            "--out-dir",
            str(out_dir),
        ],
        cwd=str(REPO),
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert proc.returncode == 0, proc.stderr
    assert "[self-check]" in proc.stdout
    assert "[verdict]" in proc.stdout

    report = out_dir / "report.md"
    stats_csv = out_dir / "cell_label_stats.csv"
    subset_csv = out_dir / "expressible_subset.csv"
    assert report.exists()
    assert stats_csv.exists()
    assert subset_csv.exists()
    assert report.stat().st_size > 0

    with stats_csv.open(encoding="utf-8", newline="") as fh:
        stats = {(r["family"], r["cell"]): r for r in csv.DictReader(fh)}

    expected = {
        ("ctxm", "Escherichia coli|ampicillin"): (True, False),
        ("ctxm", "Klebsiella pneumoniae|ceftriaxone"): (True, False),
        ("shv", "Escherichia coli|ampicillin"): (False, True),
        ("shv", "Klebsiella pneumoniae|ceftazidime"): (False, True),
        ("tem", "Escherichia coli|ampicillin"): (False, True),
    }
    assert set(stats) == set(expected)
    for key, (saturated, expressible) in expected.items():
        assert _as_bool(stats[key]["saturated"]) == saturated, key
        assert _as_bool(stats[key]["expressible"]) == expressible, key

    with subset_csv.open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        fieldnames = tuple(reader.fieldnames or ())
        subset = list(reader)
    assert fieldnames == (
        "family",
        "cell",
        "slope_all",
        "slope_expressible",
        "sign_all",
        "sign_expressible",
        "flipped",
    )
    for row in subset:
        assert (row["family"], row["cell"]) in expected


def test_real_artifacts_present():
    report = REPO / "results" / "label_saturation_audit" / "report.md"
    if not report.exists():
        pytest.skip("artifact not in git; regenerate via experiments/label_saturation_audit.py")
    stats = REPO / "results" / "label_saturation_audit" / "cell_label_stats.csv"
    if not stats.exists():
        pytest.skip("artifact not in git; regenerate via experiments/label_saturation_audit.py")
    subset = REPO / "results" / "label_saturation_audit" / "expressible_subset.csv"
    if not subset.exists():
        pytest.skip("artifact not in git; regenerate via experiments/label_saturation_audit.py")
    assert report.stat().st_size > 0
    assert stats.stat().st_size > 0
    assert subset.stat().st_size > 0