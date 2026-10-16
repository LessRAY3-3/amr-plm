"""Pure-logic tests for scripts/24_ft_paired_delta.py (no sklearn/torch)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "amr_24_ft_delta", REPO / "scripts" / "24_ft_paired_delta.py")
m24 = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(m24)


def _preds_file(tmp_path, name, rows):
    f = tmp_path / name
    pd.DataFrame(rows).to_csv(f, index=False)
    return f


def test_aggregate_ft_preds_means_across_seeds(tmp_path):
    f1 = _preds_file(tmp_path, "s42.csv", [
        {"species": "Kp", "drug": "mero", "genome_id": "g1",
         "y_true": 1, "y_prob": 0.8},
        {"species": "Kp", "drug": "mero", "genome_id": "g2",
         "y_true": 0, "y_prob": 0.3},
    ])
    f2 = _preds_file(tmp_path, "s43.csv", [
        {"species": "Kp", "drug": "mero", "genome_id": "g1",
         "y_true": 1, "y_prob": 0.6},
        {"species": "Kp", "drug": "mero", "genome_id": "g2",
         "y_true": 0, "y_prob": 0.1},
    ])
    agg = m24.aggregate_ft_preds([f1, f2])
    assert len(agg) == 2
    g1 = agg[agg.genome_id == "g1"].iloc[0]
    assert g1.y_prob == pytest.approx(0.7)
    assert g1.n_seeds == 2
    assert g1.y_true == 1


def test_aggregate_ft_preds_conflicting_labels_raise(tmp_path):
    f1 = _preds_file(tmp_path, "a.csv", [
        {"species": "Kp", "drug": "mero", "genome_id": "g1",
         "y_true": 1, "y_prob": 0.8},
    ])
    f2 = _preds_file(tmp_path, "b.csv", [
        {"species": "Kp", "drug": "mero", "genome_id": "g1",
         "y_true": 0, "y_prob": 0.6},
    ])
    with pytest.raises(ValueError, match="conflicting y_true"):
        m24.aggregate_ft_preds([f1, f2])


def test_slug_to_cell_known_and_unknown():
    assert m24.slug_to_cell("klebsiella-pneumoniae-meropenem") == (
        "Klebsiella pneumoniae", "meropenem")
    assert m24.slug_to_cell("nonsense-slug") is None


def test_families_pattern_is_relative_repo_glob():
    for cfg in m24.FAMILIES.values():
        assert not cfg["pattern"].startswith("/")
        assert (REPO / cfg["pattern"].split("/")[0]).exists() or \
            cfg["pattern"].startswith("results")
