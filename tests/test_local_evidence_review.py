"""Metric boundaries and heterogeneous claim-index paths, no model fitting."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
import local_evidence_review as mod  # noqa: E402


def test_known_probabilities_and_fixed_bins():
    pytest.importorskip("sklearn")
    value = mod.point_metrics([0, 1], [0.25, 0.75])
    assert value["auroc"] == value["average_precision"] == 1
    assert value["brier"] == pytest.approx(0.0625)
    assert value["ece10"] == pytest.approx(0.25)


def test_ties_do_not_gain_artificial_ranking():
    pytest.importorskip("sklearn")
    value = mod.point_metrics([0, 1], [0.5, 0.5])
    assert value["auroc"] == value["average_precision"] == 0.5
    assert value["brier"] == 0.25 and value["ece10"] == 0


def test_single_class_auc_ap_withheld_and_probability_one_in_last_bin():
    pytest.importorskip("sklearn")
    value = mod.point_metrics([1, 1], [1, 1])
    assert value["auroc"] is None and value["average_precision"] is None
    assert value["ece10"] == value["brier"] == 0
    assert value["n_R"] == 2 and value["n_S"] == 0


@pytest.mark.parametrize("probability", [[-0.1, 0.5], [0.5, 1.1], [float("nan"), 0.5]])
def test_invalid_probability_is_rejected(probability):
    pytest.importorskip("sklearn")
    with pytest.raises(ValueError, match="invalid probabilities"):
        mod.point_metrics([0, 1], probability)


def test_relative_and_repository_paths_and_changed_sources(tmp_path, monkeypatch):
    monkeypatch.setattr(mod, "REPO", tmp_path)
    for name in ["results/example/statistics/receipt.json", "results/example/statistics/table.csv",
                 "experiments/producer.py"]:
        p = tmp_path / name
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("original")
    expected = mod.sha(tmp_path / "experiments/producer.py")
    (tmp_path / "experiments/producer.py").write_text("updated")
    index = {"entries": [{"id": "example", "state": "COMPLETE",
                          "artifact": "results/example/statistics/receipt.json",
                          "artifact_sha256": expected,
                          "supporting_artifacts": {"table.csv": expected,
                                                   "experiments/producer.py": expected}}]}
    rows = mod.index_audit(index)
    assert [r["status"] for r in rows] == ["MATCH", "MATCH", "CHANGED"]
    assert rows[1]["path"] == "results/example/statistics/table.csv"


def test_nested_cohort_manifest_has_explicit_root(tmp_path, monkeypatch):
    monkeypatch.setattr(mod, "REPO", tmp_path)
    root = tmp_path / mod.SUPPORT_ROOTS["HAI_seq_sequence_screen_20261115"]
    artifact = root / "bvbrc_assembly/screen/summary.json"
    artifact.parent.mkdir(parents=True)
    artifact.write_text("primary")
    (root / "manifest.json").write_text("manifest")
    index = {"entries": [{"id": "HAI_seq_sequence_screen_20261115", "state": "COMPLETE",
                          "artifact": str(artifact.relative_to(tmp_path)),
                          "artifact_sha256": mod.sha(artifact),
                          "supporting_artifacts": {"manifest.json": mod.sha(root / "manifest.json")}}]}
    assert all(r["status"] == "MATCH" for r in mod.index_audit(index))
