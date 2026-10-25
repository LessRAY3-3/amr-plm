"""Pure-logic tests for scripts/24_ft_paired_delta.py (mocked m16; no torch)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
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
    with pytest.raises(ValueError, match="unknown cell slug"):
        m24.slug_to_cell("nonsense-slug")


def test_families_pattern_is_relative_repo_glob():
    for cfg in m24.FAMILIES.values():
        assert not cfg["pattern"].startswith("/")
        assert (REPO / cfg["pattern"].split("/")[0]).exists() or \
            cfg["pattern"].startswith("results")


# ------------------------------------------------ per-genome preds dump


def _mock_m16():
    class M16:
        BOOT_SEED = 7

        @staticmethod
        def _seed_scores(model, X_tr, y_tr, X_te, seeds):
            n = X_te.shape[0]
            return [np.full(n, 0.4 + 0.2 * i) for i in range(len(seeds))]

        @staticmethod
        def metric_fn(name, y, score):
            return 0.5

        @staticmethod
        def paired_bootstrap_delta(y_te, s_ft, s_p, metric, n_boot=10_000,
                                   seed=0, groups=None):
            return 0.1, 0.0, 0.2

    return M16


def _run_mock_cell_rows(dump_dir=None):
    pytest.importorskip("sklearn")  # DictVectorizer inside cell_rows
    labels = pd.DataFrame({
        "species": ["Klebsiella pneumoniae"] * 4,
        "drug": ["meropenem"] * 4,
        "genome_id": ["g_tr0", "g_tr1", "g_te0", "g_te1"],
        "sir": ["S", "R", "R", "S"],
    })
    sp = {
        "train_idx": np.array([0, 1]),
        "test_idx": np.array([2, 3]),
        "group_ids": np.array(["c1", "c1", "c2", "c2"]),
        "split_name": "random",
    }
    records = {g: {"blaKPC": 1.0} for g in labels.genome_id}
    ft_cell = pd.DataFrame({
        "genome_id": ["g_te0", "g_te1"],
        "y_true": [1, 0],
        "y_prob": [0.9, 0.2],
    })
    return m24.cell_rows(
        _mock_m16(), labels, sp,
        {"split": "random", "group_key": "cluster40"}, records,
        "Klebsiella pneumoniae", "meropenem", ft_cell,
        ("logreg",), (42, 43, 44), 10, "deadbeef",
        dump_dir=dump_dir, family="ft03")


def test_cell_rows_without_dump_writes_no_files(monkeypatch, tmp_path):
    def _boom(*a, **k):
        raise AssertionError("dump_cell_preds must not run when dump_dir=None")

    monkeypatch.setattr(m24, "dump_cell_preds", _boom)
    rows = _run_mock_cell_rows(dump_dir=None)
    assert rows[0]["status"] == "OK"
    assert rows[0]["n_test_ft"] == 2
    assert list(tmp_path.iterdir()) == []


def test_cell_rows_dump_writes_score_csv(tmp_path):
    rows = _run_mock_cell_rows(dump_dir=tmp_path)
    assert rows[0]["status"] == "OK"
    files = sorted(tmp_path.glob("*.csv"))
    assert [f.name for f in files] == [
        "ft03_klebsiella-pneumoniae_meropenem_logreg.csv"]
    df = pd.read_csv(files[0], dtype={"genome_id": str})
    assert list(df.columns) == [
        "genome_id", "y_true", "group", "s_ft", "s_presence"]
    assert df.genome_id.tolist() == ["g_te0", "g_te1"]  # ft test rows only
    assert df.y_true.tolist() == [1, 0]
    assert df.group.tolist() == ["c2", "c2"]
    assert df.s_ft.tolist() == pytest.approx([0.9, 0.2])
    # 3-seed mean of [0.4, 0.6, 0.8]
    assert df.s_presence.tolist() == pytest.approx([0.6, 0.6])


def test_dump_cell_preds_slug_and_columns(tmp_path):
    frame = pd.DataFrame({
        "genome_id": ["g1"], "y_true": [1], "group": ["c1"],
        "s_ft": [0.5], "s_presence": [0.4],
    })
    out = m24.dump_cell_preds(
        tmp_path / "nested", "ft03", "Klebsiella pneumoniae",
        "piperacillin/tazobactam", "xgb", frame)
    assert out.name == (
        "ft03_klebsiella-pneumoniae_piperacillin-tazobactam_xgb.csv")
    back = pd.read_csv(out, dtype={"genome_id": str})
    assert list(back.columns) == list(frame.columns)
    assert len(back) == 1
