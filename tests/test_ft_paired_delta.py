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


# Known on-disk product shapes from win4070 / m3max runs (results/ is gitignored,
# so the layout is mocked below and the real tree is only cross-checked when the
# artifacts happen to be present on the machine).
FAMILY_SAMPLE_PATHS = {
    "ft03": [
        "results/ft03/s42/preds_random.csv",
        "results/ft03/s43/preds_random.csv",
        "results/ft03/s44/preds_random.csv",
    ],
    "ft01": [
        "results/ft01/klebsiella-pneumoniae-meropenem/s42/preds_random.csv",
        "results/ft01/escherichia-coli-aztreonam/s44/preds_random.csv",
    ],
    "ft02": [
        "results/ft02/klebsiella-pneumoniae-meropenem/s42/preds_random.csv",
    ],
    "ft_tier1": [
        "results/ft_tier1/klebsiella-pneumoniae-meropenem/s42/preds_random.csv",
    ],
    "ft_tier4": [
        "results/ft_tier4/klebsiella-pneumoniae-meropenem/s43/preds_random.csv",
    ],
    "ft03_clonal": [
        "results/ft03_clonal/preds_genome_clonal_s43.csv",
        "results/ft03_clonal/preds_genome_clonal_ckpt42.csv",
    ],
    "ft01_family": [
        "results/ft01_family/klebsiella-pneumoniae-meropenem/s42/preds_family.csv",
        "results/ft01_family/escherichia-coli-aztreonam/s44/preds_family.csv",
    ],
    "ft01_time": [
        "results/ft01_time/klebsiella-pneumoniae-meropenem/s43/preds_time.csv",
    ],
    "ft02_family": [
        "results/ft02_family/escherichia-coli-ceftazidime/s42/preds_family.csv",
    ],
    "ft02_time": [
        "results/ft02_time/klebsiella-pneumoniae-ertapenem/s42/preds_time.csv",
    ],
    "ft_tier1_family": [
        "results/ft_tier1_family/klebsiella-pneumoniae-meropenem/s42/preds_family.csv",
    ],
    "ft_tier1_time": [
        "results/ft_tier1_time/escherichia-coli-ceftazidime/s42/preds_time.csv",
    ],
    "ft_tier4_family": [
        "results/ft_tier4_family/"
        "klebsiella-pneumoniae-piperacillin-tazobactam/s44/preds_family.csv",
    ],
    "ft_tier4_time": [
        "results/ft_tier4_time/escherichia-coli-aztreonam/s42/preds_time.csv",
    ],
    "ft03_family": [
        "results/ft03_family/s42/preds_family.csv",
        "results/ft03_family/s43/preds_family.csv",
        "results/ft03_family/s44/preds_family.csv",
    ],
    "ft03_time": [
        "results/ft03_time/s42/preds_time.csv",
    ],
}

FAMILY_DECOY_PATHS = {
    "ft03": [
        "results/ft03/preds_random.csv",  # flat file, missing the s* seed dir
        "results/ft03/s42/preds_genome_clonal_s42.csv",  # clonal name in ft03 tree
    ],
    "ft01": [
        "results/ft01/s42/preds_random.csv",  # missing the cell-slug level
    ],
    "ft02": [
        "results/ft02/s42/preds_random.csv",
    ],
    "ft_tier1": [
        "results/ft_tier1/s42/preds_random.csv",
    ],
    "ft_tier4": [
        "results/ft_tier4/s42/preds_random.csv",
    ],
    "ft03_clonal": [
        "results/ft03_clonal/preds_random.csv",  # clonal pattern demands the prefix
        "results/ft03_clonal/s42/preds_genome_clonal_s42.csv",
    ],
    "ft01_family": [
        "results/ft01_family/klebsiella-pneumoniae-meropenem/s42/preds_time.csv",
        "results/ft01_family/klebsiella-pneumoniae-meropenem/s42/preds_random.csv",
        "results/ft01_family/s42/preds_family.csv",  # missing the cell-slug level
        "results/ft01_family/klebsiella-pneumoniae-meropenem/preds_family.csv",
    ],
    "ft01_time": [
        "results/ft01_time/klebsiella-pneumoniae-meropenem/s42/preds_family.csv",
        "results/ft01_time/s42/preds_time.csv",  # missing the cell-slug level
    ],
    "ft02_family": [
        "results/ft02_family/escherichia-coli-ceftazidime/s42/preds_time.csv",
        "results/ft02_family/s42/preds_family.csv",
    ],
    "ft02_time": [
        "results/ft02_time/escherichia-coli-ceftazidime/s42/preds_random.csv",
        "results/ft02_time/s42/preds_time.csv",
    ],
    "ft_tier1_family": [
        "results/ft_tier1_family/klebsiella-pneumoniae-meropenem/s42/preds_time.csv",
        "results/ft_tier1_family/s42/preds_family.csv",
    ],
    "ft_tier1_time": [
        "results/ft_tier1_time/klebsiella-pneumoniae-meropenem/s42/preds_family.csv",
        "results/ft_tier1_time/s42/preds_time.csv",
    ],
    "ft_tier4_family": [
        "results/ft_tier4_family/klebsiella-pneumoniae-meropenem/s42/preds_time.csv",
        "results/ft_tier4_family/s42/preds_family.csv",
    ],
    "ft_tier4_time": [
        "results/ft_tier4_time/klebsiella-pneumoniae-meropenem/s42/preds_random.csv",
        "results/ft_tier4_time/s42/preds_time.csv",
    ],
    "ft03_family": [
        "results/ft03_family/s42/preds_time.csv",  # wrong fold filename
        "results/ft03_family/preds_family.csv",  # missing the s* seed dir
        "results/ft03_family/klebsiella-pneumoniae-meropenem/s42/preds_family.csv",
    ],
    "ft03_time": [
        "results/ft03_time/s42/preds_family.csv",
        "results/ft03_time/preds_time.csv",  # missing the s* seed dir
        "results/ft03_time/klebsiella-pneumoniae-meropenem/s42/preds_time.csv",
    ],
}

# Lock for the six legacy keys: the P1 family/time backfill may only add keys,
# never re-point these (their on-disk random/clonal products must keep parsing).
LEGACY_FAMILIES = {
    "ft03": {"pattern": "results/ft03/s*/preds_random.csv",
             "focus_cell_only": False, "splits": None},
    "ft01": {"pattern": "results/ft01/*/s*/preds_random.csv",
             "focus_cell_only": True, "splits": None},
    "ft02": {"pattern": "results/ft02/*/s*/preds_random.csv",
             "focus_cell_only": True, "splits": None},
    "ft_tier1": {"pattern": "results/ft_tier1/*/s*/preds_random.csv",
                 "focus_cell_only": True, "splits": None},
    "ft_tier4": {"pattern": "results/ft_tier4/*/s*/preds_random.csv",
                 "focus_cell_only": True, "splits": None},
    "ft03_clonal": {"pattern": "results/ft03_clonal/preds_genome_clonal_*.csv",
                    "focus_cell_only": False, "splits": ("genome_clonal",)},
}

# The 10 P1 keys: pattern results/<tier>_<fold>/*/s*/preds_<fold>.csv (ft03
# without the cell-slug level), focus_cell_only=True for the per-cell tiers,
# and the split pinned to the key's own outer fold.
NEW_FOLD_FAMILIES = {
    **{f"{stem}_{fold}": (f"results/{stem}_{fold}/*/s*/preds_{fold}.csv", True, (fold,))
       for stem in ("ft01", "ft02", "ft_tier1", "ft_tier4")
       for fold in ("family", "time")},
    **{f"ft03_{fold}": (f"results/ft03_{fold}/s*/preds_{fold}.csv", False, (fold,))
       for fold in ("family", "time")},
}


def test_families_pattern_is_relative_repo_glob(tmp_path):
    """Each family pattern must be a repo-relative glob that really matches the
    win4070/m3 product layout (and only that layout)."""
    assert set(m24.FAMILIES) == set(FAMILY_SAMPLE_PATHS)
    for family, cfg in m24.FAMILIES.items():
        pattern = cfg["pattern"]
        assert not pattern.startswith("/"), family
        assert pattern.startswith("results/"), family
        for rel in FAMILY_SAMPLE_PATHS[family] + FAMILY_DECOY_PATHS[family]:
            f = tmp_path / rel
            f.parent.mkdir(parents=True, exist_ok=True)
            f.write_text("genome_id,y_true,y_prob\ng1,1,0.5\n", encoding="utf-8")
        hits = sorted(p.relative_to(tmp_path).as_posix() for p in tmp_path.glob(pattern))
        assert hits == sorted(FAMILY_SAMPLE_PATHS[family]), (family, hits)
        # real artifacts, when checked out/generated locally, must match too
        for hit in REPO.glob(pattern):
            assert hit.is_relative_to(REPO / "results"), (family, hit)
            assert hit.name.startswith("preds_") and hit.suffix == ".csv", (family, hit)


def test_legacy_family_entries_unchanged():
    """The 6 pre-P1 keys must keep their exact patterns/focus/split settings."""
    assert set(m24.FAMILIES) == set(LEGACY_FAMILIES) | set(NEW_FOLD_FAMILIES)
    for family, cfg in LEGACY_FAMILIES.items():
        assert m24.FAMILIES[family] == cfg, family
    assert m24.DEFAULT_SPLITS == ("random",)


def test_new_fold_family_keys_pattern_focus_and_split_pin():
    """10 P1 keys: <fold> filenames, per-cell focus where applicable, and a
    split pin that makes any explicit --splits mismatch raise."""
    for family, (pattern, focus, splits) in NEW_FOLD_FAMILIES.items():
        assert m24.FAMILIES[family] == {
            "pattern": pattern, "focus_cell_only": focus, "splits": splits}, family
        fold = family.rsplit("_", 1)[1]
        assert splits == (fold,), family
        assert m24.resolve_splits(family, None) == splits
        assert m24.resolve_splits(family, (fold,)) == splits  # explicit match ok
        with pytest.raises(ValueError, match="pinned"):
            m24.resolve_splits(family, ("random",))  # explicit conflict raises
        with pytest.raises(ValueError, match="pinned"):
            m24.resolve_splits(family, ("family", "time"))


def test_legacy_keys_keep_cli_split_semantics():
    """Unpinned legacy keys still honor --splits; ft03_clonal keeps its pin."""
    assert m24.resolve_splits("ft01", None) == ("random",)
    assert m24.resolve_splits("ft01", ("family",)) == ("family",)
    assert m24.resolve_splits("ft03", None) == ("random",)
    assert m24.resolve_splits("ft_tier4", ("time",)) == ("time",)
    assert m24.resolve_splits("ft03_clonal", None) == ("genome_clonal",)
    assert m24.resolve_splits("ft03_clonal", ("genome_clonal",)) == ("genome_clonal",)
    with pytest.raises(ValueError, match="pinned"):
        m24.resolve_splits("ft03_clonal", ("random",))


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
                                   seed=0, groups=None, info=None):
            if info is not None:
                info["n_boot_valid"] = n_boot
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
