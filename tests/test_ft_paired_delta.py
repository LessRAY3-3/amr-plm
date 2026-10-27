"""Pure-logic tests for scripts/24_ft_paired_delta.py (mocked m16; no torch)."""
from __future__ import annotations

import importlib.util
from pathlib import Path
from types import SimpleNamespace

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


# ------------------------------------------------ NO_DATA rescue (empty seeds)
#
# Real failure (P1 family backfill): a focus cell's three seed
# preds_family.csv files are each 1 byte (an ft run with zero usable samples
# writes an empty DataFrame), while the sibling metrics_family.csv carries one
# explicit status=NO_DATA row. 24 must verify that evidence per seed and emit
# status=NO_DATA model rows (delta/CI blank) instead of EmptyDataError — and
# must fail closed on every weaker form of "evidence".


def _run_labels():
    return pd.DataFrame({
        "species": ["Klebsiella pneumoniae"] * 4,
        "drug": ["meropenem"] * 4,
        "genome_id": ["g_tr0", "g_tr1", "g_te0", "g_te1"],
        "sir": ["S", "R", "R", "S"],
    })


class _FakeM16:
    """Minimal verified_split + scoring stub; enough for cell_rows' OK path."""

    BOOT_SEED = 7

    @staticmethod
    def verified_split(path, labels, label_sha):
        sp = {
            "train_idx": np.array([0, 1]),
            "test_idx": np.array([2, 3]),
            "group_ids": np.array(["c1", "c1", "c2", "c2"]),
            "split_name": "family",
        }
        contract = {"split": "family", "group_key": "cluster40"}
        return sp, contract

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


def _setup_focus_family(tmp_path, seeds=(42, 43, 44), metrics_status="NO_DATA",
                        with_metrics=True):
    """Fake results/ft01_family/<slug>/s*/ tree: 1-byte preds_family.csv each."""
    slug = "klebsiella-pneumoniae-meropenem"
    for s in seeds:
        d = tmp_path / "results" / "ft01_family" / slug / f"s{s}"
        d.mkdir(parents=True)
        (d / "preds_family.csv").write_bytes(b"\n")  # empty ft-run product
        if with_metrics:
            pd.DataFrame([{
                "outer_fold": "family", "seed": s,
                "species": "Klebsiella pneumoniae", "drug": "meropenem",
                "model": "esmc-600m", "mode": "lora",
                "status": metrics_status,
            }]).to_csv(d / "metrics_family.csv", index=False)
    return tmp_path / "results" / "ft01_family" / slug


def _run_family(monkeypatch, tmp_path, family="ft01_family",
                models=("logreg", "rf", "xgb"), seeds=(42, 43, 44),
                labels=None, records=None):
    monkeypatch.setattr(m24, "REPO", tmp_path)
    args = SimpleNamespace(splits_dir=tmp_path / "splits")
    if labels is None:
        labels = _run_labels()
    if records is None:
        records = {}
    return m24.run_family(
        family, args, _FakeM16(), labels, "deadbeef", records,
        seeds, models, 10)


def test_preds_file_is_empty_threshold(tmp_path):
    zero = tmp_path / "zero.csv"
    zero.write_bytes(b"")
    one = tmp_path / "one.csv"
    one.write_bytes(b"\n")
    header = tmp_path / "header.csv"
    header.write_bytes(b"genome_id,y_true,y_prob\n")
    assert m24.preds_file_is_empty(zero)
    assert m24.preds_file_is_empty(one)
    assert not m24.preds_file_is_empty(header)


def test_verify_no_data_evidence_requires_matching_cell_row(tmp_path):
    slug_dir = _setup_focus_family(tmp_path, seeds=(42,), with_metrics=False)
    m = slug_dir / "s42" / "metrics_family.csv"
    # NO_DATA for a *different* cell is not evidence for this one
    pd.DataFrame([{"outer_fold": "family", "seed": 42,
                   "species": "Escherichia coli", "drug": "aztreonam",
                   "status": "NO_DATA"}]).to_csv(m, index=False)
    with pytest.raises(ValueError, match="no metrics row"):
        m24.verify_no_data_evidence(
            [slug_dir / "s42" / "preds_family.csv"], "family",
            "Klebsiella pneumoniae", "meropenem")


def test_run_family_all_seeds_no_data_emits_model_rows(monkeypatch, tmp_path):
    _setup_focus_family(tmp_path)
    frame = _run_family(monkeypatch, tmp_path)
    assert list(frame.family) == ["ft01_family"] * 3
    assert frame.model.tolist() == ["logreg", "rf", "xgb"]
    assert set(frame.status) == {"NO_DATA"}
    assert (frame.split == "family").all()
    assert (frame.species == "Klebsiella pneumoniae").all()
    assert (frame.drug == "meropenem").all()
    assert (frame.n_train == 2).all()      # frozen-split cell train rows
    assert (frame.n_test_ft == 0).all()    # no ft pred rows were written
    assert (frame.n_test_split == 2).all()
    assert (frame.n_seeds == 3).all()
    assert (frame.bootstrap_unit == "cluster40").all()
    assert (frame.labels_sha256 == "deadbeef").all()
    assert (frame.n_missing_from_split == 0).all()
    # stable schema: full column order regardless of NO_DATA-only rows
    assert list(frame.columns) == list(m24.STABLE_OUTPUT_COLUMNS)
    # delta/CI deliberately blank (all-NaN) so g4_tost_fold buckets
    # not_evaluable; the columns still exist so every family csv shares
    # one schema
    for col in ("auroc_ft", "auroc_presence", "delta_auroc",
                "delta_ci_lo", "delta_ci_hi", "delta_ci_n_boot_valid"):
        assert frame[col].isna().all(), col


def test_run_family_mixed_empty_and_scored_seeds_fail_closed(monkeypatch,
                                                             tmp_path):
    slug_dir = _setup_focus_family(tmp_path, seeds=(42, 43))
    scored = slug_dir / "s44"
    scored.mkdir()
    pd.DataFrame([{"species": "Klebsiella pneumoniae", "drug": "meropenem",
                   "genome_id": "g_te0", "y_true": 1, "y_prob": 0.5},
                  ]).to_csv(scored / "preds_family.csv", index=False)
    with pytest.raises(ValueError, match="mixed empty"):
        _run_family(monkeypatch, tmp_path)


@pytest.mark.parametrize("status", ["OK", "NO_ALLELES"])
def test_run_family_no_data_evidence_wrong_status_fails(monkeypatch, tmp_path,
                                                        status):
    _setup_focus_family(tmp_path, metrics_status=status)
    with pytest.raises(ValueError, match="not exactly NO_DATA"):
        _run_family(monkeypatch, tmp_path)


def test_run_family_no_data_evidence_metrics_missing_fails(monkeypatch,
                                                           tmp_path):
    _setup_focus_family(tmp_path, with_metrics=False)
    with pytest.raises(ValueError, match="missing"):
        _run_family(monkeypatch, tmp_path)


def test_run_family_nonfocus_all_empty_fails_closed(monkeypatch, tmp_path):
    for s in (42, 43, 44):
        d = tmp_path / "results" / "ft03_family" / f"s{s}"
        d.mkdir(parents=True)
        (d / "preds_family.csv").write_bytes(b"\n")
    with pytest.raises(ValueError, match="cannot be inferred"):
        _run_family(monkeypatch, tmp_path, family="ft03_family")


# --------------------- non-focus missing-cell retention (multitask metrics)
#
# Real ft03_family finding: merged metrics_family.csv carries 19 cells x 3
# seeds (27 OK + 30 SINGLE_CLASS_TEST) but preds only the 13 evaluable cells.
# The 6 single-class Kp cells must stay in the output as SINGLE_CLASS_TEST
# (not_evaluable for g4_tost_fold) instead of silently shrinking 57->39 rows.

PRESENT_CELL = ("Escherichia coli", "ampicillin")
MISSING_CELL = ("Klebsiella pneumoniae", "aztreonam")


def _multitask_labels():
    return pd.DataFrame({
        "species": [PRESENT_CELL[0]] * 4,
        "drug": [PRESENT_CELL[1]] * 4,
        "genome_id": ["g_tr0", "g_tr1", "g_te0", "g_te1"],
        "sir": ["S", "R", "R", "S"],
    })


def _setup_multitask_family(tmp_path, missing_status="SINGLE_CLASS_TEST",
                            seeds=(42, 43, 44), per_seed_missing=None):
    """ft03_family tree: preds for one evaluable cell, metrics for two cells.

    ``per_seed_missing`` optionally maps seed -> metrics status for the
    missing cell (cross-seed disagreement tests); default: one shared status.
    """
    for s in seeds:
        d = tmp_path / "results" / "ft03_family" / f"s{s}"
        d.mkdir(parents=True)
        pd.DataFrame([
            {"outer_fold": "family", "seed": s, "species": PRESENT_CELL[0],
             "drug": PRESENT_CELL[1], "genome_id": g, "group_id": g,
             "y_true": y, "y_prob": p}
            for g, y, p in (("g_te0", 1, 0.9), ("g_te1", 0, 0.2))
        ]).to_csv(d / "preds_family.csv", index=False)
        miss = (per_seed_missing[s] if per_seed_missing is not None
                else missing_status)
        pd.DataFrame([
            {"outer_fold": "family", "seed": s, "species": PRESENT_CELL[0],
             "drug": PRESENT_CELL[1], "model": "esmc-300m", "mode": "full",
             "status": "OK"},
            {"outer_fold": "family", "seed": s, "species": MISSING_CELL[0],
             "drug": MISSING_CELL[1], "model": "esmc-300m", "mode": "full",
             "status": miss},
        ]).to_csv(d / "metrics_family.csv", index=False)


def _run_multitask(monkeypatch, tmp_path):
    pytest.importorskip("sklearn")  # DictVectorizer for the present cell
    records = {g: {"blaKPC": 1.0}
               for g in ("g_tr0", "g_tr1", "g_te0", "g_te1")}
    return _run_family(monkeypatch, tmp_path, family="ft03_family",
                       labels=_multitask_labels(), records=records)


def test_run_family_nonfocus_missing_cell_retained_with_metrics_status(
        monkeypatch, tmp_path):
    _setup_multitask_family(tmp_path)
    frame = _run_multitask(monkeypatch, tmp_path)
    assert len(frame) == 6  # 1 present cell x 3 models + 1 missing x 3
    present = frame[(frame.species == PRESENT_CELL[0])
                    & (frame.drug == PRESENT_CELL[1])]
    assert len(present) == 3
    assert set(present.status) == {"OK"}
    assert present.n_test_ft.tolist() == [2, 2, 2]
    missing = frame[(frame.species == MISSING_CELL[0])
                    & (frame.drug == MISSING_CELL[1])]
    assert len(missing) == 3
    assert missing.model.tolist() == ["logreg", "rf", "xgb"]
    assert set(missing.status) == {"SINGLE_CLASS_TEST"}  # metrics status kept
    assert (missing.n_test_ft == 0).all()
    assert (missing.n_train == 0).all()   # fake labels hold only the present cell
    assert (missing.n_test_split == 0).all()
    assert (missing.n_seeds == 3).all()
    assert (missing.split == "family").all()
    assert (missing.bootstrap_unit == "cluster40").all()
    assert (missing.labels_sha256 == "deadbeef").all()
    assert (missing.n_missing_from_split == 0).all()
    # NO_DATA/SINGLE_CLASS rows were extended *before* the OK rows here;
    # the stable schema makes the column order identical to an OK-first run
    assert list(frame.columns) == list(m24.STABLE_OUTPUT_COLUMNS)
    # delta/CI blank on the retained rows (NaN -> empty cells in the csv,
    # which g4_tost_fold reads as non-OK without parsing numerics)
    for col in ("auroc_ft", "auroc_presence", "delta_auroc",
                "delta_ci_lo", "delta_ci_hi", "delta_ci_n_boot_valid"):
        assert missing[col].isna().all(), col


@pytest.mark.parametrize("status", ["OK", "FUTURE_NEW_STATUS"])
def test_run_family_nonfocus_missing_cell_non_unevaluable_status_fails(
        monkeypatch, tmp_path, status):
    _setup_multitask_family(tmp_path, missing_status=status)
    with pytest.raises(ValueError, match="not a known unevaluable status"):
        _run_family(monkeypatch, tmp_path, family="ft03_family",
                    labels=_multitask_labels(), records={})


def test_run_family_nonfocus_missing_cell_cross_seed_disagreement_fails(
        monkeypatch, tmp_path):
    _setup_multitask_family(
        tmp_path,
        per_seed_missing={42: "SINGLE_CLASS_TEST", 43: "NO_DATA",
                          44: "SINGLE_CLASS_TEST"})
    with pytest.raises(ValueError, match="inconsistent metrics statuses"):
        _run_family(monkeypatch, tmp_path, family="ft03_family",
                    labels=_multitask_labels(), records={})


def test_run_family_nonfocus_missing_cell_absent_row_fails(monkeypatch,
                                                           tmp_path):
    _setup_multitask_family(tmp_path, seeds=(42, 43))  # seed 44 never written
    d = tmp_path / "results" / "ft03_family" / "s44"
    d.mkdir(parents=True)
    pd.DataFrame([
        {"outer_fold": "family", "seed": 44, "species": PRESENT_CELL[0],
         "drug": PRESENT_CELL[1], "genome_id": g, "group_id": g,
         "y_true": y, "y_prob": p}
        for g, y, p in (("g_te0", 1, 0.9), ("g_te1", 0, 0.2))
    ]).to_csv(d / "preds_family.csv", index=False)
    pd.DataFrame([  # present cell only; missing cell's row absent
        {"outer_fold": "family", "seed": 44, "species": PRESENT_CELL[0],
         "drug": PRESENT_CELL[1], "model": "esmc-300m", "mode": "full",
         "status": "OK"},
    ]).to_csv(d / "metrics_family.csv", index=False)
    with pytest.raises(ValueError, match="missing metrics row"):
        _run_family(monkeypatch, tmp_path, family="ft03_family",
                    labels=_multitask_labels(), records={})


# --------------------- stable output column order (row-order independent)
#
# Real divergence: ft01/ft02_family csvs ordered auroc/CI before
# n_missing/status (OK rows first-appearance) while ft03_family ordered
# n_missing/status before auroc/CI (multitask missing-cell rows are extended
# first). Both are the same schema; run_family must reindex so the order is
# row-order independent, unknown future columns append at the tail, and no
# column is dropped.


def _stable_ok_row(**extra):
    return {
        "split": "family", "species": "Escherichia coli", "drug": "aztreonam",
        "n_train": 10, "n_test_ft": 5, "n_test_split": 5, "n_seeds": 3,
        "bootstrap_unit": "cluster40", "labels_sha256": "deadbeef",
        "model": "logreg", "auroc_ft": 0.7, "auroc_presence": 0.5,
        "delta_auroc": 0.2, "delta_ci_lo": 0.1, "delta_ci_hi": 0.3,
        "delta_ci_n_boot_valid": 10000, "n_missing_from_split": 0,
        "status": "OK", **extra,
    }


def _stable_no_data_row(**extra):
    return {
        "split": "family", "species": "Klebsiella pneumoniae",
        "drug": "ertapenem", "n_train": 8, "n_test_ft": 0, "n_test_split": 0,
        "n_seeds": 3, "bootstrap_unit": "cluster40", "labels_sha256": "deadbeef",
        "model": "logreg", "n_missing_from_split": 0, "status": "NO_DATA",
        **extra,
    }


def test_stable_output_frame_column_order_row_order_independent():
    ok, nd = _stable_ok_row(), _stable_no_data_row()
    no_data_first = m24.stable_output_frame([nd, nd, ok], "ft03_family")
    ok_first = m24.stable_output_frame([ok, nd, nd], "ft01_family")
    assert list(no_data_first.columns) == list(m24.STABLE_OUTPUT_COLUMNS)
    assert list(ok_first.columns) == list(no_data_first.columns)
    # row order itself is untouched — only column order is normalized
    assert no_data_first.status.tolist() == ["NO_DATA", "NO_DATA", "OK"]
    assert ok_first.status.tolist() == ["OK", "NO_DATA", "NO_DATA"]
    # the NO_DATA row keeps blank numerics under the stable order
    assert no_data_first.iloc[0][["auroc_ft", "delta_auroc"]].isna().all()
    assert ok_first.iloc[1][["auroc_ft", "delta_auroc"]].isna().all()
    assert ok_first.iloc[0].auroc_ft == pytest.approx(0.7)


def test_stable_output_frame_unknown_columns_append_at_tail():
    ok = _stable_ok_row(future_metric=1.5)
    nd = _stable_no_data_row()  # lacks future_metric -> NaN after reindex
    no_data_first = m24.stable_output_frame([nd, ok], "ft03_family")
    ok_first = m24.stable_output_frame([ok, nd], "ft03_family")
    expected = [*m24.STABLE_OUTPUT_COLUMNS, "future_metric"]
    assert list(no_data_first.columns) == expected
    assert list(ok_first.columns) == expected
    assert no_data_first.iloc[0].future_metric != no_data_first.iloc[0].future_metric
    assert no_data_first.iloc[1].future_metric == pytest.approx(1.5)
    assert ok_first.iloc[0].future_metric == pytest.approx(1.5)


def test_stable_output_frame_keeps_all_input_keys():
    # every input key survives the reindex (no silent column drop)
    frame = m24.stable_output_frame(
        [_stable_no_data_row(), _stable_ok_row()], "ft03_family")
    input_keys = set(_stable_no_data_row()) | set(_stable_ok_row()) | {"family"}
    assert set(frame.columns) == input_keys
