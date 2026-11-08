"""Batch-C statistical / training red-line guards (pure logic, no torch).

Fail-closed contracts covered here, on synthetic inputs only:
  - 24: actual preds seed-file *set* must equal the requested seeds (identity,
    not count) — missing / wrong / duplicate / unparseable seeds abort
  - 16: a finite seed subset never poses as the full seed set; n<2 std is
    NaN; ECE scores outside [0, 1] fail; bootstrap effective replicates are
    recorded
  - 25: pooled family x latent BH against a hand-worked reference (the old
    cross-family min-q is not a global FDR)
  - FT entries: exclusion is default-on (study_b table) with ``--no-exclusion``
    as the only escape hatch, recorded as provenance source
  - ablation matrix: presence re-fit drift > 1e-3 aborts non-zero before any
    output is written
  - 27: inner join must keep the full 17-cells x models denominator
"""
from __future__ import annotations

import importlib.util
import math
import sys
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"

_FT_NAMES = (
    "ft_01_lora_esmc600m",
    "ft_02_fullft_esmc300m",
    "ft_03_multitask_ordinal",
)


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / filename)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


m16 = _load("statguard_16", "16_kmer_baseline.py")
m24 = _load("statguard_24", "24_ft_paired_delta.py")
m25 = _load("statguard_25", "25_sae.py")
m27 = _load("statguard_27", "27_kmer_recon_baseline.py")
mab = _load("statguard_ablation", "embed_02_bla_ablation_matrix.py")


def test_known_ambiguous_date_rejected_only_for_temporal_active_rows():
    labels = pd.DataFrame({"genome_id": ["573.14804", "OTHER", "TEST"]})
    sp = {"train_idx": np.array([0, 1]), "test_idx": np.array([2])}
    with pytest.raises(ValueError, match="ambiguous collection-date"):
        m16.enforce_temporal_date_split(Path("time.npz"), sp, labels, {"split": "time"})
    assert m16.enforce_temporal_date_split(Path("family.npz"), sp, labels,
        {"split": "family"})["status"] == "NOT_TEMPORAL"
    with pytest.warns(RuntimeWarning, match="LEGACY_DATE_REPLAY_ONLY"):
        value = m16.enforce_temporal_date_split(Path("time.npz"), sp, labels,
            {"split": "time"}, allow_legacy_date=True)
    assert value["status"] == "LEGACY_DATE_REPLAY_ONLY"
    sp["train_idx"] = np.array([1])
    assert m16.enforce_temporal_date_split(Path("time.npz"), sp, labels,
        {"split": "time"})["n_affected_active_genomes"] == 0


def test_group_length_is_checked_before_iid_fast_path():
    # Three distinct IDs must not hide a fourth (duplicated) group assignment.
    groups = np.array(["a", "b", "c", "c"])
    with pytest.raises(ValueError, match="group length mismatch"):
        m16.resampler(3, groups)
    with pytest.raises(ValueError, match="group length mismatch"):
        m16._draw_plan(3, groups, 42, 10)
    with pytest.raises(ValueError, match="group length mismatch"):
        m16.resample_indices(3, np.random.default_rng(42), groups)


def test_single_cluster_has_no_estimable_bootstrap_interval():
    y = np.array([0, 0, 1, 1])
    a, b = np.array([.1, .2, .8, .9]), np.array([.5, .5, .5, .5])
    groups = np.array(["same"] * 4)
    info = {}
    point, lo, hi = m16.paired_bootstrap_delta(y, a, b, groups=groups, info=info)
    assert point == .5 and np.isnan(lo) and np.isnan(hi)
    assert info["n_boot_valid"] == 0 and info["n_resampling_units"] == 1
    assert info["bootstrap_status"] == "INSUFFICIENT_RESAMPLING_UNITS"
    assert all(np.isnan(x) for x in m16.bootstrap_ci(y, a, "auroc", groups=groups))


# --------------------------------------------------------- 24: seed identity


def test_seed_from_path_parses_known_layouts():
    assert m24.seed_from_path(Path("results/ft03/s42/preds_random.csv")) == 42
    assert m24.seed_from_path(
        Path("results/ft01/klebsiella-pneumoniae-meropenem/seed43/preds_random.csv")
    ) == 43
    assert m24.seed_from_path(
        Path("results/ft03_clonal/preds_genome_clonal_s43.csv")) == 43
    assert m24.seed_from_path(
        Path("results/ft03_clonal/preds_genome_clonal_ckpt42.csv")) == 42
    # flat file without any seed marker must not silently pass as a seed run
    assert m24.seed_from_path(Path("results/ft03/preds_random.csv")) is None


def _write_seed_files(tmp_path, seeds, name_of=lambda s: f"s{s}/preds_random.csv"):
    files = []
    for s in seeds:
        p = tmp_path / name_of(s)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("genome_id,y_true,y_prob\ng1,1,0.5\n", encoding="utf-8")
        files.append(p)
    return files


def test_match_seed_files_exact_set_ok(tmp_path):
    files = _write_seed_files(tmp_path, (42, 43, 44))
    got = m24.match_seed_files(files, (42, 43, 44))
    assert set(got) == {42, 43, 44}
    assert got[43].parent.name == "s43"


def test_match_seed_files_missing_seed_fails(tmp_path):
    files = _write_seed_files(tmp_path, (42, 43))
    with pytest.raises(ValueError, match="missing"):
        m24.match_seed_files(files, (42, 43, 44))


def test_match_seed_files_wrong_seed_fails_even_with_matching_count(tmp_path):
    # three files for three requested seeds, but s45 stands in for s44: a pure
    # row-count check would pass; the identity check must not
    files = _write_seed_files(tmp_path, (42, 43, 45))
    with pytest.raises(ValueError, match="seed file set mismatch"):
        m24.match_seed_files(files, (42, 43, 44))


def test_match_seed_files_duplicate_seed_fails(tmp_path):
    files = _write_seed_files(tmp_path, (42, 43, 44))
    rescue = tmp_path / "preds_random_ckpt43.csv"
    rescue.write_text("genome_id,y_true,y_prob\ng1,1,0.5\n", encoding="utf-8")
    with pytest.raises(ValueError, match="duplicate"):
        m24.match_seed_files(files + [rescue], (42, 43, 44))


def test_match_seed_files_unparseable_path_fails(tmp_path):
    files = _write_seed_files(tmp_path, (42, 43))
    flat = tmp_path / "preds_random.csv"
    flat.write_text("genome_id,y_true,y_prob\ng1,1,0.5\n", encoding="utf-8")
    with pytest.raises(ValueError, match="cannot parse seed"):
        m24.match_seed_files(files + [flat], (42, 43))


def test_match_seed_files_empty_request_fails(tmp_path):
    with pytest.raises(ValueError, match="empty requested seed"):
        m24.match_seed_files([], ())


# ------------------------------------------------- 16: finite-seed accounting


def test_seed_metric_stats_all_finite_is_ok():
    st = m16.seed_metric_stats([0.5, 0.6, 0.7], 3)
    assert st["seed_status"] == m16.SEED_STATUS_OK
    assert st["n_seeds_finite"] == 3
    assert st["mean"] == pytest.approx(0.6)
    assert st["std"] == pytest.approx(float(np.std([0.5, 0.6, 0.7], ddof=1)))


def test_seed_metric_stats_partial_subset_is_flagged_not_3_seed():
    st = m16.seed_metric_stats([0.7, float("nan"), 0.5], 3)
    assert st["n_seeds_finite"] == 2
    assert st["seed_status"] == m16.SEED_STATUS_PARTIAL  # never silent "3-seed"
    assert st["mean"] == pytest.approx(0.6)
    assert st["std"] == pytest.approx(float(np.std([0.7, 0.5], ddof=1)))


def test_seed_metric_stats_single_seed_std_is_nan():
    st = m16.seed_metric_stats([0.7, float("nan"), float("nan")], 3)
    assert st["n_seeds_finite"] == 1
    assert math.isnan(st["std"])  # n<2: no spread exists — not 0.0
    assert st["seed_status"] == m16.SEED_STATUS_PARTIAL
    one = m16.seed_metric_stats([0.7], 1)
    assert math.isnan(one["std"])


def test_seed_metric_stats_no_finite_seed():
    st = m16.seed_metric_stats([float("nan")] * 3, 3)
    assert st["seed_status"] == m16.SEED_STATUS_NONE
    assert st["n_seeds_finite"] == 0
    assert math.isnan(st["mean"]) and math.isnan(st["std"])


def test_ece_rejects_out_of_range_scores():
    assert m16.ece(np.array([0, 1]), np.array([0.0, 1.0])) == 0.0
    with pytest.raises(ValueError, match="probabilities"):
        m16.ece(np.array([0, 1]), np.array([0.2, 1.5]))
    with pytest.raises(ValueError, match="probabilities"):
        m16.ece(np.array([0, 1]), np.array([0.2, float("nan")]))
    with pytest.raises(ValueError, match="probabilities"):
        m16.ece(np.array([0, 1]), np.array([-0.1, 0.5]))


def test_bootstrap_records_effective_replicates():
    y = np.array([0, 1] * 10)
    score = np.linspace(0.1, 0.9, 20)
    info: dict = {}
    lo, hi = m16.bootstrap_ci(y, score, "auroc", n_boot=50, seed=1, info=info)
    assert 0 < info["n_boot_valid"] <= 50
    assert lo <= hi
    degenerate: dict = {}
    lo2, hi2 = m16.bootstrap_ci(np.zeros(20), score[:20], "auroc", n_boot=10,
                                info=degenerate)
    assert degenerate["n_boot_valid"] == 0
    assert math.isnan(lo2) and math.isnan(hi2)
    delta_info: dict = {}
    point, dlo, dhi = m16.paired_bootstrap_delta(
        y, score, score - 0.05, "auroc", n_boot=30, seed=1, info=delta_info)
    assert 0 < delta_info["n_boot_valid"] <= 30
    assert np.isfinite(point) and dlo <= dhi


def test_bootstrap_draw_plan_replays_legacy_stream():
    """The (B, n) draw plan must issue the same resampling indices as resampler."""
    rng = np.random.default_rng(5)
    n = 30
    groups = rng.integers(0, 6, n).astype(str)
    for g in (None, groups):
        plan = m16._draw_plan(n, g, 7, 40)
        idx, n_real = m16._draw_block(plan, 0, 40, n)
        draw = m16.resampler(n, g)
        ref_rng = np.random.default_rng(7)
        ref = [draw(ref_rng) for _ in range(40)]
        assert n_real.tolist() == [len(r) for r in ref]
        for row, expected in zip(idx, ref):
            assert row[:len(expected)].tolist() == list(expected)


def test_auroc_bootstrap_fast_path_matches_scalar_loop():
    """Vectorized AUROC replicates must reproduce the B-call metric loop."""
    rng = np.random.default_rng(11)
    n = 90
    y = (rng.random(n) < 0.4).astype(int)
    a = np.round(y * 0.6 + rng.random(n) * 0.5, 2)   # coarse -> ties
    b = np.round(y * 0.5 + rng.random(n) * 0.5, 2)
    groups = rng.integers(0, 12, n).astype(str)
    for g in (None, groups):
        draw = m16.resampler(n, g)
        ref_rng = np.random.default_rng(42)
        ref = [m16.auroc(y[i], a[i]) - m16.auroc(y[i], b[i])
               for i in (draw(ref_rng) for _ in range(200))]
        ref = [v for v in ref if np.isfinite(v)]
        lo, hi = np.percentile(ref, (2.5, 97.5))
        info: dict = {}
        _point, flo, fhi = m16.paired_bootstrap_delta(
            y, a, b, "auroc", n_boot=200, seed=42, groups=g, info=info)
        assert info["n_boot_valid"] == len(ref)
        assert flo == pytest.approx(lo, rel=0, abs=1e-12)
        assert fhi == pytest.approx(hi, rel=0, abs=1e-12)


# --------------------------------------------------- 25: pooled family x BH


def test_pooled_bh_fdr_matches_hand_reference():
    # one pool over 2 families x 2 latents: p = [0.01, 0.04, 0.03, 0.20], n=4
    # sorted ranks: 0.01/1 -> 0.04, 0.03/2 -> 0.06, 0.04/3 -> 0.16/3, 0.20/4 -> 0.20
    # monotone-from-the-back minima -> [0.04, 0.16/3, 0.16/3, 0.20]
    p = {"famA": np.array([0.01, 0.04]), "famB": np.array([0.03, 0.20])}
    got = m25.pooled_bh_fdr(p)
    np.testing.assert_allclose(got["famA"], [0.04, 0.16 / 3], rtol=1e-12)
    np.testing.assert_allclose(got["famB"], [0.16 / 3, 0.20], rtol=1e-12)


def test_pooled_bh_fdr_accounts_for_family_multiplicity():
    # within-family BH alone would give famA[0] q=0.02; the pooled run (four
    # hypotheses) raises it to 0.04 — the old cross-family min-q kept 0.02
    p = {"famA": np.array([0.01, 0.5]), "famB": np.array([0.5, 0.5])}
    pooled = m25.pooled_bh_fdr(p)
    within = m25.bh_fdr(p["famA"])
    assert float(pooled["famA"][0]) == pytest.approx(0.04, rel=1e-12)
    assert float(within[0]) == pytest.approx(0.02, rel=1e-12)
    assert float(pooled["famA"][0]) > float(within[0])
    # min-q across per-family q would report 0.02 as "global" — strictly below
    # the pooled value, i.e. anti-conservative
    min_q = min(float(m25.bh_fdr(v)[0]) for v in p.values())
    assert min_q < float(pooled["famA"][0])


def test_pooled_bh_fdr_empty_and_validation():
    assert m25.pooled_bh_fdr({}) == {}
    with pytest.raises(ValueError):
        m25.pooled_bh_fdr({"fam": np.array([0.2, 1.5])})


# --------------------------------------- FT: exclusion default + escape hatch


def _ft_module(name: str):
    return _load(f"statguard_{name}", f"{name}.py")


@pytest.mark.parametrize("name", _FT_NAMES)
def test_exclusion_default_on_with_no_exclusion_escape(name):
    mod = _ft_module(name)
    assert mod.DEFAULT_EXCLUSION.name == "study_b_d179y_exclusion.csv"
    assert mod.DEFAULT_EXCLUSION == REPO / "data/processed/study_b_d179y_exclusion.csv"
    assert mod.DEFAULT_EXCLUSION.is_file()  # committed table, fresh checkouts too

    args = mod.build_parser().parse_args([])
    assert args.exclude_alleles == mod.DEFAULT_EXCLUSION  # default ON
    assert args.no_exclusion is False

    path, source = mod.resolve_exclusion_path(args.exclude_alleles, False)
    assert path == mod.DEFAULT_EXCLUSION and source == "default"

    # the only escape hatch, recorded as provenance source
    path, source = mod.resolve_exclusion_path(args.exclude_alleles, True)
    assert path is None and source == "--no-exclusion"

    # explicit table path keeps exclusion on and is tagged "explicit"
    other = Path("/tmp/other_exclusion.csv")
    path, source = mod.resolve_exclusion_path(other, False)
    assert path == other and source == "explicit"

    # conflict between the escape hatch and an explicit table fails closed
    with pytest.raises(ValueError, match="conflict"):
        mod.resolve_exclusion_path(other, True)


# ----------------------------------------------- ablation: drift gate aborts


def _ablation_rows(presence: float) -> list[dict]:
    rows = []
    for model in ("logreg", "rf"):
        rows.append({
            "split": "family", "species": "Escherichia coli",
            "drug": "ertapenem", "model": model, "status": "OK",
            "n_test": 40, "auroc_presence": presence,
            "auroc_embedding": 0.6, "delta_auroc": 0.1,
            "delta_ci_lo": 0.0, "delta_ci_hi": 0.2,
        })
    return rows


def test_assert_drift_within_gate_boundaries():
    mab.assert_drift_within_gate(0.0)
    mab.assert_drift_within_gate(1e-3)  # edge inclusive
    with pytest.raises(ValueError, match="exceeds gate"):
        mab.assert_drift_within_gate(1e-3 + 1e-9)
    with pytest.raises(ValueError, match="not finite"):
        mab.assert_drift_within_gate(float("nan"))  # no comparable OK rows


def test_presence_drift_measures_max_abs_delta():
    full = pd.DataFrame(_ablation_rows(0.9))
    other = pd.DataFrame(_ablation_rows(0.9))
    drift, n_ok = mab.presence_drift(full, other)
    assert drift == pytest.approx(0.0) and n_ok == 2
    moved = pd.DataFrame(_ablation_rows(0.8))
    drift, n_ok = mab.presence_drift(full, moved)
    assert drift == pytest.approx(0.1) and n_ok == 2


def test_ablation_main_aborts_nonzero_on_drift(tmp_path, monkeypatch):
    full_p = tmp_path / "full.csv"
    no_p = tmp_path / "no.csv"
    only_p = tmp_path / "only.csv"
    pd.DataFrame(_ablation_rows(0.90)).to_csv(full_p, index=False)
    pd.DataFrame(_ablation_rows(0.80)).to_csv(no_p, index=False)  # drift 0.1
    pd.DataFrame(_ablation_rows(0.90)).to_csv(only_p, index=False)
    monkeypatch.setattr(mab, "FULL", full_p)
    monkeypatch.setattr(mab, "NO", no_p)
    monkeypatch.setattr(mab, "ONLY", only_p)
    monkeypatch.setattr(mab, "REPO", tmp_path)  # output lands under tmp, not results/
    with pytest.raises(SystemExit) as exc:
        mab.main()
    assert exc.value.code not in (0, None)  # non-zero abort
    assert "drift gate failed" in str(exc.value)
    # fail-closed: no judgment matrix written after a failed drift gate
    assert not (tmp_path / "results/embed_baseline/family_bla_ablation_matrix.csv").exists()


def test_ablation_main_writes_matrix_when_drift_passes(tmp_path, monkeypatch):
    full_p = tmp_path / "full.csv"
    no_p = tmp_path / "no.csv"
    only_p = tmp_path / "only.csv"
    pd.DataFrame(_ablation_rows(0.90)).to_csv(full_p, index=False)
    pd.DataFrame(_ablation_rows(0.90 + 5e-4)).to_csv(no_p, index=False)  # within gate
    pd.DataFrame(_ablation_rows(0.90)).to_csv(only_p, index=False)
    monkeypatch.setattr(mab, "FULL", full_p)
    monkeypatch.setattr(mab, "NO", no_p)
    monkeypatch.setattr(mab, "ONLY", only_p)
    monkeypatch.setattr(mab, "REPO", tmp_path)
    (tmp_path / "results/embed_baseline").mkdir(parents=True)  # script writes here
    assert mab.main() == 0
    out = tmp_path / "results/embed_baseline/family_bla_ablation_matrix.csv"
    assert out.is_file()


# --------------------------------------------- 27: inner-join denominator


def test_27_expected_join_keys_is_cells_times_models():
    cells = {(f"sp{i}", "drug") for i in range(17)}
    keys = m27.expected_join_keys(cells)
    assert len(keys) == 17 * len(m27.MODELS)
    assert m27.MODELS == ("logreg", "rf")


def test_27_assert_complete_join_missing_row_fails():
    cells = {("Escherichia coli", "meropenem"),
             ("Klebsiella pneumoniae", "meropenem")}
    expected = m27.expected_join_keys(cells)  # 2 cells x 2 models = 4 rows
    m27.assert_complete_join(expected, expected)  # complete passes
    got = expected - {("Escherichia coli", "meropenem", "rf")}
    with pytest.raises(ValueError, match="denominator mismatch"):
        m27.assert_complete_join(got, expected)


def test_27_compare_presence_join_missing_row_fails(tmp_path):
    cells = {("Escherichia coli", "meropenem"),
             ("Klebsiella pneumoniae", "meropenem")}
    models = m27.MODELS

    def _row(sp, dr, model, auroc, status="OK"):
        return {"split": m27.SPLIT, "species": sp, "drug": dr, "model": model,
                "status": status, "auroc_mean": auroc, "auprc_mean": 0.5,
                "mcc_mean": 0.1, "ece_mean": 0.05, "n_train": 30, "n_test": 10}

    kmer = pd.DataFrame([
        _row(sp, dr, model, 0.7)
        for sp, dr in sorted(cells) for model in models
    ])
    pres_path = tmp_path / "presence.csv"
    pd.DataFrame([
        _row(sp, dr, model, 0.6)
        for sp, dr in sorted(cells) for model in models
    ]).to_csv(pres_path, index=False)

    # complete grid joins fine and yields the full denominator
    merged = m27.compare_presence(kmer, pres_path, cells)
    assert len(merged) == 4

    # a presence side missing one model row shrinks the join -> must abort
    pd.DataFrame([
        _row(sp, dr, model, 0.6)
        for sp, dr in sorted(cells) for model in models
        if (sp, dr, model) != ("Escherichia coli", "meropenem", "rf")
    ]).to_csv(pres_path, index=False)
    with pytest.raises(ValueError, match="denominator mismatch"):
        m27.compare_presence(kmer, pres_path, cells)


# --------------------------------------------- 16: logreg solver口径 switch
#
# The of-record solver on every main table is lbfgs; the H3 deployment-replay
# lane opts into a liblinear variant because lbfgs' stopping point depends on
# the BLAS reduction order (m4 Accelerate/ARM vs win4070 OpenBLAS/x86). These
# guards pin the red line: default stays lbfgs, the override is explicit and
# fail-closed, and only the liblinear branches touch the training matrix. The
# dual variant exists so that lane can pin the coordinate-descent path by name;
# it does not change C, the seeds, or any other model.


def test_logreg_solver_defaults_to_method_of_record(monkeypatch):
    monkeypatch.delenv(m16.LOGREG_SOLVER_ENV, raising=False)
    assert m16.LOGREG_SOLVER_ENV == "AMR_LOGREG_SOLVER"
    assert m16.logreg_solver() == "lbfgs"
    assert m16.LOGREG_MAX_ITER["lbfgs"] == 2000
    assert set(m16.LOGREG_MAX_ITER) == {"lbfgs", "liblinear", "liblinear_dual"}


def test_logreg_solver_override_is_explicit_and_fail_closed(monkeypatch):
    monkeypatch.setenv(m16.LOGREG_SOLVER_ENV, "liblinear")
    assert m16.logreg_solver() == "liblinear"
    monkeypatch.setenv(m16.LOGREG_SOLVER_ENV, "  LIBLINEAR ")
    assert m16.logreg_solver() == "liblinear"
    monkeypatch.setenv(m16.LOGREG_SOLVER_ENV, " LIBLINEAR_DUAL ")
    assert m16.logreg_solver() == "liblinear_dual"
    monkeypatch.setenv(m16.LOGREG_SOLVER_ENV, "newton-cg")
    with pytest.raises(SystemExit, match="AMR_LOGREG_SOLVER"):
        m16.logreg_solver()


def test_get_model_keeps_lbfgs_until_pinned(monkeypatch):
    sklm = pytest.importorskip("sklearn.linear_model")
    monkeypatch.delenv(m16.LOGREG_SOLVER_ENV, raising=False)
    clf = m16.get_model("logreg", 42)
    assert isinstance(clf, sklm.LogisticRegression)
    assert clf.solver == "lbfgs" and clf.max_iter == 2000
    assert clf.random_state == 42
    assert clf.C == 1.0  # C is not part of the口径 change
    monkeypatch.setenv(m16.LOGREG_SOLVER_ENV, "liblinear")
    lib = m16.get_model("logreg", 42)
    assert lib.solver == "liblinear" and lib.max_iter == 5000
    assert lib.C == clf.C and lib.random_state == clf.random_state
    assert lib.dual is False  # primal branch is what the H3 lane ran first
    monkeypatch.setenv(m16.LOGREG_SOLVER_ENV, "liblinear_dual")
    dual = m16.get_model("logreg", 42)
    assert dual.solver == "liblinear" and dual.dual is True
    assert dual.max_iter == 5000 and dual.C == clf.C
    assert dual.random_state == clf.random_state
    rf = m16.get_model("rf", 42)
    assert rf.n_estimators == 200 and rf.random_state == 42  # other models untouched


def test_fit_input_reindexes_only_the_liblinear_branch(monkeypatch):
    sparse = pytest.importorskip("scipy.sparse")
    X = sparse.csr_matrix(np.array([[1.0, 0.0, 2.0], [0.0, 3.0, 0.0]]))
    X.indices = X.indices.astype(np.int64)
    X.indptr = X.indptr.astype(np.int64)
    monkeypatch.delenv(m16.LOGREG_SOLVER_ENV, raising=False)
    assert m16.fit_input("logreg", X) is X  # of-record path is untouched
    assert m16.fit_input("rf", X) is X
    for solver in m16.LIBLINEAR_SOLVERS:
        monkeypatch.setenv(m16.LOGREG_SOLVER_ENV, solver)
        out = m16.fit_input("logreg", X)
        assert out is not X
        assert out.indices.dtype == np.int32 and out.indptr.dtype == np.int32
        assert np.array_equal(out.toarray(), X.toarray())  # values preserved
    monkeypatch.setenv(m16.LOGREG_SOLVER_ENV, "liblinear_dual")
    dense = m16.fit_input("logreg", np.zeros((2, 2)))
    assert dense is not None and not hasattr(dense, "indices")
    already = sparse.csr_matrix(np.eye(2))
    assert m16.fit_input("logreg", already) is already  # no needless copy
