"""Pure-logic tests for scripts/25_sae.py (no torch; .venv-ci runnable)."""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
scipy = pytest.importorskip("scipy")
stats = scipy.stats

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / filename)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


sae = _load("sae25", "25_sae.py")


# ------------------------------------------------------------------ CLI


@pytest.mark.parametrize("command", ["extract", "train", "analyze"])
def test_help_exits_zero(command):
    with pytest.raises(SystemExit) as exc:
        sae.main([command, "--help"])
    assert exc.value.code == 0


def test_parser_defaults():
    args = sae.build_parser().parse_args(["train"])
    assert args.dict_size == 32768
    assert args.l1 == 0.02
    assert args.batch_size == 1024
    assert args.epochs == 50
    assert args.lr == 3e-4
    assert args.seed == 42


def test_extract_default_out_includes_layer():
    args = sae.build_parser().parse_args(["extract"])
    sae._apply_extract_defaults(args)
    assert args.out.name == "esmc600m_allele_L18.npz"


# ------------------------------------------------------------ fasta / dedup


def _write_fasta(path, records):
    lines = []
    for name, seq in records:
        lines.append(f">{name}")
        lines.extend(seq[i:i + 60] for i in range(0, len(seq), 60))
    path.write_text("\n".join(lines) + "\n")


def test_read_fasta_and_dedupe(tmp_path):
    fa = tmp_path / "t.fa"
    _write_fasta(fa, [
        ("A1", "ACDEFGHIKL"),
        ("A2", "ACDEFGHIKL"),  # exact duplicate sequence
        ("B1", "MNPQRSTVWY"),
    ])
    from amr_contract import read_fasta

    records = read_fasta(fa)
    assert list(records) == ["A1", "A2", "B1"]
    keep_ids, keep_seqs, stats_ = sae.dedupe_sequences(list(records), list(records.values()))
    assert keep_ids == ["A1", "B1"]
    assert keep_seqs == ["ACDEFGHIKL", "MNPQRSTVWY"]
    assert stats_ == {"n_input": 3, "n_unique": 2, "n_dup_dropped": 1}


def test_dedupe_rejects_noncanonical():
    with pytest.raises(ValueError):
        sae.dedupe_sequences(["x"], ["ACDEFZ"])


def test_read_fasta_rejects_duplicate_ids(tmp_path):
    from amr_contract import read_fasta

    fa = tmp_path / "dup.fa"
    fa.write_text(">A\nACDE\n>A\nACDE\n")
    with pytest.raises(ValueError):
        read_fasta(fa)


def test_expand_variant_sequences(tmp_path):
    fa = tmp_path / "a.fa"
    _write_fasta(fa, [("TEM-1", "MKTAYIAKQR"), ("KPC-2", "MKTAYIAKQV")])
    from amr_contract import read_fasta

    records = read_fasta(fa)
    csv_path = tmp_path / "v.csv"
    csv_path.write_text(
        "genome_id,species,contig,start,stop,gene_symbol,allele_name,element_type,"
        "element_subtype,class,subclass,identity,coverage,point_mutation,method\n"
        "g1,E.coli,c1,1,30,blaTEM-1,tem,AMR,AMR,BETA,L,100,100,0,ALLELEX\n"
        "g2,E.coli,c1,1,30,blaKPC-2,kpc,AMR,AMR,BETA,L,100,100,0,ALLELEX\n"
        "g3,E.coli,c1,1,30,blaOXY,oxy,AMR,AMR,BETA,L,100,100,0,ALLELEX\n"
        "g4,E.coli,c1,1,30,gyrA_S83L,gyr,AMR,AMR,QUIN,R,100,100,1,ALLELEX\n"
        "g5,E.coli,c1,1,30,blaTEMp_C32T,prm,AMR,AMR,BETA,L,100,100,1,ALLELEX\n"
    )
    exp = sae.expand_variant_sequences(csv_path, records)
    assert exp["n_allele_ids"] == 3  # TEM-1, KPC-2, OXY (promoter + non-bla filtered)
    assert exp["n_resolved"] == 2
    assert exp["unresolved"] == ["OXY"]


# ------------------------------------------------------------- SAE math


def test_sae_forward_numpy_shapes_and_relu():
    rng = np.random.default_rng(0)
    X = rng.normal(size=(7, 5)).astype(np.float32)
    W_enc = rng.normal(size=(5, 11)).astype(np.float32)
    b_enc = rng.normal(size=(11,)).astype(np.float32)
    W_dec = rng.normal(size=(11, 5)).astype(np.float32)
    b_dec = rng.normal(size=(5,)).astype(np.float32)
    f, x_hat = sae.sae_forward_np(W_enc, b_enc, W_dec, b_dec, X)
    assert f.shape == (7, 11)
    assert x_hat.shape == (7, 5)
    assert (f >= 0).all()
    # manual check on row 0
    pre = X[0] @ W_enc + b_enc
    np.testing.assert_allclose(f[0], np.maximum(pre, 0), rtol=1e-6)
    np.testing.assert_allclose(x_hat[0], f[0] @ W_dec + b_dec, rtol=1e-6)


def test_sae_zero_latents_decode_to_bias():
    d, dict_size = 4, 6
    W_enc = np.zeros((d, dict_size), dtype=np.float32)
    b_enc = np.full(dict_size, -1.0, dtype=np.float32)  # ReLU always off
    W_dec = np.ones((dict_size, d), dtype=np.float32)
    b_dec = np.array([0.5, -0.5, 0.25, 0.0], dtype=np.float32)
    X = np.ones((3, d), dtype=np.float32)
    f, x_hat = sae.sae_forward_np(W_enc, b_enc, W_dec, b_dec, X)
    assert (f == 0).all()
    np.testing.assert_allclose(x_hat, np.tile(b_dec, (3, 1)))


def test_sae_l0_counts_active_latents():
    W_enc = np.zeros((2, 3), dtype=np.float32)
    b_enc = np.array([1.0, -1.0, 0.0], dtype=np.float32)
    W_dec = np.eye(3, 2, dtype=np.float32)
    b_dec = np.zeros(2, dtype=np.float32)
    X = np.ones((1, 2), dtype=np.float32)
    f, _ = sae.sae_forward_np(W_enc, b_enc, W_dec, b_dec, X)
    assert int((f > 0).sum()) == 1  # only latent 0 active (latent 2 is exactly 0)


# ------------------------------------------------------------- statistics


def test_bh_fdr_matches_hand_reference():
    # hand-worked BH: sorted p * n / rank, monotone from the back
    p = np.array([0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205])
    n = len(p)
    order = np.argsort(p)
    raw = np.empty(n)
    for rank, i in enumerate(order, start=1):
        raw[i] = p[i] * n / rank
    q_ref = np.minimum.accumulate(raw[order][::-1])[::-1]
    expected = np.empty(n)
    expected[order] = np.minimum(q_ref, 1.0)
    np.testing.assert_allclose(sae.bh_fdr(p), expected, rtol=1e-12)


def test_bh_fdr_uniform_p_stays_uniform():
    p = np.full(20, 0.5)
    q = sae.bh_fdr(p)
    np.testing.assert_allclose(q, p)


def test_bh_fdr_rejects_bad_input():
    with pytest.raises(ValueError):
        sae.bh_fdr(np.array([0.5, 1.5]))
    with pytest.raises(ValueError):
        sae.bh_fdr(np.array([np.nan]))


def test_hypergeom_sf_matches_scipy():
    for params in [(2, 50, 10, 5), (5, 50, 10, 5), (0, 50, 10, 5), (10, 50, 10, 5),
                   (3, 100, 40, 20), (12, 100, 40, 20)]:
        k, N, K, n = params
        got = sae.hypergeom_sf(k, N, K, n)
        want = float(stats.hypergeom.sf(k - 1, N, K, n))
        assert math.isclose(got, want, rel_tol=1e-9), params


def test_spearman_matches_scipy():
    rng = np.random.default_rng(1)
    X = rng.normal(size=(80, 4))
    X[:, 1] = np.arange(80)  # perfect monotone
    X[:, 2] = -np.arange(80)
    y = rng.normal(size=80)
    rho, p = sae.spearman_columns(X, y)
    for j in range(4):
        ref = stats.spearmanr(X[:, j], y)
        assert math.isclose(float(rho[j]), float(ref.statistic), rel_tol=1e-9), j
        # p is a large-n normal approximation; scipy uses the t-distribution
        assert 0 <= p[j] <= 1


def test_mwu_matches_scipy_rank_biserial():
    rng = np.random.default_rng(2)
    X = rng.normal(size=(60, 3))
    labels = np.zeros(60, dtype=bool)
    labels[:20] = True
    X[labels, 0] += 2.0  # shifted feature
    effect, p = sae.mwu_label_test(X, labels)
    u_ref = stats.mannwhitneyu(X[labels, 0], X[~labels, 0], alternative="two-sided")
    n1, n0 = 20, 40
    rb_ref = 2 * float(u_ref.statistic) / (n1 * n0) - 1.0
    assert math.isclose(float(effect[0]), rb_ref, rel_tol=1e-9)
    assert math.isclose(float(p[0]), float(u_ref.pvalue), rel_tol=1e-6)
    # null feature: effect near 0, p not extreme
    assert abs(float(effect[1])) < 0.5
    assert float(p[1]) > 0.01


def test_rankdata_average_matches_scipy():
    x = np.array([10.0, 20.0, 20.0, 30.0, 5.0])
    np.testing.assert_allclose(sae.rankdata_average(x), stats.rankdata(x))


def test_parse_mutant_and_apply():
    assert sae.parse_mutant("D179Y") == (179, "D", "Y")
    assert sae.parse_mutant("M1A") == (1, "M", "A")
    with pytest.raises(ValueError):
        sae.parse_mutant("not-a-mutant")
    seqs = sae.apply_mutations("MKTAYIA", {"M1A": (1, "M", "A"), "K2W": (2, "K", "W")})
    assert seqs["M1A"] == "AKTAYIA"
    assert seqs["K2W"] == "MWTAYIA"
    with pytest.raises(ValueError):
        sae.apply_mutations("MKT", {"X1A": (1, "X", "A")})  # wt letter mismatch
    with pytest.raises(ValueError):
        sae.apply_mutations("MKT", {"M9A": (9, "M", "A")})  # out of range


def test_omega_flags():
    pos = np.array([1, 162, 163, 182, 183, 300])
    np.testing.assert_array_equal(
        sae.omega_flags(pos, 163, 182),
        np.array([False, False, True, True, False, False]),
    )


def test_resume_plan_gap_fill():
    cache = {
        "ids": np.array(["a", "c"]),
        "embedding": np.zeros((2, sae.EMBED_DIM), dtype=np.float32),
        "sha256": np.str_("abc"),
        "layer": np.int64(18),
    }
    done, missing = sae.resume_plan(cache, ["a", "b", "c"], "abc", 18, None)
    assert done == ["a", "c"]
    assert missing == ["b"]
    # layer mismatch -> full redo
    done, missing = sae.resume_plan(cache, ["a", "b"], "abc", 36, None)
    assert done == [] and missing == ["a", "b"]
    # sha mismatch -> full redo
    done, missing = sae.resume_plan(cache, ["a"], "xyz", 18, None)
    assert done == [] and missing == ["a"]


def test_collect_tem1_and_kpc2(tmp_path):
    tem_dir = tmp_path / "tem"
    tem_dir.mkdir()
    (tem_dir / "esmc-600m__BLAT_ECOLX_Deng_2012.csv").write_text(
        "model,assay,mutant,dms_score,dllr,wt_len\n"
        "esmc-600m,BLAT_ECOLX_Deng_2012,M1A,-1.0,-2.0,286\n"
        "esmc-600m,BLAT_ECOLX_Deng_2012,K2W,0.5,0.1,286\n"
    )
    (tem_dir / "esmc-600m__BLAT_ECOLX_Firnberg_2014.csv").write_text(
        "model,assay,mutant,dms_score,dllr,wt_len\n"
        "esmc-600m,BLAT_ECOLX_Firnberg_2014,M1A,-0.5,-1.0,286\n"
    )
    ids, mutants, by_assay = sae.collect_tem1_rows(tem_dir)
    assert ids == ["K2W", "M1A"]
    assert mutants["M1A"] == (1, "M", "A")
    assert len(by_assay["BLAT_ECOLX_Deng_2012"]) == 2
    assert len(by_assay["BLAT_ECOLX_Firnberg_2014"]) == 1

    kpc = tmp_path / "kpc.csv"
    kpc.write_text(
        "model,mutant,sequential_pos,wt_aa,mut_aa,dllr,label,in_omega_loop,"
        "in_known_decision_region,note\n"
        "esmc-6b,D179Y,179,D,Y,-10,1,1,1,\n"
        "esmc-6b,M1A,1,M,A,-1,0,0,0,\n"
    )
    kids, kmut, klab = sae.collect_kpc2_rows(kpc)
    assert kids == ["D179Y", "M1A"]
    assert klab.tolist() == [1, 0]
    assert kmut["D179Y"] == (179, "D", "Y")
