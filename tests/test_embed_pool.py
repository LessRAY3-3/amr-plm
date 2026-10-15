"""Pure-logic tests for scripts/embed_02_genome_pool.py (no torch)."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pd = pytest.importorskip("pandas")

from amr_contract import sha256_file  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / filename)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m02 = _load("embed_02", "embed_02_genome_pool.py")


# ------------------------------------------------------------------- pooling


def test_pool_genome_features_mean_and_flags():
    allele_ids = ["CTX-M-15", "TEM-1"]
    embeddings = np.array([[4.0, 5.0, 6.0], [1.0, 2.0, 3.0]], dtype=np.float32)
    pairs = [
        ("G1", "TEM-1"),
        ("G1", "CTX-M-15"),
        ("G1", "TEM-1"),   # duplicate allele: mean over unique set
        ("G2", "TEM-9"),   # allele absent from cache
        # G3: genome with no bla rows at all
    ]
    pool = m02.pool_genome_features(allele_ids, embeddings, pairs,
                                    ["G1", "G2", "G3", "G4"])
    assert list(pool["genome_ids"].astype(str)) == ["G1", "G2", "G3", "G4"]
    np.testing.assert_allclose(pool["features"][0], [2.5, 3.5, 4.5])
    np.testing.assert_array_equal(pool["features"][1], np.zeros(3, np.float32))
    np.testing.assert_array_equal(pool["features"][2], np.zeros(3, np.float32))
    np.testing.assert_array_equal(pool["features"][3], np.zeros(3, np.float32))
    assert pool["has_bla"].tolist() == [1, 1, 0, 0]
    assert pool["n_alleles"].tolist() == [2, 1, 0, 0]
    assert pool["n_alleles_used"].tolist() == [2, 0, 0, 0]
    assert pool["features"].dtype == np.float32


def test_pool_ignores_pairs_outside_universe():
    pool = m02.pool_genome_features(["TEM-1"], np.ones((1, 2), np.float32),
                                    [("G1", "TEM-1"), ("G9", "TEM-1")], ["G1"])
    assert pool["has_bla"].tolist() == [1]
    assert pool["n_alleles"].tolist() == [1]


def test_pool_rejects_bad_inputs():
    with pytest.raises(ValueError, match="shape"):
        m02.pool_genome_features(["A"], np.ones((2, 3), np.float32), [], ["G"])
    with pytest.raises(ValueError, match="duplicate"):
        m02.pool_genome_features(["A"], np.ones((1, 3), np.float32), [], ["G", "G"])


# ---------------------------------------------------------------- build path


def _write_fixture(tmp_path: Path):
    allele_npz = tmp_path / "esmc600m_allele.npz"
    ids = np.asarray(["CTX-M-15", "TEM-1"], dtype=np.str_)
    embedding = np.array([[4.0, 5.0, 6.0], [1.0, 2.0, 3.0]], dtype=np.float32)
    with open(allele_npz, "wb") as fh:
        np.savez(fh, ids=ids, embedding=embedding, sha256=np.str_("fasta-sha"),
                 model=np.str_("biohub/ESMC-600M"), pooling=np.str_("mean_residue"))

    variants = pd.DataFrame([
        {"genome_id": "G1", "gene_symbol": "blaTEM-1", "element_subtype": "AMR"},
        {"genome_id": "G2", "gene_symbol": "blaCTX-M-15", "element_subtype": "AMR"},
        {"genome_id": "G2", "gene_symbol": "blaTEMp_C32T", "element_subtype": "POINT"},
        {"genome_id": "G3", "gene_symbol": "gyrA_S83L", "element_subtype": "POINT"},
    ])
    variants_path = tmp_path / "amrfinder_variants.csv"
    variants.to_csv(variants_path, index=False)

    labels = pd.DataFrame({"genome_id": ["G1", "G2", "G3", "G_LAB"]})
    labels_path = tmp_path / "labels_genome_drug.csv"
    labels.to_csv(labels_path, index=False)
    return allele_npz, variants_path, labels_path


def test_build_writes_contract_npz(tmp_path):
    allele_npz, variants_path, labels_path = _write_fixture(tmp_path)
    out = tmp_path / "genome_features.npz"
    stats = m02.build(allele_npz, variants_path, labels_path, out)

    assert stats["n_genomes"] == 4            # union(labels, variants): G1,G2,G3,G_LAB
    assert stats["n_with_bla"] == 2           # POINT-only G3 stays has_bla=0
    assert stats["n_without_bla"] == 2
    assert stats["n_zero_despite_bla"] == 0
    assert stats["dim"] == 3

    with np.load(out, allow_pickle=False) as data:
        gids = data["genome_ids"].astype(str)
        assert list(gids) == ["G1", "G2", "G3", "G_LAB"]
        np.testing.assert_allclose(data["features"][0], [1, 2, 3])    # TEM-1
        np.testing.assert_allclose(data["features"][1], [4, 5, 6])    # CTX-M-15
        np.testing.assert_array_equal(data["has_bla"], [1, 1, 0, 0])
        assert str(data["sha256"]) == sha256_file(allele_npz)
        assert str(data["variants_sha256"]) == sha256_file(variants_path)
        assert str(data["labels_sha256"]) == sha256_file(labels_path)


def test_pool_is_fresh_detects_stale_inputs(tmp_path):
    allele_npz, variants_path, labels_path = _write_fixture(tmp_path)
    out = tmp_path / "genome_features.npz"
    m02.build(allele_npz, variants_path, labels_path, out)
    assert m02.pool_is_fresh(out, sha256_file(allele_npz), sha256_file(variants_path), 4)
    assert not m02.pool_is_fresh(out, "other-allele-sha", sha256_file(variants_path), 4)
    assert not m02.pool_is_fresh(out, sha256_file(allele_npz), "other-variants-sha", 4)
    assert not m02.pool_is_fresh(out, sha256_file(allele_npz), sha256_file(variants_path), 5)
    assert not m02.pool_is_fresh(tmp_path / "absent.npz", "a", "b", 4)


def test_genome_universe_without_labels(tmp_path):
    variants = pd.DataFrame({"genome_id": ["G1", "G2"]})
    assert m02.genome_universe(variants, None) == ["G1", "G2"]


def test_build_zero_despite_bla_counts_missing_alleles(tmp_path):
    allele_npz, variants_path, _ = _write_fixture(tmp_path)
    out = tmp_path / "genome_features.npz"
    # shrink the cache to TEM-1 only: G2 still carries CTX-M-15 -> zero vector
    with open(allele_npz, "wb") as fh:
        np.savez(fh, ids=np.asarray(["TEM-1"], dtype=np.str_),
                 embedding=np.array([[1.0, 2.0, 3.0]], dtype=np.float32),
                 sha256=np.str_("fasta-sha"))
    stats = m02.build(allele_npz, variants_path, None, out)
    assert stats["n_with_bla"] == 2
    assert stats["n_zero_despite_bla"] == 1   # G2: has CTX-M-15 but no embedding
