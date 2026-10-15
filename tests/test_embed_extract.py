"""Pure-logic tests for scripts/embed_01_extract_esmc600m.py (torch optional)."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / filename)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m01 = _load("embed_01", "embed_01_extract_esmc600m.py")


# ------------------------------------------------------------------ device


def test_auto_device_prefers_cuda_then_mps():
    assert m01.auto_device(True, True) == "cuda"
    assert m01.auto_device(False, True) == "mps"
    assert m01.auto_device(False, False) == "cpu"


def test_pick_dtype_str():
    assert m01.pick_dtype_str("cuda") == "bfloat16"
    assert m01.pick_dtype_str("mps") == "bfloat16"
    assert m01.pick_dtype_str("cpu") == "float32"


@pytest.mark.parametrize(("device", "mem_gb", "expected"), [
    ("cuda", 8.0, 16),    # RTX 4070 8G
    ("cuda", 6.0, 16),
    ("cuda", None, 16),   # unknown VRAM -> conservative
    ("cuda", 16.0, 32),
    ("cuda", 24.0, 64),
    ("cuda", 48.0, 128),
    ("mps", None, 32),
    ("cpu", None, 4),
])
def test_auto_batch_size(device, mem_gb, expected):
    assert m01.auto_batch_size(device, mem_gb) == expected


def test_auto_batch_size_halves_for_long_sequences():
    assert m01.auto_batch_size("cuda", 8.0, max_len=1200) == 8
    assert m01.auto_batch_size("cpu", None, max_len=2048) == 2
    assert m01.auto_batch_size("cuda", 8.0, max_len=400) == 16


# ----------------------------------------------------------------- pooling


def test_residue_pool_mask_strips_cls_eos_and_padding():
    mask = m01.residue_pool_mask([5, 3], total=5)
    np.testing.assert_array_equal(
        mask, np.array([[0, 1, 1, 1, 0], [0, 1, 0, 0, 0]], dtype=np.float32)
    )


def test_residue_pool_mask_keeps_specials_when_asked():
    mask = m01.residue_pool_mask([3], total=3, strip_cls=False, strip_eos=False)
    np.testing.assert_array_equal(mask, np.ones((1, 3), dtype=np.float32))


@pytest.mark.parametrize("lengths,total", [([0], 3), ([4], 3), ([], 3), ([1], 1), ([1], 2)])
def test_residue_pool_mask_rejects_bad_shapes(lengths, total):
    with pytest.raises(ValueError):
        m01.residue_pool_mask(lengths, total)


# ---------------------------------------------------------------- id select


def test_parse_ids_file_strips_comments_and_blanks():
    text = "# comment\nTEM-1\n\nCTX-M-15  \n#TEM-9\n"
    assert m01.parse_ids_file(text) == {"TEM-1", "CTX-M-15"}


def test_select_subset_order_limit_and_unknown(tmp_path):
    ids = ["A", "B", "C", "D"]
    assert m01.select_subset(ids, None, None) == ids
    assert m01.select_subset(ids, None, 2) == ["A", "B"]
    id_file = tmp_path / "ids.txt"
    id_file.write_text("C\nA\n")
    assert m01.select_subset(ids, id_file, None) == ["A", "C"]  # FASTA order kept
    id_file.write_text("NOPE\n")
    with pytest.raises(ValueError, match="not in FASTA"):
        m01.select_subset(ids, id_file, None)
    with pytest.raises(ValueError, match="limit"):
        m01.select_subset(ids, None, 0)
    with pytest.raises(ValueError, match="no sequences"):
        m01.select_subset([], None, None)


# ---------------------------------------------------------------- npz cache


def test_save_load_cache_roundtrip(tmp_path):
    ids = ["TEM-1", "KPC-2"]
    emb = np.arange(2 * m01.EMBED_DIM, dtype=np.float32).reshape(2, m01.EMBED_DIM)
    out = tmp_path / "cache.npz"
    m01.save_cache(out, ids, emb, "sha-of-fasta")
    cached = m01.load_cache(out)
    assert list(cached["ids"].astype(str)) == ids
    np.testing.assert_array_equal(cached["embedding"], emb)
    assert str(cached["sha256"]) == "sha-of-fasta"
    assert str(cached["model"]) == m01.ESMC_REPO
    assert str(cached["pooling"]) == "mean_residue"


def test_save_cache_rejects_bad_shapes_and_dtypes(tmp_path):
    with pytest.raises(ValueError, match="float32"):
        m01.save_cache(tmp_path / "a.npz", ["X"], np.zeros((1, m01.EMBED_DIM), np.float64), "s")
    with pytest.raises(ValueError, match="expected"):
        m01.save_cache(tmp_path / "b.npz", ["X"], np.zeros((1, 8), np.float32), "s")
    bad = np.full((2, m01.EMBED_DIM), np.nan, dtype=np.float32)
    with pytest.raises(ValueError, match="non-finite"):
        m01.save_cache(tmp_path / "c.npz", ["X", "Y"], bad, "s")


def test_cache_is_fresh(tmp_path):
    ids = ["TEM-1"]
    emb = np.zeros((1, m01.EMBED_DIM), dtype=np.float32)
    out = tmp_path / "cache.npz"
    m01.save_cache(out, ids, emb, "sha1")
    assert m01.cache_is_fresh(out, "sha1", ids)
    assert not m01.cache_is_fresh(out, "sha2", ids)          # fasta changed
    assert not m01.cache_is_fresh(out, "sha1", ["OTHER"])    # id subset changed
    assert not m01.cache_is_fresh(tmp_path / "absent.npz", "sha1", ids)
    (tmp_path / "corrupt.npz").write_bytes(b"not an npz")
    assert not m01.cache_is_fresh(tmp_path / "corrupt.npz", "sha1", ids)


# ----------------------------------------------------- batching (duck-typed)


class _FakeEmbedder:
    def __init__(self, dim: int = m01.EMBED_DIM):
        self.dim = dim
        self.calls: list[list[str]] = []

    def embed_seqs(self, seqs):
        self.calls.append(list(seqs))
        out = np.zeros((len(seqs), self.dim), dtype=np.float32)
        for i, seq in enumerate(seqs):
            out[i, :] = float(len(seq))
        return out


def test_embed_all_batches_and_preserves_order():
    records = {"A": "ACDE", "B": "ACDEFGH", "C": "ACDEFGHIK"}
    embedder = _FakeEmbedder()
    emb = m01.embed_all(embedder, records, ["A", "B", "C"], batch_size=2)
    assert embedder.calls == [["ACDE", "ACDEFGH"], ["ACDEFGHIK"]]
    np.testing.assert_array_equal(emb[:, 0], np.array([4, 7, 9], dtype=np.float32))


# ----------------------------------------------------------- torch optional


def test_lazy_torch_helpers():
    torch = pytest.importorskip("torch")
    m01._TORCH.clear()
    assert m01._load_torch() is torch

    @m01._lazy_no_grad
    def make():
        # decorator contract: grad mode is off for the wrapped call
        # (factory requires_grad=True is version-dependent under no_grad)
        assert not torch.is_grad_enabled()
        return torch.zeros(1)

    make()
