"""Stage-5 ProSST scoring (script 23) pure-logic tests.

Covers the ref/construct diff with WT-residue assertions, the official
structure-token wrap, the CSV/sha256 writers, the readiness report shape, and
the token cache round-trip. Heavy deps (torch / transformers / ProSST code)
are importorskip-gated; foldseek is intentionally NOT required (official
ProSST-2048 chain uses the GVP quantizer) and is only probed for provenance.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "23_prosst_score.py"

_LOADED = {}


def _load():
    if "s23" not in _LOADED:
        assert SCRIPT.exists(), SCRIPT
        spec = importlib.util.spec_from_file_location("test23_prosst_score", SCRIPT)
        mod = importlib.util.module_from_spec(spec)
        sys.modules["test23_prosst_score"] = mod
        spec.loader.exec_module(mod)
        _LOADED["s23"] = mod
    return _LOADED["s23"]


@pytest.fixture()
def s23():
    return _load()


REF = "MSLYRRLVLLSCLSWPLAGF"  # synthetic 20-aa reference


# ---------------------------------------------------------------------------
# fasta helpers
# ---------------------------------------------------------------------------


def test_read_fasta_records(tmp_path, s23):
    fa = tmp_path / "x.fasta"
    fa.write_text(">KPC-10 n_variants=2 status=ok\nMSLYR\nRLVLL\n>KPC-2\nAAAAA\n")
    records = s23.read_fasta_records(fa)
    assert records == {"KPC-10": "MSLYRRLVLL", "KPC-2": "AAAAA"}
    assert s23.read_fasta_record(fa, "KPC-2") == "AAAAA"
    with pytest.raises(KeyError):
        s23.read_fasta_record(fa, "missing")


# ---------------------------------------------------------------------------
# mutations + WT assertions
# ---------------------------------------------------------------------------


def test_mutation_diff_single_sub(s23):
    construct = list(REF)
    construct[4] = "W"  # R5W
    subs = s23.mutations_from_alignment(
        REF, "".join(construct), variant="syn", expect_n_variants=1
    )
    assert subs == [
        {"ref_pos": 5, "construct_pos": 5, "wt_aa": "R", "mut_aa": "W"}
    ]


def test_mutation_diff_wt_baseline(s23):
    assert s23.mutations_from_alignment(REF, REF, variant="wt", expect_n_variants=0) == []


def test_mutation_diff_count_mismatch_raises(s23):
    construct = list(REF)
    construct[4] = "W"
    with pytest.raises(ValueError, match="n_variants=2"):
        s23.mutations_from_alignment(
            REF, "".join(construct), variant="syn", expect_n_variants=2
        )


def test_mutation_diff_nonstandard_aa_raises(s23):
    with pytest.raises(ValueError, match="non-standard AA"):
        s23.mutations_from_alignment(REF, REF[:-1] + "X", variant="bad")


def test_mutation_diff_indel_not_scored_as_sub(s23):
    # 3-residue insertion in the middle; flanking mismatch must not be paired
    construct = REF[:8] + "GGG" + REF[8:]
    subs = s23.mutations_from_alignment(REF, construct, variant="ins")
    assert subs == []
    # deletion
    subs = s23.mutations_from_alignment(REF, REF[:8] + REF[11:], variant="del")
    assert subs == []


def test_mutation_diff_multi_sub_equal_length(s23):
    construct = list(REF)
    construct[0] = "A"
    construct[19] = "C"
    subs = s23.mutations_from_alignment(
        REF, "".join(construct), variant="combo", expect_n_variants=2
    )
    assert [(s["ref_pos"], s["mut_aa"]) for s in subs] == [(1, "A"), (20, "C")]


# ---------------------------------------------------------------------------
# official ProSST token wrap
# ---------------------------------------------------------------------------


def test_tokenize_structure_sequence_matches_official_wrap(s23):
    # official: shift +3, wrap [1, ..., 2]; vocab 2048 -> ids 3..2050
    assert s23.tokenize_structure_sequence([]) == [1, 2]
    assert s23.tokenize_structure_sequence([0, 1, 2047]) == [1, 3, 4, 2050, 2]
    assert s23.CLS_ID == 1 and s23.EOS_ID == 2 and s23.MASK_ID == 24


# ---------------------------------------------------------------------------
# csv / sha256 writers
# ---------------------------------------------------------------------------


def test_write_csv_atomic_and_sha256(tmp_path, s23):
    out = tmp_path / "scores.csv"
    rows = [
        {"variant": "KPC-2", "prosst_score": "0.000000", "n_tokens": 293,
         "structure_source": "esmfold2:KPC-2.pdb", "status": "ok"},
    ]
    fields = ["variant", "prosst_score", "n_tokens", "structure_source", "status"]
    s23.write_csv_atomic(out, rows, fields)
    text = out.read_text()
    assert text.splitlines()[0] == ",".join(fields)
    assert "KPC-2,0.000000,293" in text
    digest = s23.sha256_file(out)
    assert len(digest) == 64
    assert not list(tmp_path.glob("*.tmp"))


# ---------------------------------------------------------------------------
# token cache round-trip / schema / miss branches
# ---------------------------------------------------------------------------


@pytest.fixture()
def cache_dir(tmp_path, monkeypatch, s23):
    d = tmp_path / "3di_cache"
    monkeypatch.setattr(s23, "CACHE_DIR", d)
    return d


def test_token_cache_roundtrip(tmp_path, monkeypatch, s23):
    monkeypatch.setattr(s23, "CACHE_DIR", tmp_path / "3di_cache")
    assert s23.load_cached_tokens("KPC-2") is None
    pdb = tmp_path / "KPC-2.pdb"
    pdb.write_text("ATOM\n")
    s23.save_tokens("KPC-2", pdb, "ACDE", [11, 22, 33, 44])
    payload = s23.load_cached_tokens("KPC-2")
    assert payload is not None
    assert payload["tokens"] == [11, 22, 33, 44]
    assert payload["quantizer"] == s23.QUANTIZER_NAME
    assert payload["sequence"] == "ACDE"
    # corrupt cache -> treated as miss
    s23.cache_path("KPC-2").write_text("{broken")
    assert s23.load_cached_tokens("KPC-2") is None


def test_cache_miss_quantizer_name_mismatch(cache_dir, s23):
    """Cache written by a different quantizer must be a miss, not silently reused."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    path = s23.cache_path("KPC-2")
    payload = {
        "variant": "KPC-2",
        "pdb": "KPC-2.pdb",
        "quantizer": "other_quantizer_v1",
        "n_tokens": 4,
        "seq_len": 4,
        "sequence": "ACDE",
        "tokens": [11, 22, 33, 44],
    }
    path.write_text(json.dumps(payload))
    assert s23.load_cached_tokens("KPC-2") is None
    # pre-quantizer caches (no "quantizer" key) are equally unusable
    del payload["quantizer"]
    path.write_text(json.dumps(payload))
    assert s23.load_cached_tokens("KPC-2") is None


def test_cache_miss_zero_byte_file(cache_dir, s23):
    cache_dir.mkdir(parents=True, exist_ok=True)
    s23.cache_path("KPC-2").write_text("")
    assert s23.load_cached_tokens("KPC-2") is None


def test_cache_miss_empty_tokens_list(cache_dir, s23):
    cache_dir.mkdir(parents=True, exist_ok=True)
    payload = {
        "variant": "KPC-2",
        "pdb": "KPC-2.pdb",
        "quantizer": s23.QUANTIZER_NAME,
        "n_tokens": 0,
        "seq_len": 4,
        "sequence": "ACDE",
        "tokens": [],
    }
    s23.cache_path("KPC-2").write_text(json.dumps(payload))
    assert s23.load_cached_tokens("KPC-2") is None


def test_cache_miss_tokens_not_list(cache_dir, s23):
    cache_dir.mkdir(parents=True, exist_ok=True)
    for bad in ("0,1", 123, {"0": 1}):
        payload = {
            "variant": "KPC-2",
            "pdb": "KPC-2.pdb",
            "quantizer": s23.QUANTIZER_NAME,
            "n_tokens": 1,
            "seq_len": 1,
            "sequence": "A",
            "tokens": bad,
        }
        s23.cache_path("KPC-2").write_text(json.dumps(payload))
        assert s23.load_cached_tokens("KPC-2") is None, bad


def test_save_tokens_returns_payload(tmp_path, cache_dir, s23):
    pdb = tmp_path / "KPC-2.pdb"
    pdb.write_text("ATOM\n")
    tokens = [11, 22, 33, 44]
    payload = s23.save_tokens("KPC-2", pdb, "ACDE", tokens)
    assert payload["tokens"] == tokens
    assert payload["n_tokens"] == len(tokens) == 4
    assert payload["seq_len"] == 4
    assert payload["quantizer"] == s23.QUANTIZER_NAME
    assert payload["pdb_sha256"] == s23.sha256_file(pdb)
    assert json.loads(s23.cache_path("KPC-2").read_text()) == payload


def test_cache_miss_after_refold_pdb_sha256_mismatch(tmp_path, cache_dir, s23):
    """Re-folding changes the PDB -> old tokens must not be silently reused."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    pdb = tmp_path / "KPC-2.pdb"
    pdb.write_text("ATOM\n")
    s23.save_tokens("KPC-2", pdb, "ACDE", [11, 22, 33, 44])
    assert s23.load_cached_tokens("KPC-2", pdb) is not None
    pdb.write_text("ATOM\nREMARK refolded\n")
    assert s23.load_cached_tokens("KPC-2", pdb) is None
    assert s23.load_cached_tokens("KPC-2") is None
    # pre-fingerprint cache (no pdb_sha256 key) is unusable too
    payload = json.loads(s23.cache_path("KPC-2").read_text())
    del payload["pdb_sha256"]
    s23.cache_path("KPC-2").write_text(json.dumps(payload))
    assert s23.load_cached_tokens("KPC-2", pdb) is None


def test_ensure_structure_tokens_force_requantizes(tmp_path, cache_dir, s23):
    cache_dir.mkdir(parents=True, exist_ok=True)
    pdb = tmp_path / "KPC-2.pdb"
    pdb.write_text("ATOM\n")
    s23.save_tokens("KPC-2", pdb, "ACDE", [11, 22, 33, 44])

    class FakeQuantizer:
        calls = 0

        def quantize(self, path):
            FakeQuantizer.calls += 1
            return "ACDE", [9, 9, 9, 9]

    quantizer = FakeQuantizer()
    payload = s23.ensure_structure_tokens(quantizer, "KPC-2", pdb)
    assert payload["tokens"] == [11, 22, 33, 44] and FakeQuantizer.calls == 0
    payload = s23.ensure_structure_tokens(quantizer, "KPC-2", pdb, force=True)
    assert FakeQuantizer.calls == 1
    assert payload["tokens"] == [9, 9, 9, 9]
    assert s23.load_cached_tokens("KPC-2", pdb)["tokens"] == [9, 9, 9, 9]


# ---------------------------------------------------------------------------
# readiness report (foldseek absent must not block score_ready)
# ---------------------------------------------------------------------------


def test_readiness_shape(tmp_path, s23):
    report = s23.readiness(tmp_path)
    for key in ("prosst_2048", "prosst_code", "torch_geometric", "torch_scatter",
                "foldseek", "foldseek_note", "structures_n", "score_ready"):
        assert key in report, key
    assert report["structures_n"] == 0
    assert "not_required_for_prosst_2048" in report["foldseek_note"]
    # score_ready only depends on weights + ProSST code, never on foldseek
    if report["prosst_2048"].startswith("missing"):
        assert report["score_ready"] is False
    else:
        assert isinstance(report["score_ready"], bool)


def test_foldseek_probe_optional(tmp_path, monkeypatch, s23):
    """foldseek may or may not exist; the readiness probe must not raise either way."""
    monkeypatch.setattr(s23.shutil, "which", lambda name: None)
    report = s23.readiness(tmp_path)
    assert report["foldseek"] == "absent"

    fake = tmp_path / "bin" / "foldseek"
    fake.parent.mkdir(parents=True)
    fake.write_text("#!/bin/sh\n")
    monkeypatch.setattr(s23.shutil, "which", lambda name: str(fake))
    report = s23.readiness(tmp_path)
    assert report["foldseek"] == str(fake)


# ---------------------------------------------------------------------------
# heavy-path smoke (skipped without torch/PyG/biotite + ProSST code + structures)
# Real coverage path: the ProSST-dedicated .venv-prosst (numpy 1.26.4), where
# biotite 0.39 / torch_geometric load cleanly and this smoke genuinely runs.
# Under the main NumPy 2.5.3 .venv, biotite.structure dies on a C-ABI
# ImportError, so the optional-dep gates below make that an explicit skip
# (pytest 9.1 plain importorskip only skips ModuleNotFoundError). No try/except
# around the quantizer: unrelated failures still surface as real errors.
# ---------------------------------------------------------------------------


def test_quantizer_smoke_wt_pdb():
    torch = pytest.importorskip("torch")
    del torch
    s23 = _load()
    pytest.importorskip("joblib")
    # optional GVP-quantizer runtime stacks: missing OR numpy-ABI-broken -> skip
    pytest.importorskip("torch_geometric", exc_type=ImportError)
    pytest.importorskip("biotite.structure", exc_type=ImportError)
    if not (s23.PROSST_CODE_ROOT / "prosst" / "structure").is_dir():
        pytest.skip("ProSST code not cloned")
    pdb = REPO / "results" / "structures_kpc_panel" / "KPC-2.pdb"
    if not pdb.exists():
        pytest.skip("panel structures not present")
    quantizer = s23.ProSSTQuantizer(device="cpu")
    seq, tokens = quantizer.quantize(pdb)
    assert len(tokens) == len(seq) >= 200
    assert all(isinstance(t, int) and 0 <= t < 2048 for t in tokens)


def test_json_payload_schema_keys(tmp_path, cache_dir, s23):
    # guard the documented cache schema against accidental renames
    pdb = tmp_path / "X.pdb"
    pdb.write_text("ATOM\n")
    payload = s23.save_tokens("X", pdb, "A", [0])
    assert set(payload) == {
        "variant", "pdb", "pdb_sha256", "quantizer", "n_tokens", "seq_len",
        "sequence", "tokens",
    }
    assert payload["pdb_sha256"] == s23.sha256_file(pdb)
    assert json.loads(s23.cache_path("X").read_text()) == payload


# ---------------------------------------------------------------------------
# run_panel plumbing with fakes (no torch / no weights)
# ---------------------------------------------------------------------------


def test_run_panel_plumbing(tmp_path, monkeypatch, s23):
    ref = s23.read_fasta_record(s23.REF_FASTA, s23.REF_SEQ_ID)
    assert len(ref) == 293, "allele_seqs.fa KPC-2 reference changed"
    mut = ref[:177] + ("Y" if ref[177] != "Y" else "A") + ref[178:]

    structures = tmp_path / "structures"
    structures.mkdir()
    (structures / "variants.fasta").write_text(
        f">KPC-2 n_variants=0 status=ok\n{ref}\n"
        f">KPC-2__D178Y n_variants=1 status=ok\n{mut}\n"
        f">broken n_variants=1 status=ok\n{ref}\n"  # seq_len mismatch -> error row
    )
    summary = structures / "summary.csv"
    summary.write_text(
        "variant,n_variants,seq_len,plddt_mean,pdb_path,status\n"
        "KPC-2,0,293,0.9,x.pdb,ok\n"
        "KPC-2__D178Y,1,293,0.9,x.pdb,ok\n"
        "broken,1,10,0.9,x.pdb,ok\n"
    )

    monkeypatch.setattr(s23, "OUT_DIR", tmp_path / "out")
    monkeypatch.setattr(s23, "_quantizer_or_none", lambda: None)

    def fake_tokens(quantizer, variant, pdb_path, force=False, *, allow_legacy=False):
        seq = ref if variant != "KPC-2__D178Y" else mut
        return {"sequence": seq, "tokens": [7] * len(seq)}

    monkeypatch.setattr(s23, "ensure_structure_tokens", fake_tokens)

    class FakeScorer:
        def dllr_batch(self, seq, triples, structure_tokens):
            assert len(structure_tokens) == len(seq)
            return [1.5] * len(triples)

    out = s23.run_panel(FakeScorer(), structures, summary)
    rows = {r["variant"]: r for r in csv.DictReader(out.open())}
    assert rows["KPC-2"]["status"] == "ok"
    assert float(rows["KPC-2"]["prosst_score"]) == 0.0        # WT baseline
    assert rows["KPC-2__D178Y"]["status"] == "ok"
    assert float(rows["KPC-2__D178Y"]["prosst_score"]) == 1.5  # 1 sub x 1.5
    assert rows["KPC-2__D178Y"]["n_tokens"] == "293"
    assert rows["broken"]["status"].startswith("error:")       # isolated
    assert (tmp_path / "out" / "scores.sha256").exists()
