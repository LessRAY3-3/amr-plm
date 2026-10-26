"""Pure-logic tests for scripts/17b_embed_alleles.py (no torch anywhere)."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pd = pytest.importorskip("pandas")

from amr_contract import read_fasta, sha256_file  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / filename)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m17 = _load("embed_17b", "17b_embed_alleles.py")


# ---------------------------------------------------------------- allele ids


@pytest.mark.parametrize(("symbol", "expected"), [
    ("blaTEM-1", "TEM-1"),
    ("blaCTX-M-15", "CTX-M-15"),
    ("blaOKP-A-11", "OKP-A-11"),
    ("blaNDM-16b", "NDM-16b"),
    ("blaSHV-2A", "SHV-2A"),
    ("blaTEMp_C32T", None),          # promoter symbol
    ("blaTEMp_G162T", None),         # promoter symbol
    ("blaSHV_C-112A", "SHV_C-112A"), # kept here; POINT rows filtered by subtype
    ("bla", None),                   # empty allele id
    ("gyrA_S83L", None),             # not bla
    ("", None),
])
def test_allele_id_filters(symbol, expected):
    assert m17.allele_id(symbol) == expected


def test_extract_allele_ids_excludes_point_and_promoter_rows():
    variants = pd.DataFrame([
        {"genome_id": "G1", "gene_symbol": "blaTEM-1", "element_subtype": "AMR"},
        {"genome_id": "G1", "gene_symbol": "blaTEM-1", "element_subtype": "AMR"},
        {"genome_id": "G1", "gene_symbol": "blaCTX-M-15", "element_subtype": "AMR"},
        {"genome_id": "G2", "gene_symbol": "blaSHV_C-112A", "element_subtype": "POINT"},
        {"genome_id": "G2", "gene_symbol": "blaTEMp_C32T", "element_subtype": "POINT"},
        {"genome_id": "G2", "gene_symbol": "blaTEMp_C141G", "element_subtype": "AMR"},
        {"genome_id": "G2", "gene_symbol": "bla", "element_subtype": "AMR"},
        {"genome_id": "G3", "gene_symbol": "gyrA_S83L", "element_subtype": "POINT"},
    ])
    assert m17.extract_allele_ids(variants) == ["CTX-M-15", "TEM-1"]
    rows = m17.protein_allele_rows(variants)
    assert set(rows["allele_id"]) == {"CTX-M-15", "TEM-1"}
    assert "allele_id" not in variants.columns  # input untouched


def test_protein_allele_rows_requires_columns():
    with pytest.raises(ValueError, match="missing columns"):
        m17.protein_allele_rows(pd.DataFrame([{"genome_id": "G1"}]))


# ------------------------------------------------------------------- sources


@pytest.mark.parametrize(("filename", "expected"), [
    ("A-TEM-1-prot.fasta", "TEM-1"),
    ("D-OXA-48-prot.fasta", "OXA-48"),
    ("B-NDM-1-prot.fasta", "NDM-1"),
    ("A-OKP-A-11-prot.fasta", "OKP-A-11"),
    ("BLDB.php__prot=A.html", None),
    ("TEM-1-prot.fasta", None),      # missing class prefix
    ("notes.txt", None),
])
def test_bldb_key(filename, expected):
    assert m17.bldb_key(filename) == expected


def test_amrprot_index_pipe_and_bla_keys(tmp_path):
    fa = tmp_path / "AMRProt.fa"
    fa.write_text(
        ">AMRFINDER_PROT_1|blaCMY-2 some description\nMKFFLRR\n"
        ">WP_000000002.1\nACDEFG\n"
        ">blaFOX-5|x\nMXX\n"          # noncanonical -> record dropped
    )
    index = m17.amrprot_index(fa)
    assert index["CMY-2"] == "MKFFLRR"       # via bla-prefix strip
    assert index["blaCMY-2"] == "MKFFLRR"
    assert index["WP_000000002.1"] == "ACDEFG"
    assert "FOX-5" not in index and "blaFOX-5" not in index


# -------------------------------------------------------------------- build


def _fixture_inputs(tmp_path: Path):
    variants = pd.DataFrame([
        {"genome_id": "G1", "gene_symbol": "blaTEM-1", "element_subtype": "AMR"},
        {"genome_id": "G2", "gene_symbol": "blaCTX-M-14", "element_subtype": "AMR"},
        {"genome_id": "G2", "gene_symbol": "blaCMY-2", "element_subtype": "AMR"},
        {"genome_id": "G3", "gene_symbol": "blaFOX-5", "element_subtype": "AMR"},
        {"genome_id": "G3", "gene_symbol": "blaTEMp_C32T", "element_subtype": "POINT"},
    ])
    variants_path = tmp_path / "amrfinder_variants.csv"
    variants.to_csv(variants_path, index=False)

    bldb = tmp_path / "bldb_cache_fasta"
    bldb.mkdir()
    (bldb / "A-TEM-1-prot.fasta").write_text(
        ">gi|1|gb|X.1|TEM-1| class A beta-lactamase TEM-1\n"
        "MSIQHFRVALIPFFAAFCLPVF\nAHPETLVKVKDAEDQLG\n"
    )
    (bldb / "A-CTX-M-14-prot.fasta").write_text(">ctx\nMVKKSLRQFTLMATATVT\n")
    (bldb / "junk.txt").write_text("ignored")

    amrprot = tmp_path / "AMRProt.fa"
    amrprot.write_text(">ACC_1|blaCMY-2\nMKQSTKKPL\n")
    return variants_path, bldb, amrprot


def test_build_prefers_bldb_then_amrprot(tmp_path):
    variants_path, bldb, amrprot = _fixture_inputs(tmp_path)
    out_fa = tmp_path / "allele_seqs.fa"
    missing = tmp_path / "missing_alleles.txt"
    stats = m17.build(variants_path, bldb, amrprot, out_fa, missing)

    assert stats["alleles_requested"] == 4        # promoter row excluded
    assert stats["built"] == 3
    assert stats["from_bldb"] == 2
    assert stats["from_amrprot"] == 1
    assert stats["missing"] == 1
    assert stats["out_sha256"] == sha256_file(out_fa)

    records = read_fasta(out_fa)                  # FASTA parse round-trip
    assert list(records) == ["CMY-2", "CTX-M-14", "TEM-1"]  # sorted allele order
    assert records["TEM-1"] == "MSIQHFRVALIPFFAAFCLPVFAHPETLVKVKDAEDQLG"
    assert records["CMY-2"] == "MKQSTKKPL"
    assert missing.read_text() == "FOX-5\n"


def test_build_labels_actual_source_when_bldb_sequence_invalid(tmp_path):
    """BLDB file present but noncanonical: AMRProt rescues -> from_amrprot."""
    variants_path, bldb, amrprot = _fixture_inputs(tmp_path)
    (bldb / "A-FOX-5-prot.fasta").write_text(">fox\nMXX\n")  # noncanonical -> unusable
    amrprot.write_text(">ACC_1|blaCMY-2\nMKQSTKKPL\n>ACC_2|blaFOX-5\nMSTASK\n")
    out_fa = tmp_path / "allele_seqs.fa"
    stats = m17.build(variants_path, bldb, amrprot, out_fa, tmp_path / "missing.txt")
    assert stats["built"] == 4
    assert stats["from_bldb"] == 2          # TEM-1 + CTX-M-14 only
    assert stats["from_amrprot"] == 2       # CMY-2 + the AMRProt-rescued FOX-5
    assert read_fasta(out_fa)["FOX-5"] == "MSTASK"


def test_build_without_amrprot_lists_all_gaps(tmp_path):
    variants_path, bldb, _ = _fixture_inputs(tmp_path)
    out_fa = tmp_path / "allele_seqs.fa"
    missing = tmp_path / "missing_alleles.txt"
    stats = m17.build(variants_path, bldb, None, out_fa, missing)
    assert stats["built"] == 2
    assert missing.read_text().splitlines() == ["CMY-2", "FOX-5"]


def test_build_missing_file_empty_when_fully_resolved(tmp_path):
    variants_path, bldb, amrprot = _fixture_inputs(tmp_path)
    (bldb / "B-FOX-5-prot.fasta").write_text(">fox\nMSTASK\n")
    out_fa = tmp_path / "allele_seqs.fa"
    missing = tmp_path / "missing_alleles.txt"
    stats = m17.build(variants_path, bldb, amrprot, out_fa, missing)
    assert stats["missing"] == 0
    assert missing.read_text() == ""


def test_real_inputs_if_present():
    """On m4 the real tables must be buildable; fresh checkouts skip via the
    exists guard below (data/raw/bldb_cache_fasta is gitignored, AGENTS rule 6)."""
    variants = REPO / "data/processed/amrfinder_variants.csv"
    bldb = REPO / "data/raw/bldb_cache_fasta"
    if not variants.is_file() or not bldb.is_dir():
        pytest.skip("real data not present")
    ids = m17.extract_allele_ids(pd.read_csv(variants, dtype=str, keep_default_na=False))
    assert len(ids) > 300
    assert "TEM-1" in ids and "CMY-2" in ids
    assert not any(m17.PROMOTER_RE.search(i) for i in ids)
    assert m17.bldb_index(bldb)  # non-empty index
