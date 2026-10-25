"""Stage-5 structures_kpc_panel (script 22) pure-logic tests.

Covers the Ambler->sequential anchor conversion (Ambler 179 == seq 178),
WT-residue assertion + quarantine routing, sequence construction (single /
combo substitutions, insertion anchors, deletion spans, conflict rules),
the scope filter (>=1 substitution; BLDB multi-allelic rows become
independent singles), and a real-panel wiring check that runs wherever the
repo data files exist. No torch / esm required.
"""

from __future__ import annotations

import importlib.util
import re
import sys
from pathlib import Path

import pytest

pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "22_structures_kpc_panel.py"
PANEL = REPO / "data" / "processed" / "clinical_variant_panel.csv"
FASTA = REPO / "data" / "processed" / "allele_seqs.fa"

_LOADED = {}


def _load():
    if "s22" not in _LOADED:
        assert SCRIPT.exists(), SCRIPT
        spec = importlib.util.spec_from_file_location("test22_structures_kpc_panel", SCRIPT)
        mod = importlib.util.module_from_spec(spec)
        sys.modules["test22_structures_kpc_panel"] = mod
        spec.loader.exec_module(mod)
        _LOADED["s22"] = mod
    return _LOADED["s22"]


@pytest.fixture(scope="module")
def s22():
    return _load()


REF = "ACDEFGHIKLMNPQRSTVWY"  # 20 aa synthetic reference


def _row(**kw):
    base = {
        "gene": "KPC",
        "enzyme_variant": "KPC-t",
        "position": "",
        "wt_aa": "",
        "mut_aa": "",
        "source": "NCBI Pathogen Detection ReferenceGeneCatalog",
        "variant_type": "sub",
        "numbering": "KPC-2 precursor",
        "genotype_context": "",
    }
    base.update(kw)
    return pd.Series(base)


# ---------------------------------------------------------------------------
# anchor conversion
# ---------------------------------------------------------------------------


def test_ambler_anchor_conversion(s22):
    assert s22.to_seq_position(179, "Ambler") == 178  # 08 anchor
    assert s22.to_seq_position(103, "Ambler") == 102
    assert s22.to_seq_position(103, "KPC-2 precursor") == 103
    with pytest.raises(ValueError):
        s22.to_seq_position(1, "PDB")


# ---------------------------------------------------------------------------
# row normalization + WT assertion
# ---------------------------------------------------------------------------


def test_sub_wt_assert_pass_and_quarantine(s22):
    ok, bad = s22.normalize_row(_row(position=3, wt_aa="D", mut_aa="Y"), REF)
    assert bad is None and ok.kind == "sub" and ok.pos == 3 and ok.mut == "Y"

    ok, bad = s22.normalize_row(_row(position=3, wt_aa="W", mut_aa="Y"), REF)
    assert ok is None and bad["reason"] == "wt_assert_failed"
    assert "ref=D" in bad["detail"]


def test_ambler_sub_quarantines_on_wrong_residue(s22):
    # Ambler 5 == seq 4 == E under the -1 anchor; claiming F must fail
    ok, bad = s22.normalize_row(_row(position=5, wt_aa="F", mut_aa="K", numbering="Ambler"), REF)
    assert ok is None and bad["reason"] == "wt_assert_failed"


def test_del_and_ins_rows(s22):
    ok, bad = s22.normalize_row(_row(position=3, wt_aa="DE", variant_type="del"), REF)
    assert bad is None and ok.kind == "del" and ok.wt == "DE"

    ok, bad = s22.normalize_row(_row(position=4, mut_aa="GGG", variant_type="ins"), REF)
    assert bad is None and ok.kind == "ins" and ok.pos == 4

    ok, bad = s22.normalize_row(_row(position=99, mut_aa="G", variant_type="ins"), REF)
    assert ok is None and bad["reason"] == "anchor_out_of_range"


# ---------------------------------------------------------------------------
# sequence construction
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def s22_norm_factory(s22):
    def factory(kind, pos, wt="", mut=""):
        return s22.NormRow(kind, pos, wt, mut, "t", "KPC-2 precursor", str(pos), "")

    return factory


def test_build_single_and_combo_subs(s22, s22_norm_factory):
    single, conflict = s22.build_sequence(REF, [s22_norm_factory("sub", 3, "D", "Y")])
    assert conflict == "" and single == "AC" + "Y" + "EFGHIKLMNPQRSTVWY"

    rows = [
        s22_norm_factory("sub", 20, "Y", "A"),
        s22_norm_factory("sub", 1, "A", "M"),
        s22_norm_factory("sub", 1, "A", "M"),  # exact duplicate: applied once
    ]
    combo, conflict = s22.build_sequence(REF, rows)
    assert conflict == "" and combo == "MCDEFGHIKLMNPQRSTVWA"


def test_build_conflicts(s22, s22_norm_factory):
    rows = [s22_norm_factory("sub", 3, "D", "Y"), s22_norm_factory("sub", 3, "D", "W")]
    seq, conflict = s22.build_sequence(REF, rows)
    assert seq is None and conflict.startswith("sub_conflict@3")

    rows = [s22_norm_factory("sub", 3, "D", "Y"), s22_norm_factory("del", 2, "CD")]
    seq, conflict = s22.build_sequence(REF, rows)
    assert seq is None and conflict == "sub_inside_del@3"

    rows = [s22_norm_factory("del", 2, "CD"), s22_norm_factory("del", 3, "DE")]
    seq, conflict = s22.build_sequence(REF, rows)
    assert seq is None and conflict == "del_overlap@3"


def test_build_ins_del_combo(s22, s22_norm_factory):
    rows = [
        s22_norm_factory("sub", 3, "D", "Y"),
        s22_norm_factory("ins", 5, "", "KK"),
        s22_norm_factory("del", 7, "HI"),
    ]
    seq, conflict = s22.build_sequence(REF, rows)
    assert conflict == ""
    assert seq == "ACYEF" + "KK" + "G" + "KLMNPQRSTVWY"


# ---------------------------------------------------------------------------
# panel-level construction on a synthetic fixture
# ---------------------------------------------------------------------------


def _synthetic_panel():
    rows = [
        # NCBI combo allele (reference coords)
        _row(enzyme_variant="KPC-A", position=3, wt_aa="D", mut_aa="Y"),
        _row(enzyme_variant="KPC-A", position=9, wt_aa="K", mut_aa="R"),
        # NCBI indel-only allele: out of scope
        _row(enzyme_variant="KPC-B", position=4, mut_aa="GG", variant_type="ins"),
        # literature row for an NCBI allele: cross-check pass (Ambler 4 == seq 3)
        _row(
            enzyme_variant="KPC-A",
            position=4,
            wt_aa="D",
            mut_aa="Y",
            numbering="Ambler",
            source="Hobson 2022 AAC",
        ),
        # literature row that fails the anchor assertion
        _row(
            enzyme_variant="KPC-A",
            position=5,
            wt_aa="W",
            mut_aa="A",
            numbering="Ambler",
            source="Hobson 2022 AAC",
        ),
        # Ambler indel: never applied
        _row(
            enzyme_variant="KPC-A",
            position=6,
            mut_aa="TT",
            variant_type="ins",
            numbering="Ambler",
            source="Hobson 2022 AAC",
        ),
        # literature-only variant (not in NCBI); Ambler 4 == seq 3 == D
        _row(
            enzyme_variant="KPC-LIT",
            position=4,
            wt_aa="D",
            mut_aa="Y",
            numbering="Ambler",
            source="Karaiskos 2025 Antibiotics",
        ),
        # BLDB multi-allelic catalogue rows on one background -> independent singles
        _row(
            enzyme_variant="KPC-2",
            position=7,
            wt_aa="G",
            mut_aa="S",
            source="BLDB",
            numbering="Ambler",
            genotype_context="G175S",
        ),
        _row(
            enzyme_variant="KPC-2",
            position=7,
            wt_aa="G",
            mut_aa="A",
            source="BLDB",
            numbering="Ambler",
            genotype_context="G175A",
        ),
        # BLDB single that fails assertion -> quarantined construct
        _row(
            enzyme_variant="KPC-2",
            position=9,
            wt_aa="K",
            mut_aa="V",
            source="BLDB",
            numbering="Ambler",
            genotype_context="I9V",
        ),
    ]
    panel = pd.DataFrame(rows)
    panel["confidence"] = "high"
    panel["drug_context"] = ""
    panel["phenotype_evidence"] = ""
    panel["region"] = ""
    panel["source_ref"] = ""
    return panel[
        [
            "gene",
            "enzyme_variant",
            "position",
            "wt_aa",
            "mut_aa",
            "phenotype_evidence",
            "drug_context",
            "source",
            "confidence",
            "variant_type",
            "numbering",
            "region",
            "genotype_context",
            "source_ref",
        ]
    ]


def test_construct_variants_synthetic(s22):
    panel = _synthetic_panel()
    variants, quarantines, stats = s22.construct_variants(panel, REF)
    by_name = {v.name: v for v in variants}

    assert by_name["KPC-A"].status == "pending"
    assert by_name["KPC-A"].n_variants == 2  # cross-check rows are not applied
    assert by_name["KPC-A"].sequence == "ACYEFGHI" + "R" + "LMNPQRSTVWY"

    assert "KPC-B" not in by_name  # indel-only, out of scope
    assert stats["indel_only_excluded"] == 1

    lit = by_name["KPC-LIT"]
    assert lit.status == "pending" and lit.sequence == REF[:2] + "Y" + REF[3:]

    singles = {k: v for k, v in by_name.items() if k.startswith("KPC-2__")}
    assert set(singles) == {"KPC-2__G175S", "KPC-2__G175A", "KPC-2__I9V"}
    assert singles["KPC-2__I9V"].status == "quarantined"

    reasons = {q["reason"] for q in quarantines}
    assert "cross_check_wt_assert_failed" in reasons
    assert "ambler_indel_anchor_unreliable" in reasons
    assert "wt_assert_failed" in reasons


PANEL_COLUMNS = [
    "gene", "enzyme_variant", "position", "wt_aa", "mut_aa",
    "phenotype_evidence", "drug_context", "source", "confidence",
    "variant_type", "numbering", "region", "genotype_context", "source_ref",
]


def _panel_from(rows):
    panel = pd.DataFrame(rows)
    for col in PANEL_COLUMNS:
        if col not in panel.columns:
            panel[col] = ""
    return panel[PANEL_COLUMNS]


def test_ncbi_partial_row_quarantine_blocks_fake_protein(s22):
    """One quarantined NCBI row quarantines the construct whole (no partial protein)."""
    rows = [
        _row(enzyme_variant="KPC-N", position=3, wt_aa="D", mut_aa="Y"),
        _row(enzyme_variant="KPC-N", position=9, wt_aa="K", mut_aa="R"),
        _row(enzyme_variant="KPC-N", position=5, wt_aa="W", mut_aa="A"),  # WT assert fails
    ]
    variants, quarantines, _ = s22.construct_variants(_panel_from(rows), REF)
    by_name = {v.name: v for v in variants}
    bad = by_name["KPC-N"]
    assert bad.status == "quarantined"
    assert bad.sequence is None  # never folds a missing-mutation fake protein
    assert bad.reason.startswith("row_quarantined:")
    assert any(q["reason"] == "wt_assert_failed" for q in quarantines)


def test_construct_names_are_filename_safe(s22):
    """Both name fields pass _sanitize_name before becoming PDB filenames."""
    rows = [
        _row(enzyme_variant="KPC-N/B", position=3, wt_aa="D", mut_aa="Y"),
        _row(enzyme_variant="KPC-2", position=7, wt_aa="G", mut_aa="S",
             source="BLDB", numbering="Ambler", genotype_context="G175S (p.G175S)"),
    ]
    variants, _, _ = s22.construct_variants(_panel_from(rows), REF)
    names = {v.name for v in variants}
    assert "KPC-N_B" in names
    assert "KPC-2__G175S_p_G175S" in names
    assert all(re.fullmatch(r"[A-Za-z0-9_-]+", n) for n in names)


# ---------------------------------------------------------------------------
# real repo wiring (skipped only when the data files are absent)
# ---------------------------------------------------------------------------


@pytest.mark.skipif(not (PANEL.exists() and FASTA.exists()), reason="repo data absent")
def test_real_panel_anchor_and_known_alleles(s22):
    ref = s22.parse_reference_fasta(FASTA)
    assert len(ref) == 293
    panel = pd.read_csv(PANEL)
    variants, quarantines, stats = s22.construct_variants(panel, ref)
    by_name = {v.name: v for v in variants}

    wt = by_name["KPC-2"]
    assert wt.status == "pending" and wt.n_variants == 0 and wt.sequence == ref

    combo = by_name["KPC-110"]  # NCBI: G42R;D178Y;H272Y
    assert combo.n_variants == 3
    assert combo.sequence[41] == "R" and combo.sequence[177] == "Y" and combo.sequence[271] == "Y"

    karaiskos = by_name["KPC-2_KPC-3"]  # Ambler D179Y -> seq D178Y
    assert karaiskos.n_variants == 1
    assert karaiskos.sequence[177] == "Y" and karaiskos.sequence[:177] == ref[:177]

    assert stats["indel_only_excluded"] >= 60  # NCBI indel-only alleles skipped
    assert stats["quarantined_rows"] > 0
    q_reasons = {q["reason"] for q in quarantines}
    assert "ambler_indel_anchor_unreliable" in q_reasons
    assert any(r.startswith("cross_check_wt_assert_failed") for r in q_reasons)
