"""Synthetic-fixture tests for scripts/08_ambler_map.py (bla allele -> AA labels).

Covers: allele extraction exclusions (promoter p_ / point-mutation / digit-less
generic symbols), family parsing, the Bio.Align diff engine (0 / 1 / multi
substitution + indels), label building with a cache-only FastaStore including
the unmapped path, and an end-to-end CLI run on tmp files (no network).

No conftest changes: the module name starts with a digit, so it is loaded via
importlib from the repo path (same idiom as test_stage4_prep.py).
"""

from __future__ import annotations

import csv
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "08_ambler_map.py"


def _load_module():
    pytest.importorskip("Bio")
    pytest.importorskip("requests")  # script imports requests at module level
    spec = importlib.util.spec_from_file_location("ambler_map_08", SCRIPT)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


am = _load_module()

REF = "MKTAYIAKQRQISFVKSHFSRQDILDLWTEYNNVRAQILLPA"  # 42-aa fake KPC-2-like ref


def _write_fasta(path: Path, seq: str, name: str = "fake") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [seq[i:i + 70] for i in range(0, len(seq), 70)]
    path.write_text(f">fake|{name}| test\n" + "\n".join(lines) + "\n", encoding="utf-8")


def _write_variants_csv(path: Path, symbols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=["genome_id", "gene_symbol", "allele_name", "point_mutation"]
        )
        writer.writeheader()
        for i, symbol in enumerate(symbols):
            writer.writerow({
                "genome_id": f"g{i}", "gene_symbol": symbol,
                "allele_name": "test", "point_mutation": "0",
            })


def _seed_cache(cache_dir: Path, alleles: dict[str, str]) -> None:
    for name, seq in alleles.items():
        _write_fasta(cache_dir / f"{name}-prot.fasta", seq, name)


def test_extract_alleles_exclusions(tmp_path: Path) -> None:
    csv_path = tmp_path / "variants.csv"
    _write_variants_csv(csv_path, [
        "blaCTX-M-15", "blaTEMp_C32T", "blaSHV_C-112A", "blaTEM", "bla", "blaKPC-2",
    ])
    alleles, stats = am.extract_bla_alleles(csv_path)
    assert alleles == ["CTX-M-15", "KPC-2"]
    assert stats["excluded_promoter_or_point"] == ["blaSHV_C-112A", "blaTEMp_C32T"]
    assert stats["excluded_non_allele_no_digit"] == ["bla", "blaTEM"]
    assert stats["protein_alleles_considered"] == 2


def test_family_of() -> None:
    assert am.family_of("CTX-M-15") == "CTX-M"
    assert am.family_of("TEM-1B") == "TEM"
    assert am.family_of("KPC-132") == "KPC"
    assert am.family_of("OXY-2-11") == "OXY"
    assert am.family_of("OKP-B-116") == "OKP-B"
    assert am.family_of("NDM-16b") == "NDM"


def test_diff_sequences_zero_one_multi() -> None:
    assert am.diff_sequences(REF, REF) == []
    one = am.diff_sequences(REF, REF[:9] + "G" + REF[10:])
    assert am.variant_string(one) == "R10G"
    multi_seq = REF[:1] + "R" + REF[2:19] + "T" + REF[20:39] + "V" + REF[40:]
    multi = am.diff_sequences(REF, multi_seq)
    assert am.variant_string(multi) == "K2R;S20T;L40V"
    assert all(v["ambler_position"] is None for v in multi)


def test_diff_sequences_indels() -> None:
    ins = am.diff_sequences(REF, REF[:20] + "GG" + REF[20:])
    assert am.format_variant(ins[0]) == "insGG@after20"
    dele = am.diff_sequences(REF, REF[:5] + REF[8:])
    assert am.format_variant(dele[0]) == "del_IAK@6"


def test_build_labels_mapped_and_unmapped(tmp_path: Path) -> None:
    cache = tmp_path / "cache"
    _seed_cache(cache, {
        "A-KPC-2": REF,
        "A-KPC-900": REF,  # 0 variants
        "A-KPC-901": REF[:9] + "G" + REF[10:],  # 1 variant
        "A-KPC-902": REF[:1] + "R" + REF[2:19] + "T" + REF[20:],  # 2 variants
        # KPC-903 intentionally absent -> unmapped
    })
    store = am.FastaStore(cache, delay=0.0, fetcher=None)
    refs = {"KPC": {"reference_allele": "KPC-2", "reference_seq": REF,
                    "reference_source": "bldb_seq_prot"}}
    rows, stats = am.build_labels(
        ["KPC-2", "KPC-900", "KPC-901", "KPC-902", "KPC-903", "CMY-2"],
        store, refs, {},
    )
    by_allele = {r["allele"]: r for r in rows}
    assert sorted(by_allele) == ["KPC-2", "KPC-900", "KPC-901", "KPC-902"]
    assert by_allele["KPC-900"]["variant_string"] == ""
    assert by_allele["KPC-900"]["n_variants"] == 0
    assert by_allele["KPC-901"]["variant_string"] == "R10G"
    assert by_allele["KPC-902"]["variant_string"] == "K2R;S20T"
    assert by_allele["KPC-902"]["seq_length"] == len(REF)
    assert by_allele["KPC-902"]["source"] == "bldb_seq_prot"
    variants = json.loads(by_allele["KPC-902"]["variants_json"])
    assert variants[0]["ambler_position"] is None
    assert stats["mapped"] == 4
    assert stats["unmapped_by_reason"]["sequence_not_found"] == 1
    assert stats["unmapped_by_reason"]["family_out_of_scope"] == 1
    assert stats["unmapped_alleles"]["sequence_not_found"] == ["KPC-903"]
    assert stats["unmapped_alleles"]["family_out_of_scope"] == ["CMY-2"]
    assert stats["n_variants_distribution"] == {"0": 2, "1": 1, "2": 1}


def test_cli_end_to_end(tmp_path: Path) -> None:
    variants = tmp_path / "variants.csv"
    _write_variants_csv(variants, ["blaKPC-2", "blaKPC-900", "blaKPC-901", "blaKPC-903",
                                   "blaTEMp_C32T", "blaOXA-200", "blaCMY-2"])
    cache = tmp_path / "cache"
    _seed_cache(cache, {
        "A-KPC-2": REF,
        "A-KPC-900": REF,
        "A-KPC-901": REF[:9] + "G" + REF[10:],
    })
    out_csv = tmp_path / "labels.csv"
    out_stats = tmp_path / "labels.stats.json"
    proc = subprocess.run(
        [
            sys.executable, str(SCRIPT),
            "--variants", str(variants),
            "--cache-dir", str(cache),
            "--out-csv", str(out_csv),
            "--out-stats", str(out_stats),
            "--panel", str(tmp_path / "no_panel.csv"),
            "--kpc-fasta", str(tmp_path / "no_kpc.fasta"),
            "--offline",
        ],
        capture_output=True, text=True, timeout=120,
    )
    assert proc.returncode == 0, proc.stderr
    with out_csv.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert [r["allele"] for r in rows] == ["KPC-2", "KPC-900", "KPC-901"]
    assert rows[2]["variant_string"] == "R10G"
    stats = json.loads(out_stats.read_text(encoding="utf-8"))
    assert stats["mapped"] == 3
    assert stats["unmapped_by_reason"]["sequence_not_found"] == 1
    assert stats["unmapped_by_reason"]["reference_unavailable"] == 1
    assert stats["unmapped_by_reason"]["family_out_of_scope"] == 1
    assert stats["unmapped_alleles"]["sequence_not_found"] == ["KPC-903"]
    assert stats["unmapped_alleles"]["reference_unavailable"] == ["OXA-200"]
    assert stats["unmapped_alleles"]["family_out_of_scope"] == ["CMY-2"]
    assert stats["ambler_mapping"]["status"] == "unavailable_offline"
    assert stats["kpc_d179y_check"]["panel"]["status"] == "skipped_missing_panel"
    # ref KPC-2 position 179 does not exist on the 42-aa fake; guard must not crash
    assert stats["kpc_d179y_check"]["sequential_ref_aa_pos179"] is None
    help_proc = subprocess.run(
        [sys.executable, str(SCRIPT), "--help"], capture_output=True, text=True, timeout=60
    )
    assert help_proc.returncode == 0
