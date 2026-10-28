"""Synthetic CLI tests for experiments/dedup95_audit.py (subprocess only).

The producer is exercised through its CLI (subprocess) with tiny synthetic
MMseqs TSV / labels / variants / split-npz fixtures under tmp_path, so this
module has no importlib load sites (stays clear of test_ci_hygiene's rule-4
whitelist) and no REPO-rooted gitignored path expressions. Covered per the
audit contract: cross-side connected-component detection on allele_ids
(cluster_id is the component, not the raw representative), shared-genome
fractions and per-(species, drug) cell counts, unmapped-genome singletons
counted explicitly, the zero-shared verdict wording, fail-closed on member
conflict / labels-sha mismatch / invalid indices / empty TSV / missing
inputs / zero allele mapping coverage, and atomic publish that never
overwrites differing existing files.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "experiments" / "dedup95_audit.py"

LABELS = [
    ("G1", "Klebsiella pneumoniae", "cefotaxime"),
    ("G2", "Klebsiella pneumoniae", "cefotaxime"),
    ("G3", "Klebsiella pneumoniae", "cefotaxime"),
    ("G1", "Klebsiella pneumoniae", "ceftazidime"),
    ("G4", "Escherichia coli", "cefotaxime"),
]
# protein-allele rows (bla + AMR subtype); allele_id = gene_symbol minus "bla".
# G4 carries only a promoter symbol -> excluded by 17b rules -> unmapped.
VARIANTS = [
    ("G1", "blaTEM-1", "AMR"),
    ("G2", "blaKPC-2", "AMR"),
    ("G3", "blaCTX-M-15", "AMR"),
    ("G4", "blaTEMp_C32T", "AMR"),
    ("G1", "blaSHV_C-112A", "POINT"),  # POINT row: not a protein allele
]
# component {TEM-1,KPC-2,CTX-M-15} spans train (G1,G2) and test (G3);
# KPC-2 is both a member of TEM-1's cluster and the representative of
# CTX-M-15's -- only the connected component merges them. No G4 allele.
TSV_LEAKY = "TEM-1\tTEM-1\nTEM-1\tKPC-2\nKPC-2\tCTX-M-15\n"
# same data but train-only {TEM-1,KPC-2} and test-only {CTX-M-15}: no shared.
TSV_CLEAN = "TEM-1\tTEM-1\nTEM-1\tKPC-2\nCTX-M-15\tCTX-M-15\n"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _run(argv):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *[str(a) for a in argv]],
        capture_output=True, text=True, cwd=str(REPO))


def _write_inputs(root: Path, tsv_text: str = TSV_LEAKY, npz_labels_sha: str | None = None):
    labels = root / "labels.csv"
    labels.write_text(
        "genome_id,species,drug\n"
        + "".join(f"{g},{sp},{d}\n" for g, sp, d in LABELS))
    variants = root / "amrfinder_variants.csv"
    variants.write_text(
        "genome_id,gene_symbol,element_subtype\n"
        + "".join(f"{g},{sym},{sub}\n" for g, sym, sub in VARIANTS))
    tsv = root / "mmseqs95_cluster.tsv"
    tsv.write_text(tsv_text)
    labels_sha = npz_labels_sha if npz_labels_sha is not None else _sha256(labels)
    splits = root / "splits"
    splits.mkdir()
    np.savez(
        splits / "random.npz",
        train_idx=np.array([0, 1, 3], dtype=np.int64),
        test_idx=np.array([2, 4], dtype=np.int64),
        excluded_idx=np.array([], dtype=np.int64),
        labels_sha256=np.str_(labels_sha),
    )
    return labels, variants, tsv, splits


def _argv(root: Path, labels, variants, tsv, splits, out):
    return ["--cluster-tsv", tsv, "--labels", labels, "--variants", variants,
            "--splits-dir", splits, "--splits", "random", "--out-dir", out]


def test_cross_side_cluster_fractions_and_cell_counts(tmp_path):
    labels, variants, tsv, splits = _write_inputs(tmp_path)
    out = tmp_path / "out"
    res = _run(_argv(tmp_path, labels, variants, tsv, splits, out))
    assert res.returncode == 0, res.stderr
    summary = json.loads((out / "summary.json").read_text())
    m = summary["splits"]["random"]
    assert (m["n_train_rows"], m["n_test_rows"]) == (3, 2)
    assert (m["n_train_genomes"], m["n_test_genomes"]) == (2, 2)
    assert m["n_shared_clusters"] == 1 and m["leakage_found"] is True
    # shared component {TEM-1,KPC-2,CTX-M-15}: train G1+G2 (2/2), test G3 (1/2)
    assert m["n_train_genomes_in_shared_clusters"] == 2
    assert m["frac_train_genomes_in_shared_clusters"] == 1.0
    assert m["n_test_genomes_in_shared_clusters"] == 1
    assert m["frac_test_genomes_in_shared_clusters"] == 0.5
    assert m["max_shared_cluster_genomes"] == 3
    # G4: only a promoter symbol in variants -> explicit unmapped singleton
    assert m["n_unmapped_singleton_train_genomes"] == 0
    assert m["n_unmapped_singleton_test_genomes"] == 1
    assert summary["operational_guidance"]["verdict"] == "sensitivity_rerun_worth_considering"

    prov = summary["provenance"]
    assert prov["labels"]["sha256"] == _sha256(labels)
    assert prov["variants"]["sha256"] == _sha256(variants)
    assert prov["variants"]["n_rows"] == 5
    assert prov["variants"]["n_protein_allele_rows"] == 3  # promoter + POINT excluded
    assert prov["variants"]["n_unique_alleles"] == 3
    assert prov["cluster_tsv"]["sha256"] == _sha256(tsv)
    split_prov = prov["splits"]["random"]
    assert len(split_prov["arrays_sha256"]) == 64
    assert split_prov["labels_sha256_match"] is True

    mapping = summary["mapping"]
    assert mapping["n_tsv_alleles_mapped"] == 3
    assert mapping["n_covered_genomes"] == 3  # G1, G2, G3
    assert mapping["frac_covered_genomes"] == 0.75
    assert mapping["n_unmapped_label_genomes"] == 1

    # per-cluster: component id is the canonical min allele id, not the
    # raw representative of a sub-fragment; singleton G4 listed explicitly.
    cluster_lines = (out / "per_cluster.csv").read_text().strip().splitlines()
    header, body = cluster_lines[0], cluster_lines[1:]
    assert header.startswith("split,cluster_id,kind,")
    shared_rows = [r for r in body if ",connected_component," in r and ",True," in r]
    assert len(shared_rows) == 1
    shared = shared_rows[0].split(",")
    assert shared[0] == "random" and shared[1] == "CTX-M-15"
    assert shared[4] == "3"  # n_genomes
    assert shared[8] == "G1;G2" and shared[9] == "G3"
    singleton_rows = [r for r in body if ",unmapped_singleton," in r]
    assert len(singleton_rows) == 1 and "singleton:G4" in singleton_rows[0]

    # per-cell counts
    cell_lines = (out / "per_cell.csv").read_text().strip().splitlines()
    cells = {tuple(r.split(",")[:3]): r.split(",") for r in cell_lines[1:]}
    ctx = cells[("random", "Klebsiella pneumoniae", "cefotaxime")]
    assert (ctx[3], ctx[4], ctx[5]) == ("2", "2", "1.0")  # train: 2 genomes, both shared
    assert (ctx[6], ctx[7], ctx[8]) == ("1", "1", "1.0")  # test: G3 shared
    cza = cells[("random", "Klebsiella pneumoniae", "ceftazidime")]
    assert (cza[3], cza[4], cza[6], cza[7]) == ("1", "1", "0", "0")
    ec = cells[("random", "Escherichia coli", "cefotaxime")]
    assert (ec[3], ec[4], ec[6], ec[7]) == ("0", "0", "1", "0")


def test_no_cross_side_verdict(tmp_path):
    labels, variants, tsv, splits = _write_inputs(tmp_path, tsv_text=TSV_CLEAN)
    out = tmp_path / "out"
    res = _run(_argv(tmp_path, labels, variants, tsv, splits, out))
    assert res.returncode == 0, res.stderr
    summary = json.loads((out / "summary.json").read_text())
    m = summary["splits"]["random"]
    assert m["n_shared_clusters"] == 0 and m["leakage_found"] is False
    assert m["frac_train_genomes_in_shared_clusters"] == 0.0
    assert m["frac_test_genomes_in_shared_clusters"] == 0.0
    assert m["max_shared_cluster_genomes"] == 0
    guidance = summary["operational_guidance"]
    assert guidance["verdict"] == "no_cross_side_95pct_cluster_observed"
    assert guidance["any_split_has_shared_cluster"] is False
    assert "未发现95%簇跨侧" in guidance["note"]
    assert "不得夸大" in guidance["note"]
    body = (out / "per_cluster.csv").read_text().strip().splitlines()[1:]
    assert all(",True," not in r for r in body)


def test_member_conflict_fails_closed(tmp_path):
    labels, variants, _, splits = _write_inputs(tmp_path)
    tsv = tmp_path / "bad.tsv"
    tsv.write_text("TEM-1\tKPC-2\nTEM-1\tCTX-M-15\nKPC-2\tCTX-M-15\n")  # CTX-M-15 twice
    out = tmp_path / "out"
    res = _run(_argv(tmp_path, labels, variants, tsv, splits, out))
    assert res.returncode == 2
    assert "member in multiple clusters" in res.stderr
    assert not (out / "summary.json").exists()


def test_zero_mapping_coverage_fails_closed(tmp_path):
    # TSV uses allele ids that never appear among the variants protein
    # alleles (the gene_inventory sequence_id space) -> zero coverage.
    labels, variants, _, splits = _write_inputs(
        tmp_path, tsv_text="seqA\tseqA\nseqA\tseqB\n")
    out = tmp_path / "out"
    res = _run(_argv(tmp_path, labels, variants, tmp_path / "mmseqs95_cluster.tsv", splits, out))
    assert res.returncode == 2
    assert "zero mapping coverage" in res.stderr
    assert not (out / "summary.json").exists()


def test_labels_sha_mismatch_fails_closed(tmp_path):
    labels, variants, tsv, splits = _write_inputs(tmp_path, npz_labels_sha="0" * 64)
    out = tmp_path / "out"
    res = _run(_argv(tmp_path, labels, variants, tsv, splits, out))
    assert res.returncode == 2
    assert "labels_sha256" in res.stderr
    assert not (out / "summary.json").exists()


def test_invalid_index_fails_closed(tmp_path):
    labels, variants, tsv, splits = _write_inputs(tmp_path)
    np.savez(
        splits / "random.npz",
        train_idx=np.array([0, 1, 99], dtype=np.int64),  # out of range
        test_idx=np.array([2, 4], dtype=np.int64),
        excluded_idx=np.array([], dtype=np.int64),
        labels_sha256=np.str_(_sha256(labels)),
    )
    out = tmp_path / "out"
    res = _run(_argv(tmp_path, labels, variants, tsv, splits, out))
    assert res.returncode == 2
    assert "out of range" in res.stderr
    assert not (out / "summary.json").exists()


def test_empty_tsv_and_missing_inputs_fail_closed(tmp_path):
    labels, variants, _, splits = _write_inputs(tmp_path)
    empty = tmp_path / "empty.tsv"
    empty.write_text("# only a comment\n\n")
    out = tmp_path / "out"
    res = _run(_argv(tmp_path, labels, variants, empty, splits, out))
    assert res.returncode == 2
    assert "empty cluster TSV" in res.stderr
    missing = tmp_path / "nope.tsv"
    res = _run(_argv(tmp_path, labels, variants, missing, splits, out))
    assert res.returncode == 2
    assert "missing required input" in res.stderr
    res = _run(_argv(tmp_path, tmp_path / "nope.csv", variants, empty, splits, out))
    assert res.returncode == 2
    res = _run(_argv(tmp_path, labels, tmp_path / "nope_variants.csv", empty, splits, out))
    assert res.returncode == 2
    assert "variants" in res.stderr
    assert not (out / "summary.json").exists()


def test_atomic_publish_refuses_differing_overwrite(tmp_path):
    labels, variants, tsv, splits = _write_inputs(tmp_path)
    out = tmp_path / "out"
    res = _run(_argv(tmp_path, labels, variants, tsv, splits, out))
    assert res.returncode == 0, res.stderr
    first = (out / "summary.json").read_bytes()

    # changed TSV -> different outputs: refuse, leave existing bytes untouched
    tsv2 = tmp_path / "mmseqs95_cluster_v2.tsv"
    tsv2.write_text(TSV_CLEAN)
    res = _run(_argv(tmp_path, labels, variants, tsv2, splits, out))
    assert res.returncode == 2
    assert "refusing to overwrite" in res.stderr
    assert (out / "summary.json").read_bytes() == first
    assert not list(out.glob("*.tmp"))

    # identical inputs: idempotent re-run, still no temp litter
    res = _run(_argv(tmp_path, labels, variants, tsv, splits, out))
    assert res.returncode == 0, res.stderr
    assert (out / "summary.json").read_bytes() == first
    assert not list(out.glob("*.tmp"))
