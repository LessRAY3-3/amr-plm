"""Subprocess CLI tests for scripts/zs_06_rescue_allele_scores.py (research D).

Subprocess mode keeps this module free of importlib load sites, so
test_ci_hygiene's SCRIPTS_UNDER_TEST whitelist stays untouched (AGENTS rule 4:
Batch-F style producers run via subprocess CLI). The synthetic world (labels +
inventory + frozen family split + allele jobs table) is built entirely under
tmp_path; no REPO-rooted gitignored artifact is touched.

Covers: help/argument validation, the fail-closed needed-allele derivation
(missing jobs entry aborts), the positive derivation with sha256 sidecar,
fail-closed score preconditions (missing needed table aborts before any model
load), the coverage inventory CLI, and the fusion_02 allele_id mapping.
"""
from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pd = pytest.importorskip("pandas")
pytest.importorskip("sklearn")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "zs_06_rescue_allele_scores.py"
SPLIT_SCRIPT = REPO / "scripts" / "15_make_splits.py"

N_GENOMES = 40
DRUGS = ["ampicillin", "cefotaxime"]
SPECIES = "Escherichia coli"


def _run(argv):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *[str(a) for a in argv]],
        capture_output=True, text=True, cwd=str(REPO))


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _world(tmp_path: Path) -> dict:
    rows = []
    inv_rows = []
    for i in range(N_GENOMES):
        genome = f"G{i:03d}"
        families = "TEM" if i < N_GENOMES // 2 else "CTX-M"
        allele = "blaTEM-1" if families == "TEM" else "blaCTX-M-15"
        for d, drug in enumerate(DRUGS):
            rows.append({
                "genome_id": genome, "species": SPECIES, "families": families,
                "collection_year": "2015", "holdout_reason": "", "drug": drug,
                "sir": "R" if (i + d) % 2 == 0 else "S",
            })
        inv_rows.append({
            "genome_id": genome, "call_kind": "bla_protein",
            "gene_symbol": allele, "feature_eligible": "True",
        })
    labels = tmp_path / "labels_genome_drug.csv"
    pd.DataFrame(rows).to_csv(labels, index=False)

    splits = tmp_path / "splits"
    rc = subprocess.run(
        [sys.executable, str(SPLIT_SCRIPT), "--labels", str(labels),
         "--out-dir", str(splits), "--splits", "family"],
        capture_output=True, text=True, cwd=str(REPO))
    assert rc.returncode == 0, rc.stderr

    inventory = tmp_path / "gene_inventory.csv"
    pd.DataFrame(inv_rows).to_csv(inventory, index=False)

    jobs = tmp_path / "allele_dllr_jobs.csv"
    job_rows = [
        {"allele": "TEM-1", "gene_family": "TEM", "wt_allele": "TEM-1",
         "wt_rule": "annotated_bldb_wt", "wt_identity": "1.0",
         "ref_allele": "TEM-1", "ref_rule": "is_wt", "ref_identity": "1.0",
         "n_mut": "0", "n_indel": "0", "subs": "[]", "status": "ok"},
        {"allele": "TEM-2", "gene_family": "TEM", "wt_allele": "TEM-1",
         "wt_rule": "annotated_bldb_wt", "wt_identity": "0.99",
         "ref_allele": "TEM-1", "ref_rule": "numbered_wt_-1",
         "ref_identity": "0.99", "n_mut": "1", "n_indel": "0",
         "subs": '[{"ref_pos":238,"mut_pos":238,"wt":"V","mut":"A"}]',
         "status": "ok"},
        {"allele": "CTX-M-15", "gene_family": "CTX-M", "wt_allele": "CTX-M-9",
         "wt_rule": "annotated_bldb_wt", "wt_identity": "0.85",
         "ref_allele": "CTX-M-15", "ref_rule": "family_nearest_fallback",
         "ref_identity": "1.0", "n_mut": "0", "n_indel": "0", "subs": "[]",
         "status": "ok"},
    ]
    pd.DataFrame(job_rows).to_csv(jobs, index=False)
    jobs.with_suffix(".sha256").write_text(f"{_sha256(jobs)}  {jobs.name}\n")

    return {"labels": labels, "splits": splits, "inventory": inventory,
            "jobs": jobs, "needed": tmp_path / "needed_alleles.csv"}


def _needed_argv(world, out: Path | None = None) -> list[str]:
    argv = [
        "needed",
        "--labels", world["labels"],
        "--splits-dir", world["splits"],
        "--inventory", world["inventory"],
        "--jobs", world["jobs"],
        "--out", world["needed"] if out is None else out,
    ]
    return argv


def test_help_and_argument_validation():
    rc = _run(["--help"])
    assert rc.returncode == 0, rc.stderr
    assert "needed" in rc.stdout and "score" in rc.stdout
    rc = _run(["score", "--model", "esmc-600m"])
    assert rc.returncode != 0
    assert "invalid choice" in rc.stderr


def test_needed_fail_closed_when_jobs_incomplete(tmp_path):
    world = _world(tmp_path)
    # drop CTX-M-15 from the jobs table (and refresh the sidecar)
    jobs = pd.read_csv(world["jobs"], dtype=str, keep_default_na=False)
    jobs[jobs.allele != "CTX-M-15"].to_csv(world["jobs"], index=False)
    world["jobs"].with_suffix(".sha256").write_text(
        f"{_sha256(world['jobs'])}  {world['jobs'].name}\n")
    rc = _run(_needed_argv(world))
    assert rc.returncode != 0
    assert "absent from" in (rc.stderr + rc.stdout)


def test_needed_end_to_end_with_sidecar(tmp_path):
    world = _world(tmp_path)
    rc = _run(_needed_argv(world))
    assert rc.returncode == 0, rc.stderr
    needed = pd.read_csv(world["needed"], dtype=str, keep_default_na=False)
    assert set(needed.allele) == {"TEM-1", "CTX-M-15"}
    sidecar = world["needed"].with_suffix(".sha256")
    assert sidecar.is_file()
    assert sidecar.read_text().split()[0] == _sha256(world["needed"])


def test_score_fails_closed_before_loading_model(tmp_path):
    rc = _run([
        "score", "--model", "esmc-6b",
        "--needed", tmp_path / "does_not_exist.csv",
        "--jobs", tmp_path / "no_jobs.csv",
        "--fasta", tmp_path / "no.fa",
    ])
    assert rc.returncode != 0
    assert "needed-allele table missing" in (rc.stderr + rc.stdout)


def test_coverage_cli_writes_table(tmp_path):
    world = _world(tmp_path)
    rc = _run(_needed_argv(world))
    assert rc.returncode == 0, rc.stderr
    out = tmp_path / "coverage.csv"
    rc = _run(["coverage", "--needed", world["needed"], "--out", out])
    assert rc.returncode == 0, rc.stderr
    frame = pd.read_csv(out)
    assert set(frame.columns) >= {
        "product", "model", "scope", "n_rows", "needed_covered", "needed_total"}
    assert len(frame) >= 8
    assert (frame.needed_total == 2).all()


def test_allele_id_mapping_via_cli_subprocess():
    code = (
        "import sys; sys.path.insert(0, 'scripts');"
        "import zs_06_rescue_allele_scores as m;"
        "assert m.allele_id('blaTEM-1') == 'TEM-1';"
        "assert m.allele_id('blaCTX-M-15') == 'CTX-M-15';"
        "assert m.allele_id('bla') is None;"
        "assert m.allele_id('p_promoter') is None;"
        "assert m.allele_id('gyrA_D87N') is None;"
        "assert m.allele_id('') is None;"
        "print('allele_id OK')"
    )
    rc = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, cwd=str(REPO))
    assert rc.returncode == 0, rc.stderr
    assert "allele_id OK" in rc.stdout
