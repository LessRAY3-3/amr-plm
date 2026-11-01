"""Subprocess CLI tests for scripts/zs_08_alt_allele_scores.py (research D2).

Subprocess mode keeps this module free of importlib load sites, so
test_ci_hygiene's SCRIPTS_UNDER_TEST whitelist stays untouched (AGENTS rule 4:
producers run via subprocess CLI). Synthetic inputs only — no REPO-rooted
gitignored artifact is touched, so the suite is green on a fresh CI checkout.

Covers: help/argument validation, the pure-logic self-check (global NN,
per-family consensus with length/tie rules, z-scoring, OOF ensemble weights,
scheme ref choices), the refs subcommand end-to-end (plan columns, NN/consensus
values, sha256 sidecars, consensus fasta), refs/marginal/demb fail-closed
preconditions (abort before any model load), and the manifest scanner.
"""
from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path

import pytest

pd = pytest.importorskip("pandas")
pytest.importorskip("numpy")
pytest.importorskip("sklearn")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "zs_08_alt_allele_scores.py"

FASTA = {
    "A-1": "ACDE", "A-2": "ACDF", "A-3": "WCDE",
    "B-1": "ACDEGG", "B-2": "ACDEGA",
}
JOBS_ROWS = [
    {"allele": "A-1", "gene_family": "A", "wt_allele": "A-1",
     "wt_rule": "annotated_bldb_wt", "wt_identity": "1.0",
     "ref_allele": "A-1", "ref_rule": "is_wt", "ref_identity": "1.0",
     "n_mut": "0", "n_indel": "0", "subs": "[]", "status": "ok"},
    {"allele": "A-2", "gene_family": "A", "wt_allele": "A-1",
     "wt_rule": "annotated_bldb_wt", "wt_identity": "0.75",
     "ref_allele": "A-1", "ref_rule": "numbered_wt_-1", "ref_identity": "0.75",
     "n_mut": "1", "n_indel": "0",
     "subs": '[{"ref_pos":4,"mut_pos":4,"wt":"E","mut":"F"}]', "status": "ok"},
    {"allele": "B-2", "gene_family": "B", "wt_allele": "B-1",
     "wt_rule": "annotated_bldb_wt", "wt_identity": "0.83",
     "ref_allele": "B-1", "ref_rule": "is_wt", "ref_identity": "0.83",
     "n_mut": "1", "n_indel": "0",
     "subs": '[{"ref_pos":6,"mut_pos":6,"wt":"G","mut":"A"}]', "status": "ok"},
]


def _run(argv):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *[str(a) for a in argv]],
        capture_output=True, text=True, cwd=str(REPO))


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _sidecar(path: Path) -> None:
    path.with_suffix(path.suffix + ".sha256").write_text(
        f"{_sha256(path)}  {path.name}\n")


def _world(tmp_path: Path) -> dict:
    fasta = tmp_path / "allele_seqs.fa"
    fasta.write_text(
        "".join(f">{k}\n{v}\n" for k, v in sorted(FASTA.items())))
    jobs = tmp_path / "allele_dllr_jobs.csv"
    pd.DataFrame(JOBS_ROWS).to_csv(jobs, index=False)
    _sidecar(jobs)
    needed = tmp_path / "needed_alleles.csv"
    pd.DataFrame([JOBS_ROWS[0], JOBS_ROWS[1]]).to_csv(needed, index=False)
    _sidecar(needed)
    return {"fasta": fasta, "jobs": jobs, "needed": needed}


def test_help_and_argument_validation():
    rc = _run(["--help"])
    assert rc.returncode == 0, rc.stderr
    for sub in ("refs", "marginal", "embed2", "demb", "ensemble",
                "manifest", "self-check"):
        assert sub in rc.stdout
    rc = _run(["marginal", "--model", "esmc-3b"])
    assert rc.returncode != 0
    assert "invalid choice" in rc.stderr


def test_self_check_cli():
    rc = _run(["self-check"])
    assert rc.returncode == 0, rc.stderr
    assert "SELF-CHECK OK" in rc.stdout


def test_refs_end_to_end(tmp_path):
    world = _world(tmp_path)
    out = tmp_path / "ref_plan.csv"
    cons = tmp_path / "consensus.fa"
    rc = _run([
        "refs", "--needed", world["needed"], "--jobs", world["jobs"],
        "--fasta", world["fasta"], "--out", out, "--cons-fasta", cons,
        "--min-gnn-identity", "0.7",
    ])
    assert rc.returncode == 0, rc.stderr
    plan = pd.read_csv(out, dtype=str, keep_default_na=False)
    assert set(plan.allele) == {"A-1", "A-2"}
    row1 = plan.set_index("allele").loc["A-1"]
    # A-1's nearest same-length partner is A-2 (identity 0.75)
    assert row1["gnn_allele"] == "A-2"
    assert row1["gnn_fallback"] == "0"
    # family-A consensus over {A-1, A-2, A-3} (majority length 4) = ACDE
    assert row1["cons_fallback"] == "0"
    assert row1["consensus_length"] == "4"
    assert out.with_suffix(out.suffix + ".sha256").is_file()
    assert cons.with_suffix(".fa.sha256").is_file()
    # consensus fasta has one record per plan family with the family consensus
    cons_text = cons.read_text()
    assert ">CONS-A" in cons_text and "ACDE" in cons_text
    prov = out.with_suffix(".provenance.json")
    assert prov.is_file()
    assert "machine" in prov.read_text()


def test_refs_default_identity_floor_flags_low_identity_gnn(tmp_path):
    world = _world(tmp_path)
    out = tmp_path / "ref_plan.csv"
    rc = _run([
        "refs", "--needed", world["needed"], "--jobs", world["jobs"],
        "--fasta", world["fasta"], "--out", out,
        "--cons-fasta", tmp_path / "cons.fa",
    ])
    assert rc.returncode == 0, rc.stderr
    plan = pd.read_csv(out, dtype=str, keep_default_na=False)
    row1 = plan.set_index("allele").loc["A-1"]
    # A-2 (0.75 identity) is below the default 0.90 bar: kept for reference,
    # flagged as fallback so scoring uses the jobs reference instead
    assert row1["gnn_allele"] == "A-2"
    assert row1["gnn_fallback"] == "1"
    assert float(row1["gnn_identity"]) == 0.75
    assert row1["gnn_min_identity"] == "0.9"


def test_refs_fail_closed_when_allele_missing_from_fasta(tmp_path):
    world = _world(tmp_path)
    # Z-9 is in jobs + needed but absent from the fasta
    jobs = pd.read_csv(world["jobs"], dtype=str, keep_default_na=False)
    extra = dict(JOBS_ROWS[0])
    extra["allele"] = "Z-9"
    extra["gene_family"] = "Z"
    pd.concat([jobs, pd.DataFrame([extra])], ignore_index=True).to_csv(
        world["jobs"], index=False)
    _sidecar(world["jobs"])
    needed = tmp_path / "needed_bad.csv"
    bad = dict(extra)
    pd.DataFrame([bad]).to_csv(needed, index=False)
    _sidecar(needed)
    rc = _run([
        "refs", "--needed", needed, "--jobs", world["jobs"],
        "--fasta", world["fasta"], "--out", tmp_path / "plan.csv",
        "--cons-fasta", tmp_path / "cons.fa",
    ])
    assert rc.returncode != 0
    assert "absent from fasta" in (rc.stderr + rc.stdout)


def test_marginal_fails_closed_before_model_load(tmp_path):
    rc = _run([
        "marginal", "--model", "esmc-6b",
        "--needed", tmp_path / "missing_needed.csv",
        "--jobs", tmp_path / "missing_jobs.csv",
        "--ref-plan", tmp_path / "missing_plan.csv",
        "--fasta", tmp_path / "missing.fa",
    ])
    assert rc.returncode != 0
    assert "table missing" in (rc.stderr + rc.stdout)


def test_demb_fails_closed_on_missing_embeddings(tmp_path):
    rc = _run([
        "demb", "--embeddings", tmp_path / "no_embeddings.npz", "--tag", "x",
    ])
    assert rc.returncode != 0
    assert "embeddings missing" in (rc.stderr + rc.stdout)


def test_manifest_scans_scores_dir_and_extras(tmp_path):
    scores = tmp_path / "scores"
    scores.mkdir()
    indep = scores / "allele_score_indep_esmc-600m.csv"
    pd.DataFrame([{"allele": "A-1", "gene_family": "A", "dllr": 0.1}]).to_csv(
        indep, index=False)
    _sidecar(indep)
    demb = scores / "allele_score_demb_esmc600m__ampicillin.csv"
    pd.DataFrame([{"allele": "A-1", "gene_family": "A", "dllr": -0.2,
                   "drug": "ampicillin"}]).to_csv(demb, index=False)
    _sidecar(demb)
    extra = tmp_path / "allele_dllr_esmc-6b.csv"
    pd.DataFrame([{"allele": "A-1", "gene_family": "A", "dllr": 0.3}]).to_csv(
        extra, index=False)
    _sidecar(extra)
    out = tmp_path / "manifest.csv"
    rc = _run([
        "manifest", "--scores-dir", scores,
        "--extra", f"joint_esmc-6b={extra}",
        "--out", out,
    ])
    assert rc.returncode == 0, rc.stderr
    frame = pd.read_csv(out)
    assert set(frame.scheme) == {"indep", "demb", "joint"}
    assert set(frame.name) >= {"indep_esmc-600m", "demb_esmc600m",
                               "joint_esmc-6b"}


def test_manifest_rejects_non_joint_extra(tmp_path):
    scores = tmp_path / "scores"
    scores.mkdir()
    indep = scores / "allele_score_indep_esmc-600m.csv"
    pd.DataFrame([{"allele": "A-1", "dllr": 0.1}]).to_csv(indep, index=False)
    _sidecar(indep)
    other = tmp_path / "table.csv"
    pd.DataFrame([{"allele": "A-1", "dllr": 0.2}]).to_csv(other, index=False)
    _sidecar(other)
    rc = _run([
        "manifest", "--scores-dir", scores, "--extra", f"weird={other}",
        "--out", tmp_path / "manifest.csv",
    ])
    assert rc.returncode != 0
    assert "must start with joint_" in (rc.stderr + rc.stdout)


def test_allele_id_and_slug_via_subprocess():
    code = (
        "import sys; sys.path.insert(0, 'scripts');"
        "import zs_08_alt_allele_scores as m;"
        "assert m.allele_id('blaTEM-1') == 'TEM-1';"
        "assert m.allele_id('bla') is None;"
        "assert m.allele_id('p_promoter') is None;"
        "assert m.drug_slug('piperacillin/tazobactam')"
        " == 'piperacillin-tazobactam';"
        "print('ids OK')"
    )
    rc = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, cwd=str(REPO))
    assert rc.returncode == 0, rc.stderr
    assert "ids OK" in rc.stdout
