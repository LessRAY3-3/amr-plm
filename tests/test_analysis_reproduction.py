"""Synthetic-data tests for the Batch F rebuild producers (CLI-level).

Covers, per the Batch F contract:
* the 21-cell cross-split merge (pairing, denominators, finite values, schema),
* the LOG-defined Spearman correlations (values and subset selection),
* the 8-seed flip-stability judgment (delta_ci_lo > 0) and its counts,
* fail-closed behaviour on missing/invalid inputs (never exit 0, nothing written),
* atomic output writes and the refusal to overwrite results/ artifacts.

The producers are exercised through their CLI (subprocess) with tiny synthetic
inputs under tmp_path, so this module has no importlib load sites (stays clear
of test_ci_hygiene's rule-4 whitelist) and no REPO-rooted gitignored path
expressions. Real results/ artifacts are only touched through the scripts'
own default paths; when they are absent the CLI reports the missing inputs and
the tests skip (AGENTS rule 6 outcome: a fresh CI checkout skips, it does not
error; inventory entry: tests/test_ci_hygiene.py RULE6_ARTIFACT_LOADS).
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("scipy")

REPO = Path(__file__).resolve().parents[1]
CROSS = REPO / "experiments" / "rebuild_cross_split_unified.py"
SEED = REPO / "experiments" / "rebuild_seed_stability.py"

LABELS_SHA = "1" * 64
FAMILY_DRUGS = ["d%02d" % i for i in range(8)]  # 8 family OK cells
TIME_CELLS = [("Escherichia coli", "t%02d" % i) for i in range(4)] + [
    ("Klebsiella pneumoniae", "t%02d" % i) for i in range(4, 13)]  # 13 time OK cells


def _run(script: Path, argv):
    return subprocess.run(
        [sys.executable, str(script), *[str(a) for a in argv]],
        capture_output=True, text=True, cwd=str(REPO))


def _paired_delta_csv(path: Path, split: str, cells, models=("logreg", "rf", "xgb")):
    """cells: list of (species, drug, auroc_presence, delta_auroc)."""
    cols = ["split", "species", "drug", "n_train", "n_test", "labels_sha256",
            "model", "auroc_presence", "delta_auroc", "delta_ci_lo", "delta_ci_hi",
            "n_missing_embedding", "status"]
    lines = [",".join(cols)]
    for species, drug, ap, d in cells:
        for model in models:
            lines.append(",".join([
                split, species, drug, "10", "5", LABELS_SHA, model,
                repr(ap), repr(d), repr(d - 0.1), repr(d + 0.1), "0", "OK"]))
    path.write_text("\n".join(lines) + "\n")


def _oov_csv(path: Path, cells):
    """cells: list of (species, drug, mean_genome_oov_frac, frac_any_oov)."""
    lines = ["species,drug,mean_genome_oov_frac,frac_any_oov"]
    for species, drug, mean_oov, frac_any in cells:
        lines.append(",".join([species, drug, repr(mean_oov), repr(frac_any)]))
    path.write_text("\n".join(lines) + "\n")


def _sidecar(path: Path, seeds: str):
    path.write_text(json.dumps({
        "labels_sha256": LABELS_SHA,
        "features_sha256": "2" * 64,
        "n_boot": 10000,
        "seeds": seeds,
    }))


def _family_cells():
    return [("Escherichia coli", d, 0.1 + 0.05 * i, 0.2 - 0.03 * i)
            for i, d in enumerate(FAMILY_DRUGS)]


def _time_cells():
    return [(sp, d, 0.9 + 0.005 * i, -0.01 * i) for i, (sp, d) in enumerate(TIME_CELLS)]


def _oov_cells():
    return [("Escherichia coli", d, 0.1 + 0.02 * i, 1.0)
            for i, d in enumerate(FAMILY_DRUGS)]


def _write_cross_inputs(tmp_path: Path, family=None, time=None, oov=None):
    family = family if family is not None else _family_cells()
    time = time if time is not None else _time_cells()
    oov = oov if oov is not None else _oov_cells()
    fam_csv, time_csv, oov_csv = (tmp_path / n for n in ("family.csv", "time.csv", "oov.csv"))
    _paired_delta_csv(fam_csv, "family", family)
    _paired_delta_csv(time_csv, "time", time)
    _oov_csv(oov_csv, oov)
    fam_prov, time_prov = tmp_path / "family.json", tmp_path / "time.json"
    _sidecar(fam_prov, "42,43,44")
    _sidecar(time_prov, "42,43,44")
    return fam_csv, time_csv, oov_csv, fam_prov, time_prov


def _cross_argv(tmp_path: Path, out_name="unified.csv", family=None, time=None,
                oov=None, reference=None):
    fam, time_csv, oov_csv, fam_prov, time_prov = _write_cross_inputs(
        tmp_path, family=family, time=time, oov=oov)
    out = tmp_path / out_name
    argv = [
        "--family-metrics", str(fam), "--time-metrics", str(time_csv),
        "--family-oov", str(oov_csv),
        "--family-provenance", str(fam_prov), "--time-provenance", str(time_prov),
        "--out", str(out),
    ]
    if reference is not None:
        argv += ["--reference", str(reference)]
    return argv, out


def _metrics_csv(path: Path, ci_lo_by_index, models=("logreg", "rf", "xgb")):
    """24 OK rows (8 drugs x 3 models); ci_lo_by_index picks the flip rows."""
    cols = ["split", "species", "drug", "labels_sha256", "model", "auroc_presence",
            "delta_auroc", "delta_ci_lo", "delta_ci_hi", "status"]
    lines = [",".join(cols)]
    idx = 0
    for drug in FAMILY_DRUGS:
        for model in models:
            ci_lo = ci_lo_by_index(idx)
            lines.append(",".join([
                "family", "Escherichia coli", drug, LABELS_SHA, model,
                repr(0.5), repr(0.1), repr(ci_lo), repr(0.3), "OK"]))
            idx += 1
    path.write_text("\n".join(lines) + "\n")


def _seed_inputs(tmp_path: Path, flips3, flips8):
    """flips3/flips8: row indices in 0..23 whose delta_ci_lo > 0."""
    m3, m8 = tmp_path / "metrics3.csv", tmp_path / "metrics8.csv"
    _metrics_csv(m3, lambda i: 0.05 if i in flips3 else -0.05)
    _metrics_csv(m8, lambda i: 0.05 if i in flips8 else -0.05)
    p3, p8 = tmp_path / "metrics3.json", tmp_path / "metrics8.json"
    _sidecar(p3, "42,43,44")
    _sidecar(p8, "42,43,44,45,46,47,48,49")
    return m3, m8, p3, p8


def _seed_argv(m3, m8, p3, p8, out):
    return ["--metrics-3", str(m3), "--metrics-8", str(m8),
            "--provenance-3", str(p3), "--provenance-8", str(p8), "--out", str(out)]


# ---------------------------------------------------------------- cross-split


def test_cross_merge_21_cells_schema_and_order(tmp_path):
    argv, out = _cross_argv(tmp_path)
    res = _run(CROSS, argv)
    assert res.returncode == 0, res.stderr
    rows = out.read_text().strip().split("\n")
    assert rows[0] == ("split,species,drug,auroc_presence,delta_auroc,"
                       "mean_genome_oov_frac,frac_any_oov")
    assert len(rows) == 22  # header + 21 cells
    keys = [tuple(r.split(",")[:3]) for r in rows[1:]]
    assert keys == sorted(keys)
    assert [k[0] for k in keys[:8]] == ["family"] * 8
    assert [k[0] for k in keys[8:]] == ["time"] * 13
    # values come from the synthetic metrics inputs, not from a hardcoded table
    first = rows[1].split(",")
    assert float(first[3]) == pytest.approx(0.1) and float(first[4]) == pytest.approx(0.2)
    # family rows carry OOV values; time rows keep the historical empty cells
    assert float(first[5]) == pytest.approx(0.1)
    assert float(first[6]) == pytest.approx(1.0)
    assert rows[9].endswith(",,")
    prov = json.loads(out.with_suffix(".json").read_text())
    assert prov["labels_sha256"] == LABELS_SHA
    assert prov["denominators"] == {
        "family_ok_cells": 8, "time_ok_cells": 13, "total_rows": 21,
        "expected": {"family_ok_cells": 8, "time_ok_cells": 13, "total_rows": 21}}
    assert len(prov["inputs"]) == 5
    assert all(len(i["sha256"]) == 64 for i in prov["inputs"])
    assert prov["seeds"] == {"family": "42,43,44", "time": "42,43,44"}
    assert prov["output"]["sha256"]


def test_cross_spearman_values_and_subsets(tmp_path):
    # family: delta falls with presence -> rho=-1; time: delta rises -> rho=+1
    family = [("Escherichia coli", f"f{i}", 0.1 * i, 1.0 - 0.1 * i) for i in range(8)]
    time = [(sp, f"t{i}", 0.5 + 0.03 * i, -0.5 + 0.03 * i)
            for i, (sp, _) in enumerate(TIME_CELLS)]
    oov = [("Escherichia coli", f"f{i}", 0.05 * i, 1.0) for i in range(8)]
    argv, out = _cross_argv(tmp_path, family=family, time=time, oov=oov)
    res = _run(CROSS, argv)
    assert res.returncode == 0, res.stderr
    corr = json.loads(out.with_suffix(".json").read_text())["correlations"]
    assert corr["family_delta_vs_presence"]["n"] == 8
    assert corr["family_delta_vs_presence"]["rho"] == -1.0
    assert corr["time_delta_vs_presence"]["n"] == 13
    assert corr["time_delta_vs_presence"]["rho"] == 1.0
    assert corr["family_delta_vs_oov"]["rho"] == -1.0
    assert corr["pooled_delta_vs_presence"]["n"] == 21
    assert abs(corr["pooled_delta_vs_presence"]["rho"]) < 1.0
    for c in corr.values():
        assert 0.0 <= c["p"] <= 1.0


def test_cross_pairing_mismatch_fails_closed(tmp_path):
    oov = _oov_cells()[:-1] + [("Escherichia coli", "extra", 0.5, 1.0)]
    argv, out = _cross_argv(tmp_path, oov=oov)
    res = _run(CROSS, argv)
    assert res.returncode == 2
    assert "do not pair" in res.stderr
    assert not out.exists() and not out.with_suffix(".json").exists()


def test_cross_wrong_denominator_fails_closed(tmp_path):
    argv, out = _cross_argv(tmp_path, family=_family_cells()[:-1])
    res = _run(CROSS, argv)
    assert res.returncode == 2
    assert "expected 8 OK/logreg cells, found 7" in res.stderr
    assert not out.exists()


def test_cross_nonfinite_metric_fails_closed(tmp_path):
    family = [("Escherichia coli", d,
               float("nan") if i == 0 else 0.1 + 0.05 * i, 0.2)
              for i, d in enumerate(FAMILY_DRUGS)]
    argv, out = _cross_argv(tmp_path, family=family)
    res = _run(CROSS, argv)
    assert res.returncode == 2
    assert "auroc_presence" in res.stderr and "non-finite" in res.stderr
    assert not out.exists()


def test_cross_constant_correlation_input_fails_closed(tmp_path):
    family = [("Escherichia coli", d, 0.5, 0.2) for d in FAMILY_DRUGS]  # constant presence
    argv, out = _cross_argv(tmp_path, family=family)
    res = _run(CROSS, argv)
    assert res.returncode == 2
    assert "constant" in res.stderr
    assert not out.exists()


def test_cross_reference_mismatch_fails_closed(tmp_path):
    ref = tmp_path / "ref.csv"
    ref.write_text(
        "split,species,drug,auroc_presence,delta_auroc,mean_genome_oov_frac,frac_any_oov\n"
        "family,Escherichia coli,d00,0.5,0.5,0.1,1.0\n")
    argv, out = _cross_argv(tmp_path, reference=ref)
    res = _run(CROSS, argv)
    assert res.returncode == 2
    assert "does not reproduce reference" in res.stderr
    assert not out.exists()


def test_cross_reference_match_passes(tmp_path):
    argv, out = _cross_argv(tmp_path, out_name="first.csv")
    assert _run(CROSS, argv).returncode == 0
    argv2, out2 = _cross_argv(tmp_path, out_name="second.csv", reference=out)
    res = _run(CROSS, argv2)
    assert res.returncode == 0, res.stderr
    assert out2.exists()
    assert json.loads(out2.with_suffix(".json").read_text())["reference_check"][
        "within_tolerance"] is True


def test_cross_atomic_output_and_results_guard(tmp_path):
    argv, out = _cross_argv(tmp_path)
    assert _run(CROSS, argv).returncode == 0
    assert out.exists() and out.with_suffix(".json").exists()
    assert list(tmp_path.glob("*.tmp")) == []  # no partial-write residue
    before = out.read_text()
    # existing output without --force is refused and left untouched
    res = _run(CROSS, argv)
    assert res.returncode == 2 and "exists" in res.stderr
    assert out.read_text() == before
    # --force replaces atomically
    assert _run(CROSS, argv + ["--force"]).returncode == 0
    # an existing results/ artifact is never overwritten, even with --force
    results_dir = tmp_path / "results" / "embed_baseline"
    results_dir.mkdir(parents=True)
    art = results_dir / "artifact.csv"
    art.write_text("authoritative\n")
    argv_art, _ = _cross_argv(tmp_path, out_name="x.csv")
    argv_art[argv_art.index("--out") + 1] = str(art)
    res = _run(CROSS, argv_art + ["--force"])
    assert res.returncode == 2 and "refusing to overwrite" in res.stderr
    assert art.read_text() == "authoritative\n"


# --------------------------------------------------------------- seed stability


def test_seed_stability_judgment_and_counts(tmp_path):
    # 10 flips at 3-seed (rows 0-9); at 8-seed rows 0-8 + 10 flip -> 10/10/9,
    # one lost (row 9) and one gained (row 10)
    m3, m8, p3, p8 = _seed_inputs(tmp_path, set(range(10)), set(range(9)) | {10})
    out = tmp_path / "stability.csv"
    res = _run(SEED, _seed_argv(m3, m8, p3, p8, out))
    assert res.returncode == 0, res.stderr
    prov = json.loads(out.with_suffix(".json").read_text())
    counts = prov["counts"]
    assert counts["n_cells"] == 24
    assert counts["flips_run3"] == 10
    assert counts["flips_run8"] == 10
    assert counts["stable"] == 9
    assert len(counts["lost"]) == 1 and len(counts["gained"]) == 1
    assert prov["seeds"]["run3"] == [42, 43, 44]
    assert prov["seeds"]["run8"] == [42, 43, 44, 45, 46, 47, 48, 49]
    assert prov["rule"].startswith("strict flip iff delta_ci_lo > 0")
    assert {c["verdict"] for c in prov["cells"]} == {"", "lost", "gained"}
    # the documented judgment boundary: flip iff delta_ci_lo > 0
    flips = {(c["drug"], c["model"]) for c in prov["cells"] if c["flip_run3"]}
    assert len(flips) == 10


def test_seed_claim_check_is_not_hardcoded(tmp_path):
    # different truth (3 flips / 2 stable): the historical claim targets must
    # fail-closed; --no-claim-check succeeds and still reports computed counts
    m3, m8, p3, p8 = _seed_inputs(tmp_path, {0, 1, 2}, {0, 1, 3})
    out = tmp_path / "stability.csv"
    argv = _seed_argv(m3, m8, p3, p8, out)
    res = _run(SEED, argv)
    assert res.returncode == 2
    assert "claim" in res.stderr
    assert not out.exists()
    res = _run(SEED, argv + ["--no-claim-check"])
    assert res.returncode == 0, res.stderr
    prov = json.loads(out.with_suffix(".json").read_text())
    assert prov["counts"]["flips_run3"] == 3
    assert prov["counts"]["flips_run8"] == 3
    assert prov["counts"]["stable"] == 2
    assert prov["claim_check"] is None


def test_seed_missing_metrics_fails_closed(tmp_path):
    m3, _, p3, p8 = _seed_inputs(tmp_path, set(range(10)), set(range(9)) | {10})
    out = tmp_path / "stability.csv"
    res = _run(SEED, _seed_argv(m3, tmp_path / "nope.csv", p3, p8, out))
    assert res.returncode == 2
    assert "FAIL-CLOSED" in res.stderr and "nope.csv" in res.stderr
    assert not out.exists() and not out.with_suffix(".json").exists()


def test_seed_missing_sidecar_reports_recovery_and_unverified_counts(tmp_path):
    m3, m8, p3, _ = _seed_inputs(tmp_path, set(range(10)), set(range(9)) | {10})
    out = tmp_path / "stability.csv"
    res = _run(SEED, _seed_argv(m3, m8, p3, tmp_path / "nope.json", out))
    assert res.returncode == 2
    assert "nope.json" in res.stderr
    assert "21_g2_paired_delta.py" in res.stderr  # exact re-run command is reported
    assert "UNVERIFIED" in res.stderr and "stable=9" in res.stderr
    assert not out.exists()


def test_seed_bad_seed_declaration_fails_closed(tmp_path):
    m3, m8, p3, p8 = _seed_inputs(tmp_path, set(range(10)), set(range(9)) | {10})
    _sidecar(p8, "42,43,44,45,46")  # not 8 seeds
    out = tmp_path / "stability.csv"
    res = _run(SEED, _seed_argv(m3, m8, p3, p8, out))
    assert res.returncode == 2
    assert "expected 8 seeds" in res.stderr
    assert not out.exists()


def test_seed_unpaired_keys_fail_closed(tmp_path):
    m3, m8, p3, p8 = _seed_inputs(tmp_path, set(range(10)), set(range(9)) | {10})
    _metrics_csv(m8, lambda i: 0.05 if i in set(range(9)) | {10} else -0.05,
                 models=("logreg", "rf"))  # missing the xgb half -> wrong denominator
    out = tmp_path / "stability.csv"
    res = _run(SEED, _seed_argv(m3, m8, p3, p8, out))
    assert res.returncode == 2
    assert "OK rows" in res.stderr
    assert not out.exists()


# ----------------------------------------------- real artifacts (skip-guarded)


def test_real_cross_split_reproduction(tmp_path):
    """Rebuild the historical 21-cell table from real metrics and check LOG claims.

    Skip-guard is the behavioral CLI-probe idiom (rule 6): on a checkout
    without results/ the CLI reports the missing inputs and the test skips.
    """
    out = tmp_path / "unified.csv"
    res = _run(CROSS, [
        "--reference", "results/embed_baseline/cross_split_unified.csv",
        "--out", out,
    ])
    if "missing required input" in res.stderr:
        pytest.skip("results artifacts not in git; regenerate via "
                    "experiments/rebuild_cross_split_unified.py")
    assert res.returncode == 0, res.stderr
    prov = json.loads(out.with_suffix(".json").read_text())
    corr = prov["correlations"]
    # LOG 2026-10-24 跨切分统一检验（形式化）quoted values, at their printed rounding
    assert round(corr["pooled_delta_vs_presence"]["rho"], 2) == -0.22
    assert round(corr["pooled_delta_vs_presence"]["p"], 2) == 0.34
    assert round(corr["family_delta_vs_presence"]["rho"], 3) == -0.905
    assert round(corr["family_delta_vs_presence"]["p"], 3) == 0.002
    assert round(corr["time_delta_vs_presence"]["rho"], 2) == -0.32
    assert round(corr["time_delta_vs_presence"]["p"], 2) == 0.29
    assert round(corr["family_delta_vs_oov"]["rho"], 2) == -0.07
    assert prov["reference_check"]["within_tolerance"] is True
    assert prov["reference_check"]["max_abs_diff"]["delta_auroc"] <= 1e-12


def test_real_seed_stability_state(tmp_path):
    """9/10 rebuild from the real seed-run metrics; a missing seed8 provenance
    sidecar must fail closed (behavioral CLI-probe skip when results/ is absent)."""
    out = tmp_path / "stability.csv"
    res = _run(SEED, ["--out", out])
    if "3-seed metrics:" in res.stderr or "8-seed metrics:" in res.stderr:
        pytest.skip("results artifacts not in git; regenerate via "
                    "experiments/rebuild_seed_stability.py")
    if res.returncode == 0:
        prov = json.loads(out.with_suffix(".json").read_text())
        assert prov["counts"]["flips_run3"] == 10
        assert prov["counts"]["flips_run8"] == 10
        assert prov["counts"]["stable"] == 9
        return
    # fail-closed path: the 8-seed provenance sidecar is not in this tree
    assert res.returncode == 2
    assert "paired_delta_vs_presence_family_seed8.json" in res.stderr
    assert "UNVERIFIED" in res.stderr and "stable=9" in res.stderr
    assert not out.exists()
