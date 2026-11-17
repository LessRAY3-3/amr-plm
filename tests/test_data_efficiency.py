"""Synthetic CLI tests for scripts/31_data_efficiency.py (subprocess mode).

Exercises the data-efficiency producer through its CLI with a tiny synthetic
world (labels + inventory + feature cache + freshly frozen fixture splits) so
this module has no importlib load sites (stays clear of test_ci_hygiene's
rule-4 whitelist) and no REPO-rooted gitignored path expressions.

Covers: end-to-end curves/summary/delta/provenance/sidecar outputs, the
complete-case Δ summary, nested stratified subsampling accounting, and
fail-closed behaviour (stale feature cache, bad fraction, unknown model).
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
pytest.importorskip("sklearn")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "31_data_efficiency.py"
SPLIT_SCRIPT = REPO / "scripts" / "15_make_splits.py"

N_GENOMES = 40
DRUGS = ["ampicillin", "cefotaxime"]
SPECIES = "Escherichia coli"


def _run(argv):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *[str(a) for a in argv]],
        capture_output=True, text=True, cwd=str(REPO))


def _world(tmp_path: Path, rare_second_drug=False) -> dict:
    rows = []
    for i in range(N_GENOMES):
        genome = f"G{i:03d}"
        families = "TEM" if i < N_GENOMES // 2 else "CTX-M"
        year = "2015" if i < N_GENOMES // 2 else "2020"
        for d, drug in enumerate(DRUGS):
            rows.append({
                "genome_id": genome, "species": SPECIES, "families": families,
                "collection_year": year, "holdout_reason": "", "drug": drug,
                "sir": ("R" if i in (1, 21) else "S") if rare_second_drug and d == 1
                       else ("R" if (i + d) % 2 == 0 else "S"),
            })
    labels = tmp_path / "labels_genome_drug.csv"
    pd.DataFrame(rows).to_csv(labels, index=False)
    label_sha = hashlib.sha256(labels.read_bytes()).hexdigest()

    splits = tmp_path / "splits"
    rc = subprocess.run(
        [sys.executable, str(SPLIT_SCRIPT), "--labels", str(labels),
         "--out-dir", str(splits), "--splits", "random,family"],
        capture_output=True, text=True, cwd=str(REPO))
    assert rc.returncode == 0, rc.stderr

    gids, vecs = [], []
    for i in range(N_GENOMES):
        parity = float(i % 2)
        gids.append(f"G{i:03d}")
        vecs.append([parity, 1.0 - parity, float(i), 1.0, 0.0, 0.0])
    features = tmp_path / "genome_features.npz"
    with open(features, "wb") as fh:
        np.savez(
            fh,
            genome_ids=np.asarray(gids, dtype=np.str_),
            features=np.asarray(vecs, dtype=np.float32),
            has_bla=np.ones(N_GENOMES, dtype=np.int64),
            n_alleles=np.ones(N_GENOMES, dtype=np.int64),
            n_alleles_used=np.ones(N_GENOMES, dtype=np.int64),
            sha256=np.str_("allele-cache-sha"),
            variants_sha256=np.str_("variants-sha"),
            labels_sha256=np.str_(label_sha),
        )
    inv = pd.DataFrame([
        {"genome_id": f"G{i:03d}", "call_kind": "gene",
         "gene_symbol": f"GE{i % 5}", "feature_eligible": "True"}
        for i in range(N_GENOMES)
    ])
    inventory = tmp_path / "gene_inventory.csv"
    inv.to_csv(inventory, index=False)
    return {"labels": labels, "splits": splits, "features": features,
            "inventory": inventory, "out": tmp_path / "data_efficiency"}


def _base_argv(world) -> list[str]:
    return [
        "--labels", world["labels"], "--splits-dir", world["splits"],
        "--features", world["features"], "--inventory", world["inventory"],
        "--out-dir", world["out"], "--splits", "family,random",
        "--models", "logreg", "--seeds", "42,43", "--fractions", "0.25,1.0",
        "--no-figure",
    ]


def test_cli_end_to_end_on_frozen_fixture_splits(tmp_path):
    world = _world(tmp_path)
    rc = _run(_base_argv(world))
    assert rc.returncode == 0, rc.stderr
    out = world["out"]
    curves = pd.read_csv(out / "curves.csv")
    assert set(curves["split"]) == {"family", "random"}
    assert set(curves["feature_mode"]) == {"presence", "allele_embedding"}
    assert set(curves["model"]) == {"logreg"}
    assert set(curves["seed"]) == {42, 43}
    assert set(curves["fraction"]) == {0.25, 1.0}
    assert set(curves["status"]) <= {
        "OK", "UNAVAILABLE_CLASS_COUNTS", "UNAVAILABLE_SUBSAMPLE", "SINGLE_CLASS_TEST"}
    ok = curves[curves["status"] == "OK"]
    assert not ok.empty
    # both features scored on every OK (cell, fraction, seed)
    per_key = ok.groupby(["split", "species", "drug", "fraction", "seed"])[
        "feature_mode"].nunique()
    assert per_key.eq(2).all()
    # fraction=1.0 uses the full train; 0.25 keeps the stratified prefix
    full = ok[ok["fraction"] == 1.0]
    assert full["n_train_sub"].eq(full["n_train_full"]).all()
    quarter = ok[ok["fraction"] == 0.25]
    assert quarter["n_train_sub"].lt(quarter["n_train_full"]).all()
    assert quarter["n_train_sub_R"].ge(1).all() and quarter["n_train_sub_S"].ge(1).all()

    delta = pd.read_csv(out / "delta_curves.csv")
    assert set(delta.columns) >= {"delta_auroc", "auroc_presence", "auroc_embedding"}
    ok_d = delta[delta["status"] == "OK"]
    np.testing.assert_allclose(
        ok_d["delta_auroc"],
        ok_d["auroc_embedding"] - ok_d["auroc_presence"], rtol=0, atol=1e-12)

    summary = pd.read_csv(out / "summary.csv")
    assert not summary.empty
    assert summary["n_cells"].ge(1).all()
    assert summary["delta_mean"].notna().all()

    provenance = json.loads((out / "provenance.json").read_text())
    assert provenance["script"] == "scripts/31_data_efficiency.py"
    assert provenance["bootstrap"].startswith("none")
    assert set(provenance["splits_npz_sha256"]) == {"family", "random"}
    sidecars = (out / "sha256sums.txt").read_text().splitlines()
    names = {line.split("  ", 1)[1] for line in sidecars if "  " in line}
    assert {"curves.csv", "summary.csv", "delta_curves.csv",
            "provenance.json", "data_efficiency.md"} <= names
    assert (out / "data_efficiency.md").is_file()


def test_cli_deterministic_across_reruns(tmp_path):
    world = _world(tmp_path)
    assert _run(_base_argv(world)).returncode == 0
    first = (world["out"] / "curves.csv").read_bytes()
    assert _run(_base_argv(world)).returncode == 0
    second = (world["out"] / "curves.csv").read_bytes()
    assert first == second


def test_learning_curve_holds_task_composition_fixed_across_fractions(tmp_path):
    world = _world(tmp_path, rare_second_drug=True)
    argv = _base_argv(world)
    argv[argv.index("--splits") + 1] = "family"
    result = _run(argv)
    assert result.returncode == 0, result.stderr
    curves = pd.read_csv(world["out"] / "curves.csv")
    rare = curves[curves.drug.eq(DRUGS[1])]
    assert set(rare[rare.fraction.eq(0.25)].status) == {"UNAVAILABLE_SUBSAMPLE"}
    assert set(rare[rare.fraction.eq(1.0)].status) == {"OK"}
    summary = pd.read_csv(world["out"] / "summary.csv")
    assert list(summary.n_cells) == [1, 1]
    retained = curves[curves.drug.eq(DRUGS[0])]
    for row in summary.itertuples():
        group = retained[retained.fraction.eq(row.fraction)]
        expected = (group[group.feature_mode.eq("allele_embedding")].auroc.mean()
                    - group[group.feature_mode.eq("presence")].auroc.mean())
        assert row.delta_mean == pytest.approx(expected)


def test_cli_fails_closed_on_stale_feature_cache(tmp_path):
    world = _world(tmp_path)
    bad = tmp_path / "stale_features.npz"
    with np.load(world["features"], allow_pickle=False) as data:
        arrays = {k: data[k] for k in data.files}
    arrays["labels_sha256"] = np.str_("0" * 64)
    with open(bad, "wb") as fh:
        np.savez(fh, **arrays)
    argv = _base_argv(world)
    argv[argv.index("--features") + 1] = str(bad)
    rc = _run(argv)
    assert rc.returncode != 0
    assert "stale feature cache" in rc.stderr
    assert not (world["out"] / "curves.csv").exists()


def test_cli_fails_closed_on_bad_fraction_and_model(tmp_path):
    world = _world(tmp_path)
    argv = _base_argv(world) + ["--fractions", "1.5"]
    assert _run(argv).returncode != 0
    argv = _base_argv(world) + ["--models", "not-a-model"]
    assert _run(argv).returncode != 0
    assert not (world["out"] / "curves.csv").exists()
