"""Smoke tests for stage-5 zero-shot scripts (no model weights required)."""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"


def _load(name: str):
    path = SCRIPTS / f"{name}.py"
    assert path.exists(), path
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def test_parse_mutant_and_reverse_wt():
    zs01 = _load("zs_01_masked_marginal")
    assert zs01.parse_mutant("H24S") == ("H", 24, "S")
    assert zs01.parse_mutant("A123W") == ("A", 123, "W")
    wt = "ACDEFGHIKL"
    muts = ["A1C", "L10W"]
    seqs = ["CCDEFGHIKL", "ACDEFGHIKW"]
    rec = zs01.reverse_wt_from_mutants(muts, seqs)
    assert rec == wt
    assert zs01.assert_wt_consistency(wt, muts, seqs) == []


def test_wt_consistency_detects_mismatch():
    zs01 = _load("zs_01_masked_marginal")
    wt = "ACDEFGHIKL"
    errs = zs01.assert_wt_consistency(wt, ["C1C"], ["CCDEFGHIKL"])
    assert errs and "claims WT=C" in errs[0]


def test_smoke_synthetic(capsys):
    zs01 = _load("zs_01_masked_marginal")
    # run only synthetic part by temporarily disabling real models
    import os

    old = os.environ.get("ZS_SMOKE_REAL")
    os.environ["ZS_SMOKE_REAL"] = "0"
    try:
        zs01.smoke()
    finally:
        if old is None:
            os.environ.pop("ZS_SMOKE_REAL", None)
        else:
            os.environ["ZS_SMOKE_REAL"] = old
    out = capsys.readouterr().out
    assert "SMOKE synthetic OK" in out


def test_g3a_bootstrap_smoke():
    pytest.importorskip("scipy")  # zs_02_g3_stats imports scipy.stats at load
    pytest.importorskip("sklearn")  # zs_02_g3_stats imports sklearn.metrics at load
    zs02 = _load("zs_02_g3_stats")
    rng = np.random.default_rng(0)
    n = 200
    dms = rng.normal(size=n)
    rows = []
    for model, noise in [("esm2-650m", 0.3), ("esmc-600m", 0.2), ("esmc-6b", 0.1)]:
        for assay in ["BLAT_ECOLX_Firnberg_2014"]:
            dllr = dms + rng.normal(scale=noise, size=n)
            for i in range(n):
                rows.append(
                    {
                        "model": model,
                        "assay": assay,
                        "mutant": f"A{i}C",
                        "dms_score": float(dms[i]),
                        "dllr": float(dllr[i]),
                    }
                )
    df = pd.DataFrame(rows)
    summary = zs02.g3a_per_assay(df, n_boot=200, seed=1)
    assert not summary.empty
    delta = summary[summary["model"].str.startswith("delta__")]
    assert len(delta) == 2  # 600m and 6b vs esm2
    assert {"ci95_lo", "ci95_hi", "pass_delta_gt_m0.02"} <= set(delta.columns)


def test_g3b_auroc_smoke(tmp_path, monkeypatch):
    pytest.importorskip("scipy")  # zs_02_g3_stats imports scipy.stats at load
    pytest.importorskip("sklearn")  # zs_02_g3_stats imports sklearn.metrics at load
    zs02 = _load("zs_02_g3_stats")
    # fake repo layout
    data_kpc = tmp_path / "data" / "raw" / "kpc2"
    out_kpc = tmp_path / "results" / "g3b_kpc2"
    data_kpc.mkdir(parents=True)
    out_kpc.mkdir(parents=True)

    gold = pd.DataFrame(
        {
            "mutant": ["D178Y", "H272Y", "L168P"],
            "sequential_pos": [178, 272, 168],
            "wt_aa": ["D", "H", "L"],
            "mut_aa": ["Y", "Y", "P"],
        }
    )
    gold.to_csv(data_kpc / "kpc2_directed_evolution.csv", index=False)
    sites = pd.DataFrame(
        {
            "sequential_pos": [168, 178, 272, 10],
            "in_omega_loop": [1, 1, 0, 0],
            "in_known_decision_region": [1, 1, 1, 0],
        }
    )
    sites.to_csv(data_kpc / "kpc2_site_annotations.csv", index=False)

    # score file: beneficial get high dllr; use real WT letters from gold
    wt_map = {168: "L", 178: "D", 272: "H", 10: "A"}
    gold_set = set(gold["mutant"])
    rows = []
    for pos, wt_aa in wt_map.items():
        for aa in "ACDEY":
            if aa == wt_aa:
                continue
            mut = f"{wt_aa}{pos}{aa}"
            label_boost = 5.0 if mut in gold_set else 0.0
            rows.append(
                {
                    "model": "esmc-600m",
                    "mutant": mut,
                    "sequential_pos": pos,
                    "wt_aa": wt_aa,
                    "mut_aa": aa,
                    "dllr": float(pos) / 100 + label_boost,
                }
            )
    pd.DataFrame(rows).to_csv(out_kpc / "esmc-600m__kpc2_full_scan.csv", index=False)

    monkeypatch.setattr(zs02, "DATA_KPC", data_kpc)
    monkeypatch.setattr(zs02, "OUT_KPC", out_kpc)
    res = zs02.g3b_auroc(out_kpc, n_boot=200, seed=1)
    dllr_row = res[res["baseline"] == "masked_marginal_dllr"]
    assert len(dllr_row) == 1
    assert 0.0 <= dllr_row["auroc"].iloc[0] <= 1.0
    assert (res["baseline"] == "random_expectation").any()
    # degenerate bootstrap repeats are counted, never silently dropped
    assert dllr_row["n_boot_valid"].iloc[0] + dllr_row["n_boot_degenerate"].iloc[0] == 200


# ------------------------------------------------- REPO root (Batch D fix)


def test_zs01_repo_default_follows_file_and_env_override(tmp_path, monkeypatch):
    monkeypatch.delenv("AMR_PLM_ROOT", raising=False)
    zs01 = _load("zs_01_masked_marginal")
    assert zs01.REPO == REPO  # __file__-relative, cwd-independent
    monkeypatch.setenv("AMR_PLM_ROOT", str(tmp_path))
    zs01_env = _load("zs_01_masked_marginal")
    assert zs01_env.REPO == tmp_path  # override retained


def test_zs02_repo_default_follows_file_and_env_override(tmp_path, monkeypatch):
    pytest.importorskip("scipy")  # zs_02_g3_stats imports scipy.stats at load
    pytest.importorskip("sklearn")  # zs_02_g3_stats imports sklearn.metrics at load
    monkeypatch.delenv("AMR_PLM_ROOT", raising=False)
    zs02 = _load("zs_02_g3_stats")
    assert zs02.REPO == REPO
    monkeypatch.setenv("AMR_PLM_ROOT", str(tmp_path))
    zs02_env = _load("zs_02_g3_stats")
    assert zs02_env.REPO == tmp_path


# --------------------------------- g3a finite mask / real n / degenerate boot


def test_g3a_finite_mask_and_real_n():
    pytest.importorskip("scipy")
    pytest.importorskip("sklearn")
    zs02 = _load("zs_02_g3_stats")
    rng = np.random.default_rng(0)
    n = 30
    dms = rng.normal(size=n)
    rows = []
    for model, noise, nan_at in [
        ("esm2-650m", 0.3, ()),
        ("esmc-600m", 0.2, (0, 1, 2, 3, 4)),
    ]:
        dllr = dms + rng.normal(scale=noise, size=n)
        for i in range(n):
            rows.append({
                "model": model,
                "assay": "A1",
                "mutant": f"A{i}C",
                "dms_score": float(dms[i]),
                "dllr": float("nan") if i in nan_at else float(dllr[i]),
            })
    summary = zs02.g3a_per_assay(pd.DataFrame(rows), n_boot=50, seed=1)
    e2 = summary[summary.model == "esm2-650m"].iloc[0]
    e6 = summary[summary.model == "esmc-600m"].iloc[0]
    assert (e2.n, e2.n_total) == (30, 30)
    assert (e6.n, e6.n_total) == (25, 30)  # finite mask -> real n, not padded
    assert np.isfinite(e6.spearman_rho)
    delta = summary[summary.model.str.startswith("delta__")].iloc[0]
    assert delta.n == 25
    assert delta.n_boot_valid + delta.n_boot_degenerate == 50


def test_g3a_degenerate_bootstrap_repeats_are_transparent():
    pytest.importorskip("scipy")
    pytest.importorskip("sklearn")
    zs02 = _load("zs_02_g3_stats")
    n = 20
    rows = []
    for model in ("esm2-650m", "esmc-600m"):
        for i in range(n):
            rows.append({
                "model": model,
                "assay": "A1",
                "mutant": f"A{i}C",
                "dms_score": 1.0,  # constant -> rho undefined on every draw
                "dllr": float(i),
            })
    summary = zs02.g3a_per_assay(pd.DataFrame(rows), n_boot=40, seed=1)
    delta = summary[summary.model.str.startswith("delta__")].iloc[0]
    assert delta.n_boot == 40
    assert delta.n_boot_degenerate == 40  # counted, not averaged away
    assert delta.n_boot_valid == 0
    assert np.isnan(delta.ci95_lo) and np.isnan(delta.ci95_hi)  # no fake CI
    assert not bool(delta["pass_delta_gt_m0.02"])  # fail-closed on no evidence
