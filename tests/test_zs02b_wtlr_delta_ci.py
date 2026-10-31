"""Pure-logic tests for scripts/zs_02b_wtlr_delta_ci.py (P0c WT-LR + ΔCI).

Runnable under .venv-ci (numpy/pandas/sklearn/biopython pinned, no torch).
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pd = pytest.importorskip("pandas")
pytest.importorskip("sklearn")
pytest.importorskip("Bio")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "zs_02b_wtlr_delta_ci.py"


def _load():
    assert SCRIPT.exists(), SCRIPT
    spec = importlib.util.spec_from_file_location("zs_02b_wtlr_delta_ci", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["zs_02b_wtlr_delta_ci"] = mod
    spec.loader.exec_module(mod)
    return mod


def test_parse_mutant():
    zs02b = _load()
    assert zs02b.parse_mutant("D178Y") == ("D", 178, "Y")
    assert zs02b.parse_mutant("A1V") == ("A", 1, "V")


def test_grantham_formula_known_values():
    zs02b = _load()
    g = zs02b.grantham_distance
    # formula values (unscaled); validated vs Dabos Fig.5B ratio ~50.8 in-run
    assert g("D", "Y") == pytest.approx(3.153154, abs=1e-4)
    assert g("C", "W") == pytest.approx(4.2272, abs=1e-2)
    assert g("I", "L") == pytest.approx(0.0957, abs=1e-3)
    assert g("D", "E") == pytest.approx(0.879377, abs=1e-4)
    # symmetry and zero diagonal
    assert g("W", "C") == pytest.approx(g("C", "W"))
    assert g("A", "A") == 0.0


def test_qc_family_sequences_identity_filter():
    zs02b = _load()
    wt = "MKVLA" * 20  # 100 aa fake WT
    seqs = {
        "KPC-2": wt,
        "KPC-x": wt[:50] + "A" + wt[51:],  # 1 mismatch -> keep
        "KPC-frameshift": ("G" * 60) + wt[60:],  # 60% identity -> reject
        "OTHER": wt,  # not KPC -> ignored
    }
    kept, rejected = zs02b.qc_family_sequences(seqs, wt, min_identity=0.95)
    assert set(kept) == {"KPC-2", "KPC-x"}
    assert [r["name"] for r in rejected] == ["KPC-frameshift"]


def test_family_position_stats_freq_entropy():
    zs02b = _load()
    seqs = {"s1": "AAAC", "s2": "AAAG", "s3": "AAAG", "s4": "AAAT"}
    freq, aa_order, entropy = zs02b.family_position_stats(seqs, 4)
    aa_pos = {aa: i for i, aa in enumerate(aa_order)}
    assert freq[0, aa_pos["A"]] == pytest.approx(1.0)
    assert entropy[0] == pytest.approx(0.0)  # conserved -> zero entropy
    # pos 4: A/G/G/T -> entropy > 1 bit, max at uniform
    assert entropy[3] > 1.0
    assert freq[3, aa_pos["G"]] == pytest.approx(0.5)


def test_build_feature_matrix_columns_and_values():
    zs02b = _load()
    df = pd.DataFrame(
        {
            "mutant": ["A1C", "A1D", "C2A"],
            "sequential_pos": [1, 1, 2],
            "wt_aa": ["A", "A", "C"],
            "mut_aa": ["C", "D", "A"],
        }
    )
    family = {"KPC-2": "AC", "KPC-3": "AC"}
    X = zs02b.build_feature_matrix(df, family)
    assert list(X.columns) == zs02b.FEATURE_COLUMNS
    assert not X.isna().any().any()
    # row 0: A1C blosum62(A,C)=0
    assert X.loc[0, "blosum62_wt_to_mut"] == pytest.approx(0.0)
    # charge delta: A->D = -1
    assert X.loc[1, "delta_charge"] == pytest.approx(-1.0)
    # family freq of WT C at pos2 = 1.0
    assert X.loc[2, "family_freq_wt"] == pytest.approx(1.0)
    assert X.loc[2, "family_entropy"] == pytest.approx(0.0)


def test_oof_wt_lr_covers_all_rows_and_two_class_guard():
    zs02b = _load()
    rng = np.random.default_rng(0)
    n_groups, per = 20, 10
    groups = np.repeat(np.arange(n_groups), per)
    # separable-ish synthetic: label driven by feature 0 + group structure
    X = rng.normal(size=(n_groups * per, 3))
    y = (X[:, 0] + rng.normal(scale=0.1, size=n_groups * per) > 0).astype(int)
    # ensure both classes in every group-ish slice
    if y.sum() < 5 or y.sum() > len(y) - 5:
        pytest.skip("degenerate synthetic draw")
    oof = zs02b.oof_wt_lr(X, groups, y, seeds=(42, 43), n_splits=4)
    assert oof.shape == (len(y),)
    assert np.all((oof >= 0) & (oof <= 1))
    # single-class full vector must abort
    with pytest.raises(SystemExit):
        zs02b.oof_wt_lr(X, groups, np.zeros(len(y), dtype=int), seeds=(42,), n_splits=4)


def test_grouped_bootstrap_paired_and_degenerate():
    zs02b = _load()
    rng = np.random.default_rng(1)
    n_groups, per = 30, 6
    groups = np.repeat(np.arange(n_groups), per)
    y = np.tile([0, 0, 0, 0, 0, 1], n_groups)  # 1 positive per group
    s_good = y.astype(float) + rng.normal(scale=0.05, size=len(y))
    s_bad = 1.0 - y.astype(float) + rng.normal(scale=0.05, size=len(y))
    ref = rng.normal(size=len(y))  # uninformative reference baseline
    res = zs02b.grouped_bootstrap_deltas(
        y,
        {"good": s_good, "bad": s_bad},
        {"ref": ref},
        groups,
        n_boot=200,
        seed=7,
    )
    d_good = res[("good", "ref")]
    d_bad = res[("bad", "ref")]
    assert d_good["delta_hat"] > 0.5
    assert d_good["ci95_lo"] > 0
    assert d_bad["delta_hat"] < -0.3
    assert d_bad["ci95_hi"] < 0
    # identical score streams -> delta identically zero, degenerate all-shared
    res0 = zs02b.grouped_bootstrap_deltas(
        y, {"a": s_good}, {"b": s_good.copy()}, groups, n_boot=50, seed=7
    )
    r0 = res0[("a", "b")]
    assert r0["delta_hat"] == pytest.approx(0.0)
    assert r0["ci95_lo"] == pytest.approx(0.0) and r0["ci95_hi"] == pytest.approx(0.0)
    assert r0["n_boot_valid"] + r0["n_boot_degenerate"] == 50


def test_validate_onehot_definitions():
    zs02b = _load()
    df = pd.DataFrame(
        {
            "sequential_pos": [1, 164, 182, 183, 93, 168],
            "in_omega_loop": [0, 1, 1, 0, 0, 1],
            "in_known_decision_region": [0, 0, 0, 0, 1, 1],
        }
    )
    zs02b.validate_onehot_definitions(df)
    bad = df.copy()
    bad.loc[0, "in_omega_loop"] = 1
    with pytest.raises(SystemExit):
        zs02b.validate_onehot_definitions(bad)


def test_grantham_trajectory_crosscheck_catches_outlier():
    zs02b = _load()
    import tempfile

    # Dabos Fig.5B paper values: consistent at the ~50.8 scale except T92I=33
    paper = {
        "D178Y": 160, "H272Y": 83, "S170P": 74, "F20L": 22, "L168P": 98,
        "P93L": 98, "R163H": 29, "S196Y": 144, "A200V": 64, "E167G": 98,
        "G146R": 125, "D178N": 23, "T92I": 33,
    }
    rows = []
    for mut, g in paper.items():
        wt, pos, mu = zs02b.parse_mutant(mut)
        rows.append(
            {
                "mutation": mut,
                "wt_aa": wt,
                "mut_aa": mu,
                "position_precursor": pos,
                "grantham": g,
            }
        )
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "traj.csv"
        pd.DataFrame(rows).to_csv(p, index=False)
        gold = set(paper)
        check = zs02b.validate_grantham_against_trajectory(p, gold)
        assert check["n_shared_pairs"] == 13
        assert check["n_outliers_gt_10pct"] == 1
        assert check["outliers"][0]["pair"] == "T92I"
        assert check["pass_frac"] == pytest.approx(12 / 13)
        # fewer than the 10-pair minimum -> fail-closed abort
        with pytest.raises(SystemExit):
            zs02b.validate_grantham_against_trajectory(p, {"T92I", "D178Y", "H272Y"})


def test_end_to_end_synthetic_cli(tmp_path, monkeypatch, capsys):
    """Synthetic mini-repo layout through main(); no real artifacts needed.

    Builds the full preregistered universe shape (293 pos x 19 mutants = 5567,
    37 beneficial) so the script's fail-closed n checks stay intact.
    """
    zs02b = _load()
    g3b = tmp_path / "g3b"
    g3b.mkdir()
    rng = np.random.default_rng(3)
    positions = list(range(1, 294))
    aas = list("ACDEFGHIKLMNPQRSTVWY")
    wt_at = {p: aas[(p - 1) % 20] for p in positions}
    # 37 beneficial at positions 10..46, mut = W (or Y when wt is W)
    gold_pairs = []
    for p in range(10, 47):
        mut = "Y" if wt_at[p] == "W" else "W"
        gold_pairs.append((p, mut))
    beneficial = {f"{wt_at[p]}{p}{m}" for p, m in gold_pairs}

    rows = []
    for p in positions:
        for aa in aas:
            if aa == wt_at[p]:
                continue
            mut = f"{wt_at[p]}{p}{aa}"
            label = int(mut in beneficial)
            rows.append(
                {
                    "mutant": mut,
                    "sequential_pos": p,
                    "wt_aa": wt_at[p],
                    "mut_aa": aa,
                    "dllr": float(p) / 1000 + (1.0 if label else 0.0)
                    + rng.normal(scale=0.01),
                    "label": label,
                    "in_omega_loop": int(164 <= p <= 182),
                    "in_known_decision_region": int(p in (93, 168, 170, 178, 239, 272)),
                    "note": "",
                }
            )
    detail = pd.DataFrame(rows)
    assert len(detail) == 5567
    assert detail["label"].sum() == 37
    for m in zs02b.DETAIL_MODELS:
        d = detail.copy()
        d["model"] = m
        d.to_csv(g3b / f"{m}__kpc2_eval_detail.csv", index=False)
        scan = d[["model", "mutant", "sequential_pos", "wt_aa", "mut_aa", "dllr"]]
        scan.to_csv(g3b / f"{m}__kpc2_full_scan.csv", index=False)
    prosst = detail[["mutant", "sequential_pos", "wt_aa", "mut_aa"]].copy()
    prosst["model"] = "prosst-2048"
    prosst["dllr"] = rng.normal(size=len(prosst))
    prosst.to_csv(g3b / "prosst-2048__kpc2_full_scan.csv", index=False)

    wt_seq = "".join(wt_at[p] for p in positions)
    fasta = tmp_path / "allele_seqs.fa"
    fasta.write_text(
        "".join(
            f">KPC-{i} src=test\n{wt_seq}\n" for i in range(2, 14)
        )
        + ">KPC-bad src=test\n" + "G" * 293 + "\n"
    )
    # paper-consistent Fig.5B-style grantham for 12 gold pairs (ratio 50.8)
    traj_rows = []
    for p, m in gold_pairs[:12]:
        wt = wt_at[p]
        traj_rows.append(
            {
                "mutation": f"{wt}{p + 1}{m}",  # Ambler-style label, unused
                "wt_aa": wt,
                "mut_aa": m,
                "position_precursor": p,
                "grantham": zs02b.grantham_distance(wt, m) * 50.8,
            }
        )
    traj_path = tmp_path / "traj.csv"
    pd.DataFrame(traj_rows).to_csv(traj_path, index=False)

    monkeypatch.setattr(zs02b, "load_fig5b_unique", lambda: beneficial)
    out_csv = g3b / "out.csv"
    out_prov = g3b / "out_prov.json"
    argv = [
        "zs_02b",
        "--n-boot", "50",
        "--g3b-dir", str(g3b),
        "--allele-fasta", str(fasta),
        "--trajectory-csv", str(traj_path),
        "--out-csv", str(out_csv),
        "--out-prov", str(out_prov),
    ]
    monkeypatch.setattr(sys, "argv", argv)
    zs02b.main()
    out = pd.read_csv(out_csv)
    assert len(out) == len(zs02b.SCORER_MODELS) * len(zs02b.BASELINES)
    assert set(out["baseline"]) == set(zs02b.BASELINES)
    assert (out["n_boot"] == 50).all()
    assert out["delta_hat"].notna().all()
    assert (out["n_boot_valid"] + out["n_boot_degenerate"] == 50).all()
    assert (out["n_total"] == 5567).all() and (out["n_beneficial"] == 37).all()
    import json

    prov = json.loads(out_prov.read_text())
    assert prov["n_beneficial"] == 37
    assert prov["family_alignment"]["n_kept"] >= 10
    assert any(r["name"] == "KPC-bad" for r in prov["family_alignment"]["rejected"])
    assert prov["grantham_validation_vs_fig5b"]["n_outliers_gt_10pct"] == 0
    assert (g3b / "out.sha256").exists()
    captured = capsys.readouterr().out
    assert "G3b WT-LR" in captured
