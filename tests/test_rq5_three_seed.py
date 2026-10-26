"""RQ5 3-seed recovery CLI tests (subprocess + synthetic tmp inputs).

Drives ``scripts/rv02b_rq5_3seed.py`` as a real CLI over synthetic s42/s43/s44
ft03-style layouts in tmp dirs, so no repo artifact is needed and no importlib
whitelist change: s42 double-head filtering, three-seed summary + headline,
s43/s44 regression mismatch, missing species mapping, unknown species, labels
species conflict, wrong n_carriers, and the atomic / no-overwrite contract.
"""
from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "rv02b_rq5_3seed.py"

SEEDS = (42, 43, 44)
JOINT_NAME = "joint_cazavi_meropenem_random.csv"
SUMMARY_NAME = "joint_summary_random.csv"
N_EC, N_KP = 989, 933
EC_CAR, KP_CAR = 164, 334
EC_OBS, KP_OBS = 19, 46
KP_CAR_PRED = {42: 9, 43: 7, 44: 5}
KP_NONCAR_PRED = {42: 50, 43: 20, 44: 10}
EC_IDS = [f"ec{i:04d}.3" for i in range(N_EC)]
KP_IDS = [f"kp{i:04d}.3" for i in range(N_KP)]
JOINT_FIELDS = [
    "outer_fold", "seed", "species", "genome_id", "group_id",
    "carries_excluded_allele", "p_cazavi", "p_meropenem", "y_cazavi", "y_meropenem",
]
SUMMARY_FIELDS = [
    "outer_fold", "seed", "species", "threshold", "n_test_genomes", "n_carriers",
    "n_carriers_pred_R_S", "prop_carriers_pred_R_S", "n_all_pred_R_S",
    "prop_all_pred_R_S", "n_obs_both_labels", "n_obs_true_R_S",
]
OUT_NAMES = (
    "joint_summary_s42_filtered.csv", "rq5_3seed_summary.csv",
    "rq5_final_3seed.txt", "provenance_rq5_3seed.json",
)


def _write_csv(path: Path, fieldnames, rows) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _build_labels(path: Path, *, conflict: bool = False) -> None:
    rows = []
    for gid in EC_IDS + KP_IDS:
        species = "Escherichia coli" if gid.startswith("ec") else "Klebsiella pneumoniae"
        for drug in ("meropenem", "ceftazidime/avibactam"):
            rows.append({"genome_id": gid, "species": species, "drug": drug})
    if conflict:
        rows.append({"genome_id": "conflict.1", "species": "Escherichia coli", "drug": "meropenem"})
        rows.append({"genome_id": "conflict.1", "species": "Klebsiella pneumoniae", "drug": "meropenem"})
    _write_csv(path, ["genome_id", "species", "drug"], rows)


def _row(seed, species, gid, carries, p_cazavi, p_meropenem, y_cazavi, y_meropenem):
    return {
        "outer_fold": "random", "seed": seed, "species": species, "genome_id": gid,
        "group_id": gid, "carries_excluded_allele": carries, "p_cazavi": p_cazavi,
        "p_meropenem": p_meropenem, "y_cazavi": y_cazavi, "y_meropenem": y_meropenem,
    }


def _build_joint(
    path: Path, seed: int, *, double_head: bool, n_kp_car: int = KP_CAR,
    ghost_row: bool = False, bad_species_row: bool = False,
) -> None:
    rows = []
    for i, gid in enumerate(EC_IDS):
        carries = i < EC_CAR
        y = (0.0, 1.0) if i < EC_OBS else ("", "")
        rows.append(_row(seed, "Escherichia coli", gid, carries, 0.1, 0.9, *y))
        if double_head:
            rows.append(_row(seed, "Klebsiella pneumoniae", gid, carries, 0.95, 0.05, "", ""))
    car_used = noncar_used = 0
    for i, gid in enumerate(KP_IDS):
        carries = i < n_kp_car
        if carries and car_used < KP_CAR_PRED[seed]:
            pred = (0.9, 0.1)
            car_used += 1
        elif not carries and noncar_used < KP_NONCAR_PRED[seed]:
            pred = (0.9, 0.1)
            noncar_used += 1
        else:
            pred = (0.1, 0.9)
        y = (0.0, 1.0) if i < KP_OBS else ("", "")
        rows.append(_row(seed, "Klebsiella pneumoniae", gid, carries, pred[0], pred[1], *y))
        if double_head:
            rows.append(_row(seed, "Escherichia coli", gid, carries, 0.95, 0.05, "", ""))
    if ghost_row:
        rows.append(_row(seed, "Escherichia coli", "ghost.9", False, 0.1, 0.9, "", ""))
    if bad_species_row:
        rows.append(_row(seed, "Salmonella enterica", EC_IDS[0], False, 0.1, 0.9, "", ""))
    _write_csv(path, JOINT_FIELDS, rows)


def _expected_rows(seed: int, *, n_kp_car: int = KP_CAR) -> list[dict]:
    ec = {
        "outer_fold": "random", "seed": seed, "species": "Escherichia coli",
        "threshold": 0.5, "n_test_genomes": N_EC, "n_carriers": EC_CAR,
        "n_carriers_pred_R_S": 0, "prop_carriers_pred_R_S": 0.0,
        "n_all_pred_R_S": 0, "prop_all_pred_R_S": 0.0,
        "n_obs_both_labels": EC_OBS, "n_obs_true_R_S": 0,
    }
    n_all = KP_CAR_PRED[seed] + KP_NONCAR_PRED[seed]
    kp = {
        "outer_fold": "random", "seed": seed, "species": "Klebsiella pneumoniae",
        "threshold": 0.5, "n_test_genomes": N_KP, "n_carriers": n_kp_car,
        "n_carriers_pred_R_S": KP_CAR_PRED[seed],
        "prop_carriers_pred_R_S": KP_CAR_PRED[seed] / n_kp_car,
        "n_all_pred_R_S": n_all, "prop_all_pred_R_S": n_all / N_KP,
        "n_obs_both_labels": KP_OBS, "n_obs_true_R_S": 0,
    }
    return [ec, kp]


def _build_summary(path: Path, seed: int, *, n_kp_car: int = KP_CAR, corrupt: bool = False) -> None:
    rows = _expected_rows(seed, n_kp_car=n_kp_car)
    if corrupt:
        rows[1] = dict(rows[1], n_carriers_pred_R_S=999, prop_carriers_pred_R_S=0.999)
    _write_csv(path, SUMMARY_FIELDS, rows)


def _build_ft03(
    root: Path, *, n_kp_car: int = KP_CAR, ghost_row: bool = False,
    bad_species_row: bool = False, corrupt_summary_seed: int | None = None,
    conflict_labels: bool = False,
) -> tuple[Path, Path]:
    joint_dir = root / "ft03"
    labels = root / "labels.csv"
    _build_labels(labels, conflict=conflict_labels)
    for seed in SEEDS:
        sdir = joint_dir / f"s{seed}"
        _build_joint(
            sdir / JOINT_NAME, seed, double_head=(seed == 42), n_kp_car=n_kp_car,
            ghost_row=(ghost_row and seed == 43),
            bad_species_row=(bad_species_row and seed == 43),
        )
        _build_summary(
            sdir / SUMMARY_NAME, seed, n_kp_car=n_kp_car,
            corrupt=(corrupt_summary_seed == seed),
        )
    return joint_dir, labels


def _run(joint_dir: Path, labels: Path, out_dir: Path, *extra: str):
    cmd = [
        sys.executable, str(SCRIPT), "--joint-dir", str(joint_dir),
        "--labels", str(labels), "--out-dir", str(out_dir), *extra,
    ]
    return subprocess.run(cmd, capture_output=True, text=True)


def _read_csv(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _assert_close(got: str, want: float, tol: float = 1e-12) -> None:
    assert abs(float(got) - want) <= tol, f"{got!r} != {want!r}"


def _out_dir_snapshot(out_dir: Path) -> dict[str, str]:
    return {name: (out_dir / name).read_text(encoding="utf-8") for name in OUT_NAMES}


def test_three_seed_summary_and_txt(tmp_path: Path) -> None:
    joint_dir, labels = _build_ft03(tmp_path)
    out_dir = tmp_path / "rq5_3seed"
    res = _run(joint_dir, labels, out_dir)
    assert res.returncode == 0, res.stderr
    assert set(p.name for p in out_dir.iterdir()) == set(OUT_NAMES)

    rows = _read_csv(out_dir / "rq5_3seed_summary.csv")
    assert len(rows) == 6
    kp = {r["source"]: r for r in rows if r["species"] == "Klebsiella pneumoniae"}
    assert set(kp) == {"s42-filtered", "s43", "s44"}
    for seed, source in ((42, "s42-filtered"), (43, "s43"), (44, "s44")):
        row = kp[source]
        assert int(row["seed"]) == seed
        assert int(row["n_test_genomes"]) == N_KP
        assert int(row["n_carriers"]) == KP_CAR
        assert int(row["n_carriers_pred_R_S"]) == KP_CAR_PRED[seed]
        _assert_close(row["prop_carriers_pred_R_S"], KP_CAR_PRED[seed] / KP_CAR)
        assert int(row["n_all_pred_R_S"]) == KP_CAR_PRED[seed] + KP_NONCAR_PRED[seed]
        _assert_close(row["prop_all_pred_R_S"], (KP_CAR_PRED[seed] + KP_NONCAR_PRED[seed]) / N_KP)
        assert int(row["n_obs_both_labels"]) == KP_OBS
        assert int(row["n_obs_true_R_S"]) == 0
    ec = {r["source"]: r for r in rows if r["species"] == "Escherichia coli"}
    assert set(ec) == {"s42-filtered", "s43", "s44"}
    for row in ec.values():
        assert int(row["n_test_genomes"]) == N_EC
        assert int(row["n_carriers"]) == EC_CAR
        assert int(row["n_carriers_pred_R_S"]) == 0
        assert int(row["n_obs_both_labels"]) == EC_OBS
        assert int(row["n_obs_true_R_S"]) == 0

    txt = (out_dir / "rq5_final_3seed.txt").read_text(encoding="utf-8")
    assert "0.0210±0.0060" in txt
    assert "n_carrier=334/fold" in txt
    assert "Ec 0/19" in txt and "实测 Kp 0/46" in txt
    assert "s42-filtered=0.0269" in txt
    assert "s43=0.0210" in txt and "s44=0.0150" in txt

    prov = json.loads((out_dir / "provenance_rq5_3seed.json").read_text(encoding="utf-8"))
    assert set(prov["inputs_sha256"]) == {
        "labels_genome_drug.csv",
        *(f"s{s}/{JOINT_NAME}" for s in SEEDS),
        *(f"s{s}/{SUMMARY_NAME}" for s in SEEDS),
    }
    assert all(len(h) == 64 for h in prov["inputs_sha256"].values())
    assert prov["kp_prop_mean"] == pytest.approx(7 / KP_CAR, abs=1e-12)
    assert prov["kp_prop_std_ddof1"] == pytest.approx(2 / KP_CAR, abs=1e-12)
    assert "mean=" in res.stdout and "std_ddof1=" in res.stdout
    for source in ("s42-filtered", "s43", "s44"):
        assert source in res.stdout


def test_s42_double_head_rows_filtered(tmp_path: Path) -> None:
    joint_dir, labels = _build_ft03(tmp_path)
    out_dir = tmp_path / "rq5_3seed"
    res = _run(joint_dir, labels, out_dir)
    assert res.returncode == 0, res.stderr

    rows = {r["species"]: r for r in _read_csv(out_dir / "joint_summary_s42_filtered.csv")}
    assert {r["seed"] for r in rows.values()} == {"42"}
    kp = rows["Klebsiella pneumoniae"]
    assert int(kp["n_test_genomes"]) == N_KP  # 1922 before the filter
    assert int(kp["n_carriers"]) == KP_CAR    # 498 before the filter
    assert int(kp["n_carriers_pred_R_S"]) == KP_CAR_PRED[42]
    # wrong-head rows all predict R_S: leaking them would make this 59 + 989
    assert int(kp["n_all_pred_R_S"]) == KP_CAR_PRED[42] + KP_NONCAR_PRED[42]
    _assert_close(kp["prop_carriers_pred_R_S"], KP_CAR_PRED[42] / KP_CAR)
    ec = rows["Escherichia coli"]
    assert int(ec["n_test_genomes"]) == N_EC
    assert int(ec["n_carriers"]) == EC_CAR
    assert int(ec["n_all_pred_R_S"]) == 0

    prov = json.loads((out_dir / "provenance_rq5_3seed.json").read_text(encoding="utf-8"))
    filt = prov["filter_rows"]["s42-filtered"]
    assert filt["before"] == 2 * (N_EC + N_KP)
    assert filt["after"] == N_EC + N_KP
    assert filt["dropped_wrong_head"] == N_EC + N_KP
    assert filt["after_by_species"] == {"Escherichia coli": N_EC, "Klebsiella pneumoniae": N_KP}
    assert filt["carriers_by_species"] == {"Escherichia coli": EC_CAR, "Klebsiella pneumoniae": KP_CAR}
    for source in ("s43", "s44"):
        assert prov["filter_rows"][source]["dropped_wrong_head"] == 0
        assert prov["filter_rows"][source]["after"] == N_EC + N_KP


def test_s43_regression_mismatch_fails(tmp_path: Path) -> None:
    joint_dir, labels = _build_ft03(tmp_path, corrupt_summary_seed=43)
    out_dir = tmp_path / "rq5_3seed"
    res = _run(joint_dir, labels, out_dir)
    assert res.returncode != 0
    assert "regression" in res.stderr
    assert not out_dir.exists()


def test_missing_species_mapping_fails(tmp_path: Path) -> None:
    joint_dir, labels = _build_ft03(tmp_path, ghost_row=True)
    out_dir = tmp_path / "rq5_3seed"
    res = _run(joint_dir, labels, out_dir)
    assert res.returncode != 0
    assert "no species mapping" in res.stderr
    assert not out_dir.exists()


def test_wrong_n_carriers_fails(tmp_path: Path) -> None:
    joint_dir, labels = _build_ft03(tmp_path, n_kp_car=KP_CAR - 1)
    out_dir = tmp_path / "rq5_3seed"
    res = _run(joint_dir, labels, out_dir)
    assert res.returncode != 0
    assert "n_carriers" in res.stderr
    assert not out_dir.exists()


def test_unknown_species_row_fails(tmp_path: Path) -> None:
    joint_dir, labels = _build_ft03(tmp_path, bad_species_row=True)
    out_dir = tmp_path / "rq5_3seed"
    res = _run(joint_dir, labels, out_dir)
    assert res.returncode != 0
    assert "unknown species" in res.stderr
    assert not out_dir.exists()


def test_labels_conflicting_species_fails(tmp_path: Path) -> None:
    joint_dir, labels = _build_ft03(tmp_path, conflict_labels=True)
    out_dir = tmp_path / "rq5_3seed"
    res = _run(joint_dir, labels, out_dir)
    assert res.returncode != 0
    assert "conflicting species" in res.stderr
    assert not out_dir.exists()


def test_atomic_no_overwrite_and_idempotent_rerun(tmp_path: Path) -> None:
    joint_dir, labels = _build_ft03(tmp_path)
    out_dir = tmp_path / "rq5_3seed"
    res = _run(joint_dir, labels, out_dir)
    assert res.returncode == 0, res.stderr
    first = _out_dir_snapshot(out_dir)

    res2 = _run(joint_dir, labels, out_dir)
    assert res2.returncode == 0, res2.stderr
    assert _out_dir_snapshot(out_dir) == first

    res3 = _run(joint_dir, labels, out_dir, "--decimals", "2")
    assert res3.returncode != 0
    assert "refusing to overwrite" in res3.stderr
    assert _out_dir_snapshot(out_dir) == first

    txt_path = out_dir / "rq5_final_3seed.txt"
    txt_path.write_text(first["rq5_final_3seed.txt"] + "corrupted\n", encoding="utf-8")
    res4 = _run(joint_dir, labels, out_dir)
    assert res4.returncode != 0
    assert "refusing to overwrite" in res4.stderr
    assert txt_path.read_text(encoding="utf-8").endswith("corrupted\n")
    for name, text in first.items():
        if name != "rq5_final_3seed.txt":
            assert (out_dir / name).read_text(encoding="utf-8") == text
