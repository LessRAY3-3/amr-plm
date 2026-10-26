#!/usr/bin/env python
"""RQ5 3-seed evidence recovery: s42 double-head fix + s43/s44 regression guard.

The s42 joint table (``results/ft03/s42/joint_cazavi_meropenem_random.csv``) carries
two rows per genome (one per prediction head, 3844 = 2 x 1922 rows), so its
as-written summary diluted the Kp carrier proportion with out-of-domain rows.
This CLI rederives the joint summary with the ft03 formula
(``scripts/ft_03_multitask_ordinal.py`` joint block: ``JOINT_THRESHOLD = 0.5``,
pred R_S = ``p_cazavi >= 0.5 and p_meropenem < 0.5``, observed counts over rows
with both y labels) after applying one uniform filter to all three seeds:

    keep row.species == genome_species[genome_id]

``genome_species`` comes from ``data/processed/audit_v3/labels_genome_drug.csv``
(one species per genome; conflicting mappings fail). s43/s44 must rederive onto
their existing ``joint_summary_random.csv`` values (float tol 1e-12, integer
fields exact) — that regression check proves the formula did not drift.

Post-filter invariants, checked for every seed before anything is written
(violations exit non-zero with no output): Ec 989 / Kp 933 genomes,
Kp n_carriers=334, observed Ec 0/19 and Kp 0/46.

Outputs (default ``results/ft03/rq5_3seed``; ``rq5_final.txt`` is never touched):
``joint_summary_s42_filtered.csv``, ``rq5_3seed_summary.csv``,
``rq5_final_3seed.txt``, ``provenance_rq5_3seed.json`` (input sha256 + filter
before/after row counts). Writes are atomic and deterministic (no timestamps):
a rerun that would change an existing output file fails instead of
overwriting, identical content is left in place.

Stdlib only; tests drive it via subprocess CLI on synthetic tmp inputs.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SEEDS = (42, 43, 44)
REGRESSION_SEEDS = (43, 44)
JOINT_NAME = "joint_cazavi_meropenem_random.csv"
SUMMARY_NAME = "joint_summary_random.csv"
KNOWN_SPECIES = ("Escherichia coli", "Klebsiella pneumoniae")
KP = "Klebsiella pneumoniae"
EC = "Escherichia coli"
THRESHOLD = 0.5
FLOAT_TOL = 1e-12
EXPECTED_N_TEST = {EC: 989, KP: 933}
EXPECTED_KP_CARRIERS = 334
EXPECTED_OBS = {EC: (0, 19), KP: (0, 46)}
REQUIRED_JOINT_COLS = (
    "outer_fold", "seed", "species", "genome_id", "carries_excluded_allele",
    "p_cazavi", "p_meropenem", "y_cazavi", "y_meropenem",
)
SUMMARY_FIELDS = (
    "outer_fold", "seed", "species", "threshold", "n_test_genomes", "n_carriers",
    "n_carriers_pred_R_S", "prop_carriers_pred_R_S", "n_all_pred_R_S",
    "prop_all_pred_R_S", "n_obs_both_labels", "n_obs_true_R_S",
)
INT_FIELDS = {
    "seed", "n_test_genomes", "n_carriers", "n_carriers_pred_R_S",
    "n_all_pred_R_S", "n_obs_both_labels", "n_obs_true_R_S",
}
FLOAT_FIELDS = {"threshold", "prop_carriers_pred_R_S", "prop_all_pred_R_S"}
OUT_S42 = "joint_summary_s42_filtered.csv"
OUT_3SEED = "rq5_3seed_summary.csv"
OUT_TXT = "rq5_final_3seed.txt"
OUT_PROV = "provenance_rq5_3seed.json"
TRUE_TOKENS = {"true", "1"}
FALSE_TOKENS = {"false", "0"}


def _fail(msg: str):
    raise SystemExit(f"[rq5-3seed] {msg}")


def _read_rows(path: Path) -> list[dict]:
    if not path.is_file():
        _fail(f"missing input: {path}")
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _rel_or_abs(path: Path) -> str:
    resolved = path.resolve()
    try:
        return str(resolved.relative_to(REPO))
    except ValueError:
        return str(resolved)


def _parse_bool(raw: str | None, where: str) -> bool:
    token = (raw or "").strip().lower()
    if token in TRUE_TOKENS:
        return True
    if token in FALSE_TOKENS:
        return False
    _fail(f"{where}: bad boolean {raw!r}")


def _parse_float(raw: str | None, where: str, field: str, required: bool):
    text = (raw or "").strip()
    if not text:
        if required:
            _fail(f"{where}: missing numeric field {field}")
        return None
    try:
        value = float(text)
    except ValueError:
        _fail(f"{where}: bad numeric field {field}={raw!r}")
    if not math.isfinite(value):
        _fail(f"{where}: non-finite numeric field {field}={raw!r}")
    return value


def _load_genome_species(labels_path: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    for i, row in enumerate(_read_rows(labels_path), start=2):
        where = f"{labels_path}:{i}"
        gid = (row.get("genome_id") or "").strip()
        sp = (row.get("species") or "").strip()
        if not gid or not sp:
            _fail(f"{where}: empty genome_id/species in labels")
        prev = mapping.get(gid)
        if prev is not None and prev != sp:
            _fail(f"conflicting species for genome {gid} in labels: {prev!r} vs {sp!r}")
        mapping[gid] = sp
    return mapping


def _load_joint(path: Path, seed: int, genome_species: dict[str, str]):
    rows = _read_rows(path)
    if not rows:
        _fail(f"{path}: empty joint table")
    missing = [c for c in REQUIRED_JOINT_COLS if c not in rows[0]]
    if missing:
        _fail(f"{path}: missing joint columns {missing}")
    kept: list[dict] = []
    dropped: list[dict] = []
    seen: set[tuple[str, str]] = set()
    outer_folds: set[str] = set()
    for i, raw in enumerate(rows, start=2):
        where = f"{path}:{i}"
        gid = (raw.get("genome_id") or "").strip()
        sp = (raw.get("species") or "").strip()
        outer_fold = (raw.get("outer_fold") or "").strip()
        if not gid or not sp or not outer_fold:
            _fail(f"{where}: empty genome_id/species/outer_fold")
        try:
            row_seed = int((raw.get("seed") or "").strip())
        except ValueError:
            _fail(f"{where}: bad seed {raw.get('seed')!r}")
        if row_seed != seed:
            _fail(f"{where}: seed {row_seed} does not match s{seed} inputs")
        if gid not in genome_species:
            _fail(f"{where}: no species mapping for genome {gid}")
        map_sp = genome_species[gid]
        if sp not in KNOWN_SPECIES:
            _fail(f"{where}: unknown species {sp!r} for genome {gid}")
        if map_sp not in KNOWN_SPECIES:
            _fail(f"{where}: genome {gid} maps to unknown species {map_sp!r}")
        key = (gid, sp)
        if key in seen:
            _fail(f"{where}: duplicate joint row for genome {gid} species {sp}")
        seen.add(key)
        rec = {
            "outer_fold": outer_fold, "seed": row_seed, "species": sp,
            "genome_id": gid,
            "carries_excluded_allele": _parse_bool(raw.get("carries_excluded_allele"), where),
            "p_cazavi": _parse_float(raw.get("p_cazavi"), where, "p_cazavi", True),
            "p_meropenem": _parse_float(raw.get("p_meropenem"), where, "p_meropenem", True),
            "y_cazavi": _parse_float(raw.get("y_cazavi"), where, "y_cazavi", False),
            "y_meropenem": _parse_float(raw.get("y_meropenem"), where, "y_meropenem", False),
        }
        (kept if sp == map_sp else dropped).append(rec)
        outer_folds.add(outer_fold)
    if len(outer_folds) != 1:
        _fail(f"{path}: multiple outer_fold values {sorted(outer_folds)}")
    return kept, dropped, outer_folds.pop()


def _derive_summary(outer_fold: str, seed: int, kept: list[dict]) -> list[dict]:
    out: list[dict] = []
    for sp in sorted({r["species"] for r in kept}):
        group = [r for r in kept if r["species"] == sp]
        pred_rs = [
            r["p_cazavi"] >= THRESHOLD and r["p_meropenem"] < THRESHOLD for r in group
        ]
        car_flags = [r["carries_excluded_allele"] for r in group]
        n_car = sum(car_flags)
        n_car_pred = sum(p for p, c in zip(pred_rs, car_flags) if c)
        n_all_pred = sum(pred_rs)
        obs = [r for r in group if r["y_cazavi"] is not None and r["y_meropenem"] is not None]
        n_obs_rs = sum(
            1 for r in obs if r["y_cazavi"] >= THRESHOLD and r["y_meropenem"] < THRESHOLD
        )
        out.append({
            "outer_fold": outer_fold, "seed": seed, "species": sp,
            "threshold": THRESHOLD,
            "n_test_genomes": len(group),
            "n_carriers": n_car,
            "n_carriers_pred_R_S": n_car_pred,
            "prop_carriers_pred_R_S": (n_car_pred / n_car) if n_car else float("nan"),
            "n_all_pred_R_S": n_all_pred,
            "prop_all_pred_R_S": n_all_pred / len(group),
            "n_obs_both_labels": len(obs),
            "n_obs_true_R_S": n_obs_rs,
        })
    return out


def _check_invariants(label: str, summary_rows: list[dict], ec_carriers: dict[int, int]):
    by_sp = {r["species"]: r for r in summary_rows}
    if set(by_sp) != set(KNOWN_SPECIES):
        _fail(f"{label}: expected both {KNOWN_SPECIES} after filtering, got {sorted(by_sp)}")
    for sp in KNOWN_SPECIES:
        got = by_sp[sp]["n_test_genomes"]
        if got != EXPECTED_N_TEST[sp]:
            _fail(f"{label}: {sp} n_test_genomes={got} != {EXPECTED_N_TEST[sp]} after species filter")
    kp_n_car = by_sp[KP]["n_carriers"]
    if kp_n_car != EXPECTED_KP_CARRIERS:
        _fail(f"{label}: Kp n_carriers={kp_n_car} != {EXPECTED_KP_CARRIERS}")
    seed = by_sp[KP]["seed"]
    ec_n_car = by_sp[EC]["n_carriers"]
    if seed in ec_carriers and ec_carriers[seed] != ec_n_car:
        _fail(f"{label}: Ec n_carriers {ec_n_car} disagrees across seeds")
    ec_carriers[seed] = ec_n_car
    for sp, (exp_rs, exp_both) in EXPECTED_OBS.items():
        row = by_sp[sp]
        got = (row["n_obs_true_R_S"], row["n_obs_both_labels"])
        if got != (exp_rs, exp_both):
            _fail(f"{label}: {sp} observed {got[0]}/{got[1]} != {exp_rs}/{exp_both}")


def _regression_check(seed: int, summary_path: Path, rederived: list[dict]):
    existing = _read_rows(summary_path)
    if not existing:
        _fail(f"regression: {summary_path} is empty")
    if len(existing) != len(rederived):
        _fail(
            f"regression: seed {seed} row count {len(existing)} != rederived {len(rederived)}"
        )
    by_sp = {r["species"]: r for r in existing}
    for new in rederived:
        sp = new["species"]
        old = by_sp.get(sp)
        if old is None:
            _fail(f"regression: seed {seed} missing species {sp!r} in {summary_path}")
        for field in SUMMARY_FIELDS:
            if field in INT_FIELDS:
                try:
                    old_v = int(float((old.get(field) or "").strip()))
                except ValueError:
                    _fail(f"regression: seed {seed} {sp} {field} unreadable {old.get(field)!r}")
                if old_v != new[field]:
                    _fail(
                        f"regression: seed {seed} {sp} {field} existing={old_v} "
                        f"rederived={new[field]} (integers exact)"
                    )
            elif field in FLOAT_FIELDS:
                try:
                    old_v = float((old.get(field) or "").strip())
                except ValueError:
                    _fail(f"regression: seed {seed} {sp} {field} unreadable {old.get(field)!r}")
                new_v = float(new[field])
                if not math.isfinite(old_v) or not math.isfinite(new_v):
                    if math.isfinite(old_v) != math.isfinite(new_v):
                        _fail(
                            f"regression: seed {seed} {sp} {field} existing={old_v!r} "
                            f"rederived={new_v!r}"
                        )
                elif abs(old_v - new_v) > FLOAT_TOL:
                    _fail(
                        f"regression: seed {seed} {sp} {field} existing={old_v!r} "
                        f"rederived={new_v!r} (tol {FLOAT_TOL})"
                    )
            else:
                if (old.get(field) or "").strip() != str(new[field]):
                    _fail(
                        f"regression: seed {seed} {sp} {field} existing={old.get(field)!r} "
                        f"rederived={new[field]!r}"
                    )


def _cell(value):
    if isinstance(value, bool):
        return "True" if value else "False"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return repr(value) if math.isfinite(value) else ""
    return value


def _csv_text(fieldnames: list[str], rows: list[dict]) -> str:
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=fieldnames, lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: _cell(row[k]) for k in fieldnames})
    return buf.getvalue()


def _write_atomic(path: Path, text: str) -> None:
    fd, tmp_name = tempfile.mkstemp(dir=str(path.parent), prefix=path.name + ".", suffix=".tmp")
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as fh:
            fh.write(text)
        os.chmod(tmp, 0o644)
        os.replace(tmp, path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def _stage_outputs(out_dir: Path, outputs: dict[str, str]) -> set[str]:
    """Atomically write outputs; return which names were rewritten (identical kept)."""
    if out_dir.exists() and not out_dir.is_dir():
        _fail(f"--out-dir is not a directory: {out_dir}")
    for name, text in outputs.items():
        path = out_dir / name
        if not path.exists():
            continue
        if not path.is_file():
            _fail(f"refusing to overwrite non-file output path: {path}")
        if path.read_text(encoding="utf-8") != text:
            _fail(f"refusing to overwrite differing output: {path}")
    out_dir.mkdir(parents=True, exist_ok=True)
    written: set[str] = set()
    for name, text in outputs.items():
        path = out_dir / name
        if path.exists():
            continue
        _write_atomic(path, text)
        written.add(name)
    return written


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--joint-dir", type=Path, default=REPO / "results" / "ft03",
        help="dir containing s42/ s43/ s44/ joint tables + summaries",
    )
    parser.add_argument(
        "--labels", type=Path,
        default=REPO / "data" / "processed" / "audit_v3" / "labels_genome_drug.csv",
        help="labels csv providing genome_id -> species",
    )
    parser.add_argument(
        "--out-dir", type=Path, default=REPO / "results" / "ft03" / "rq5_3seed",
        help="output directory (rq5_final.txt and existing results are never touched)",
    )
    parser.add_argument("--decimals", type=int, default=4)
    args = parser.parse_args()
    if args.decimals < 0:
        _fail("--decimals must be >= 0")

    inputs: dict[str, Path] = {"labels_genome_drug.csv": args.labels}
    for seed in SEEDS:
        seed_dir = args.joint_dir / f"s{seed}"
        inputs[f"s{seed}/{JOINT_NAME}"] = seed_dir / JOINT_NAME
        inputs[f"s{seed}/{SUMMARY_NAME}"] = seed_dir / SUMMARY_NAME

    genome_species = _load_genome_species(inputs["labels_genome_drug.csv"])

    summaries: dict[str, list[dict]] = {}
    seed_labels = {42: "s42-filtered", 43: "s43", 44: "s44"}
    filter_rows: dict[str, dict] = {}
    ec_carriers: dict[int, int] = {}
    outer_folds: set[str] = set()
    for seed in SEEDS:
        label = seed_labels[seed]
        joint_path = inputs[f"s{seed}/{JOINT_NAME}"]
        kept, dropped, outer_fold = _load_joint(joint_path, seed, genome_species)
        outer_folds.add(outer_fold)
        summary_rows = _derive_summary(outer_fold, seed, kept)
        summaries[label] = summary_rows
        _check_invariants(label, summary_rows, ec_carriers)
        filter_rows[label] = {
            "before": len(kept) + len(dropped),
            "after": len(kept),
            "dropped_wrong_head": len(dropped),
            "after_by_species": {
                r["species"]: r["n_test_genomes"] for r in summary_rows
            },
            "carriers_by_species": {r["species"]: r["n_carriers"] for r in summary_rows},
        }
        ec_n = next(r for r in summary_rows if r["species"] == EC)["n_test_genomes"]
        kp_n = next(r for r in summary_rows if r["species"] == KP)["n_test_genomes"]
        kp_prop = next(r for r in summary_rows if r["species"] == KP)["prop_carriers_pred_R_S"]
        print(
            f"[rq5-3seed] {label}: rows {filter_rows[label]['before']} -> {len(kept)} "
            f"(dropped {len(dropped)} wrong-head); Kp prop={kp_prop:.{args.decimals}f} "
            f"n_carriers=334 Ec{ec_n}/Kp{kp_n}",
            flush=True,
        )
    if len(outer_folds) != 1:
        _fail(f"outer_fold disagrees across seeds: {sorted(outer_folds)}")
    outer_fold = outer_folds.pop()

    for seed in REGRESSION_SEEDS:
        _regression_check(seed, inputs[f"s{seed}/{SUMMARY_NAME}"], summaries[seed_labels[seed]])
    print(
        "[rq5-3seed] regression: s43/s44 rederived summaries match "
        f"{SUMMARY_NAME} (float tol {FLOAT_TOL}, integers exact)",
        flush=True,
    )

    props = [
        next(r for r in summaries[seed_labels[s]] if r["species"] == KP)["prop_carriers_pred_R_S"]
        for s in SEEDS
    ]
    mean = sum(props) / len(props)
    std = math.sqrt(sum((p - mean) ** 2 for p in props) / (len(props) - 1))
    d = args.decimals
    ec_obs = next(r for r in summaries[seed_labels[43]] if r["species"] == EC)
    kp_obs = next(r for r in summaries[seed_labels[43]] if r["species"] == KP)

    s42_rows = summaries["s42-filtered"]
    three_rows = []
    for label in ("s42-filtered", "s43", "s44"):
        for row in summaries[label]:
            out_row = {"source": label}
            out_row.update(row)
            three_rows.append(out_row)

    txt = (
        f"Kp {mean:.{d}f}±{std:.{d}f}"
        f"（s42-filtered/s43/s44 三 seed 口径，n_carrier=334/fold）；"
        f"Ec {ec_obs['n_obs_true_R_S']}/{ec_obs['n_obs_both_labels']}；"
        f"实测 Kp {kp_obs['n_obs_true_R_S']}/{kp_obs['n_obs_both_labels']}\n"
        f"per-seed Kp prop："
        + "；".join(
            f"{seed_labels[s]}={props[i]:.{d}f}"
            f"（n_carrier=334，Ec{EXPECTED_N_TEST[EC]}/Kp{EXPECTED_N_TEST[KP]}）"
            for i, s in enumerate(SEEDS)
        )
        + "\n"
    )

    output_bodies = {
        OUT_S42: _csv_text(list(SUMMARY_FIELDS), s42_rows),
        OUT_3SEED: _csv_text(["source", *SUMMARY_FIELDS], three_rows),
        OUT_TXT: txt,
    }
    provenance = {
        "script": "scripts/rv02b_rq5_3seed.py",
        "purpose": (
            "RQ5 3-seed recovery: s42 double-head joint rows filtered by "
            "row.species == genome_species[genome_id]; s43/s44 regression-verified rederivation"
        ),
        "seeds": list(SEEDS),
        "regression_seeds": list(REGRESSION_SEEDS),
        "outer_fold": outer_fold,
        "formula": {
            "source": "scripts/ft_03_multitask_ordinal.py joint summary block",
            "threshold": THRESHOLD,
            "pred_R_S": "p_cazavi >= 0.5 and p_meropenem < 0.5",
            "observed": (
                "rows with both y labels non-null; "
                "true_R_S = y_cazavi >= 0.5 and y_meropenem < 0.5"
            ),
            "filter": "keep row.species == genome_species[genome_id]",
            "genome_species_source": _rel_or_abs(args.labels),
        },
        "expected_invariants": {
            "n_test_genomes": EXPECTED_N_TEST,
            "kp_n_carriers": EXPECTED_KP_CARRIERS,
            "observed": {sp: list(v) for sp, v in EXPECTED_OBS.items()},
        },
        "filter_rows": filter_rows,
        "kp_prop_per_seed": {
            seed_labels[s]: props[i] for i, s in enumerate(SEEDS)
        },
        "kp_prop_mean": mean,
        "kp_prop_std_ddof1": std,
        "decimals": args.decimals,
        "regression_float_tol": FLOAT_TOL,
        "inputs_sha256": {
            key: _sha256_file(path) for key, path in inputs.items()
        },
        "outputs_sha256": {
            name: hashlib.sha256(text.encode("utf-8")).hexdigest()
            for name, text in output_bodies.items()
        },
    }
    outputs = dict(output_bodies)
    outputs[OUT_PROV] = json.dumps(provenance, indent=2, ensure_ascii=False) + "\n"

    written = _stage_outputs(args.out_dir, outputs)

    print(f"[rq5-3seed] Kp 3-seed mean={mean:.{d}f} std_ddof1={std:.{d}f}", flush=True)
    print(f"[rq5-3seed] raw mean={mean!r} std_ddof1={std!r}", flush=True)
    for name in (OUT_S42, OUT_3SEED, OUT_TXT, OUT_PROV):
        action = "wrote" if name in written else "kept (identical)"
        print(f"[rq5-3seed] {action} {args.out_dir / name}", flush=True)


if __name__ == "__main__":
    main()
