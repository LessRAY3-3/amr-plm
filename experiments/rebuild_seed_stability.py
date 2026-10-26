#!/usr/bin/env python3
"""Rebuild the 8-seed flip-stability verdict (historical headline: 9/10) from
the actual seed-run metrics files.

Historical claim (LOG 2026-10-24 "外推区增量深度包收官" and
results/embed_baseline/family_seed_stability.md): the G2 family-fold strict
flips (严格翻盘 = delta_ci_lo > 0, grouped paired bootstrap B=10,000) computed
from the 3-seed run (seeds 42,43,44) and the 8-seed run (seeds 42..49) overlap
in 9 of the 10 3-seed flips ("9/10 stable", 1 lost, 1 gained).

Reproducible unit: the 8-seed verification never persisted per-genome scores
(the paired-delta pipeline re-fits the presence side in-run and stores metrics
only; see the presence_note in the run provenance). The actual seed files are
therefore the two seed-set metrics CSVs plus their JSON provenance sidecars:

  3-seed  results/embed_baseline/paired_delta_vs_presence_family.csv(.json)
  8-seed  results/embed_baseline/paired_delta_vs_presence_family_seed8.csv(.json)

This script recomputes the flip sets, the 9/10 intersection and the per-cell
verdicts from those CSVs (rule: flip iff delta_ci_lo > 0 on status=OK rows).
It never back-derives anything from the 9/10 headline: the historical counts
appear only as optional claim-check targets (--expect-*), and the output is
always computed from the inputs. With --no-claim-check they are not consulted.

Fail-closed contract: any missing input (metrics CSV or provenance sidecar),
unpaired cell keys, non-finite metric, inconsistent labels_sha256, or a seed
declaration that is not exactly 3 seeds / 8 seeds with run3 ⊂ run8, aborts with
exit code 2, a report naming the missing/invalid inputs and the exact recovery
commands, and no output artifact written. Outputs are atomic and never
overwrite files under results/; default output lives under tmp/.

Usage (repo root):
  .venv/bin/python experiments/rebuild_seed_stability.py
  .venv/bin/python experiments/rebuild_seed_stability.py --out tmp/seed_stability.csv
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEFAULT_METRICS_3 = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
DEFAULT_METRICS_8 = REPO / "results/embed_baseline/paired_delta_vs_presence_family_seed8.csv"
DEFAULT_PROVENANCE_3 = REPO / "results/embed_baseline/paired_delta_vs_presence_family.json"
DEFAULT_PROVENANCE_8 = REPO / "results/embed_baseline/paired_delta_vs_presence_family_seed8.json"
DEFAULT_OUT_DIR = REPO / "tmp" / "rebuild_seed_stability"

RULE = "strict flip iff delta_ci_lo > 0 (grouped paired bootstrap CI, B=10000)"
METRICS_COLUMNS = (
    "split", "species", "drug", "labels_sha256", "model",
    "auroc_presence", "delta_auroc", "delta_ci_lo", "delta_ci_hi", "status",
)
EXPECT_OK_ROWS = 24  # 8 Ec drugs x 3 models on the family fold
EXPECT_SEEDS_3 = 3
EXPECT_SEEDS_8 = 8

# Claim-check targets copied from the historical headline; validation only.
CLAIM_FLIPS_3 = 10
CLAIM_FLIPS_8 = 10
CLAIM_STABLE = 9

REFERENCE_ATOL = 1e-12


class RebuildError(Exception):
    """Input validation / output safety failure (fail-closed)."""


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _require_file(path: Path, role: str) -> Path:
    if not path.is_file():
        raise RebuildError(f"missing required input ({role}): {path}")
    return path


def _finite(value: str, path: Path, row_id: str, column: str) -> float:
    try:
        v = float(value)
    except (TypeError, ValueError) as exc:
        raise RebuildError(f"{path}: non-numeric {column}={value!r} at {row_id}") from exc
    if not math.isfinite(v):
        raise RebuildError(f"{path}: non-finite {column}={value!r} at {row_id}")
    return v


def load_metrics(path: Path, label: str, expect_ok_rows: int) -> tuple[dict, str]:
    """One row per (species, drug, model) for status=OK family cells."""
    _require_file(path, f"{label} metrics")
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        missing = [c for c in METRICS_COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            raise RebuildError(f"{path}: missing required columns {missing}")
        rows = list(reader)
    label_shas = {r["labels_sha256"] for r in rows if r["labels_sha256"]}
    if len(label_shas) != 1:
        raise RebuildError(f"{path}: expected exactly one labels_sha256, got {sorted(label_shas)}")
    ok: dict[tuple[str, str, str], dict] = {}
    for r in rows:
        if r["status"] != "OK":
            continue
        key = (r["species"], r["drug"], r["model"])
        if key in ok:
            raise RebuildError(f"{path}: duplicate OK row for {key}")
        ok[key] = {
            "species": key[0],
            "drug": key[1],
            "model": key[2],
            "auroc_presence": _finite(r["auroc_presence"], path, str(key), "auroc_presence"),
            "delta_auroc": _finite(r["delta_auroc"], path, str(key), "delta_auroc"),
            "delta_ci_lo": _finite(r["delta_ci_lo"], path, str(key), "delta_ci_lo"),
            "delta_ci_hi": _finite(r["delta_ci_hi"], path, str(key), "delta_ci_hi"),
        }
    if len(ok) != expect_ok_rows:
        raise RebuildError(f"{path}: expected {expect_ok_rows} OK rows, found {len(ok)}")
    return ok, label_shas.pop()


def is_flip(row: dict) -> bool:
    """Documented judgment rule (family_seed_stability.md 判据 line)."""
    return row["delta_ci_lo"] > 0.0


def compare_runs(rows3: dict, rows8: dict) -> dict:
    """Pairwise 3-seed vs 8-seed flip comparison; all counts computed here."""
    keys3, keys8 = set(rows3), set(rows8)
    if keys3 != keys8:
        raise RebuildError(
            "cell keys do not pair between runs: "
            f"only-3seed {sorted(keys3 - keys8)} only-8seed {sorted(keys8 - keys3)}")
    flips3 = {k for k in keys3 if is_flip(rows3[k])}
    flips8 = {k for k in keys3 if is_flip(rows8[k])}
    stable = flips3 & flips8
    lost = sorted(flips3 - flips8)
    gained = sorted(flips8 - flips3)
    cells = []
    for key in sorted(keys3):
        r3, r8 = rows3[key], rows8[key]
        f3, f8 = is_flip(r3), is_flip(r8)
        cells.append({
            "species": key[0], "drug": key[1], "model": key[2],
            "delta_run3": r3["delta_auroc"], "ci_lo_run3": r3["delta_ci_lo"],
            "ci_hi_run3": r3["delta_ci_hi"], "flip_run3": f3,
            "delta_run8": r8["delta_auroc"], "ci_lo_run8": r8["delta_ci_lo"],
            "ci_hi_run8": r8["delta_ci_hi"], "flip_run8": f8,
            "delta_drift": r8["delta_auroc"] - r3["delta_auroc"],
            "verdict": "" if f3 == f8 else ("lost" if f3 else "gained"),
        })
    return {
        "rule": RULE,
        "n_cells": len(keys3),
        "flips_run3": len(flips3),
        "flips_run8": len(flips8),
        "stable": len(stable),
        "lost": lost,
        "gained": gained,
        "cells": cells,
    }


def load_sidecar(path: Path, label: str) -> dict:
    _require_file(path, f"{label} provenance sidecar")
    try:
        return json.loads(path.read_text())
    except json.JSONDecodeError as exc:
        raise RebuildError(f"{path}: invalid JSON provenance") from exc


def parse_seeds(prov: dict, path: Path, label: str) -> list[int]:
    raw = prov.get("seeds")
    try:
        seeds = [int(s) for s in str(raw).split(",") if str(s).strip() != ""]
    except ValueError as exc:
        raise RebuildError(f"{path}: unparsable seeds {raw!r}") from exc
    if not seeds:
        raise RebuildError(f"{path}: empty seeds declaration")
    if len(set(seeds)) != len(seeds):
        raise RebuildError(f"{path}: duplicate seeds in {raw!r}")
    if label == "run3" and len(seeds) != EXPECT_SEEDS_3:
        raise RebuildError(f"{path}: expected {EXPECT_SEEDS_3} seeds, got {raw!r}")
    if label == "run8" and len(seeds) != EXPECT_SEEDS_8:
        raise RebuildError(f"{path}: expected {EXPECT_SEEDS_8} seeds, got {raw!r}")
    return seeds


def check_provenance(prov3: dict, prov8: dict, path3: Path, path8: Path,
                     labels_sha: str) -> dict:
    for path, prov in ((path3, prov3), (path8, prov8)):
        if prov.get("labels_sha256") != labels_sha:
            raise RebuildError(
                f"{path}: labels_sha256 {prov.get('labels_sha256')!r} != metrics {labels_sha!r}")
    seeds3 = parse_seeds(prov3, path3, "run3")
    seeds8 = parse_seeds(prov8, path8, "run8")
    if not set(seeds3) < set(seeds8):
        raise RebuildError(
            f"3-seed set {seeds3} is not a strict subset of 8-seed set {seeds8}")
    boot3, boot8 = prov3.get("n_boot"), prov8.get("n_boot")
    if boot3 != boot8:
        raise RebuildError(f"n_boot mismatch between provenance sidecars: {boot3} vs {boot8}")
    return {
        "seeds_run3": seeds3,
        "seeds_run8": seeds8,
        "n_boot": boot3,
        "features_sha256_run3": prov3.get("features_sha256"),
        "features_sha256_run8": prov8.get("features_sha256"),
    }


def recovery_commands(missing: list[tuple[str, Path]]) -> str:
    lines = ["missing/invalid inputs (fail-closed, nothing written):"]
    for role, path in missing:
        lines.append(f"  - {role}: {path}")
    lines += [
        "",
        "recovery options (run tonight, machine win4070 per LOG 署名):",
        "  1) copy the 8-seed provenance sidecar that scripts/21_g2_paired_delta.py",
        "     wrote next to the CSV on win4070 (preferred, minutes):",
        "       scp win4070:~/amr-plm/results/embed_baseline/"
        "paired_delta_vs_presence_family_seed8.json results/embed_baseline/",
        "     and confirm the CSV sha256 matches the m4air copy:",
        "       shasum -a 256 results/embed_baseline/paired_delta_vs_presence_family_seed8.csv",
        "  2) or fully re-run the 8-seed evaluation (~24 min CPU on win4070):",
        "       cd ~/amr-plm && ~/miniforge3/envs/amr/bin/python scripts/21_g2_paired_delta.py \\",
        "         --splits family --models logreg,rf,xgb \\",
        "         --seeds 42,43,44,45,46,47,48,49 \\",
        "         --out results/embed_baseline/paired_delta_vs_presence_family_seed8.csv",
        "     (writes the .json provenance sidecar alongside; requires",
        "      results/embeddings/genome_features_esmc600m.npz sha256 83d7d9c2…77735,",
        "      data/processed/audit_v3/labels_genome_drug.csv sha256 38a5a4f6…ffa2e,",
        "      data/processed/audit_v3/gene_inventory.csv sha256 0b8a4f4b…dec3b,",
        "      data/processed/splits/family.npz)",
        "note: per-genome predictions were never persisted by the paired-delta",
        "pipeline (presence side re-fit in-run), so metrics-CSV level is the finest",
        "reproducible granularity of the historical 9/10 comparison.",
    ]
    return "\n".join(lines)


def render_csv(cells: list[dict]) -> str:
    from io import StringIO

    cols = ["species", "drug", "model", "delta_run3", "ci_lo_run3", "ci_hi_run3",
            "flip_run3", "delta_run8", "ci_lo_run8", "ci_hi_run8", "flip_run8",
            "delta_drift", "verdict"]
    buf = StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(cols)
    for c in cells:
        writer.writerow([
            c["species"], c["drug"], c["model"],
            repr(c["delta_run3"]), repr(c["ci_lo_run3"]), repr(c["ci_hi_run3"]),
            "Y" if c["flip_run3"] else "-",
            repr(c["delta_run8"]), repr(c["ci_lo_run8"]), repr(c["ci_hi_run8"]),
            "Y" if c["flip_run8"] else "-",
            repr(c["delta_drift"]), c["verdict"],
        ])
    return buf.getvalue()


def check_out_path(path: Path, force: bool) -> None:
    resolved = path.resolve()
    if "results" in resolved.parts and resolved.exists():
        raise RebuildError(f"refusing to overwrite existing results artifact: {path}")
    if resolved.exists() and not force:
        raise RebuildError(f"output exists (pass --force to replace): {path}")


def atomic_write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=str(path.parent), prefix=path.name + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", newline="") as fh:
            fh.write(text)
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--metrics-3", type=Path, default=DEFAULT_METRICS_3)
    ap.add_argument("--metrics-8", type=Path, default=DEFAULT_METRICS_8)
    ap.add_argument("--provenance-3", type=Path, default=DEFAULT_PROVENANCE_3)
    ap.add_argument("--provenance-8", type=Path, default=DEFAULT_PROVENANCE_8)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT_DIR / "seed_stability_rebuild.csv")
    ap.add_argument("--force", action="store_true",
                    help="replace an existing non-results output file")
    ap.add_argument("--no-claim-check", action="store_true",
                    help="skip comparing computed counts to the historical headline")
    ap.add_argument("--expect-flips3", type=int, default=CLAIM_FLIPS_3)
    ap.add_argument("--expect-flips8", type=int, default=CLAIM_FLIPS_8)
    ap.add_argument("--expect-stable", type=int, default=CLAIM_STABLE)
    args = ap.parse_args(argv)

    inputs = [
        ("3-seed metrics", args.metrics_3),
        ("8-seed metrics", args.metrics_8),
        ("3-seed provenance", args.provenance_3),
        ("8-seed provenance", args.provenance_8),
    ]
    missing = [(role, path) for role, path in inputs if not path.is_file()]
    comparison = None
    labels_sha = None
    seed_info = None
    error = None
    try:
        rows3, labels_sha = load_metrics(args.metrics_3, "3-seed", EXPECT_OK_ROWS)
        rows8, sha8 = load_metrics(args.metrics_8, "8-seed", EXPECT_OK_ROWS)
        if labels_sha != sha8:
            raise RebuildError(f"labels_sha256 mismatch between runs: {labels_sha} vs {sha8}")
        comparison = compare_runs(rows3, rows8)
        if not missing:
            prov3 = load_sidecar(args.provenance_3, "3-seed")
            prov8 = load_sidecar(args.provenance_8, "8-seed")
            seed_info = check_provenance(
                prov3, prov8, args.provenance_3, args.provenance_8, labels_sha)
    except RebuildError as exc:
        error = exc

    if error is not None or missing or seed_info is None:
        print("[rebuild_seed_stability] FAIL-CLOSED (exit 2)", file=sys.stderr)
        if missing:
            print(recovery_commands(missing), file=sys.stderr)
        if error is not None:
            print(f"validation error: {error}", file=sys.stderr)
            if not missing:
                print(recovery_commands([]), file=sys.stderr)
        if comparison is not None:
            print("", file=sys.stderr)
            print("UNVERIFIED comparison computed from available metrics CSVs "
                  "(evidence incomplete — do not cite as verified):", file=sys.stderr)
            print(f"  flips_run3={comparison['flips_run3']} "
                  f"flips_run8={comparison['flips_run8']} "
                  f"stable={comparison['stable']} "
                  f"lost={[list(k) for k in comparison['lost']]} "
                  f"gained={[list(k) for k in comparison['gained']]}", file=sys.stderr)
        return 2

    if not args.no_claim_check:
        mismatches = []
        if comparison["flips_run3"] != args.expect_flips3:
            mismatches.append(f"flips_run3 computed={comparison['flips_run3']} "
                              f"claim={args.expect_flips3}")
        if comparison["flips_run8"] != args.expect_flips8:
            mismatches.append(f"flips_run8 computed={comparison['flips_run8']} "
                              f"claim={args.expect_flips8}")
        if comparison["stable"] != args.expect_stable:
            mismatches.append(f"stable computed={comparison['stable']} "
                              f"claim={args.expect_stable}")
        if mismatches:
            print("[rebuild_seed_stability] FAIL-CLOSED: computed counts differ from "
                  "the historical claim targets:", file=sys.stderr)
            for line in mismatches:
                print(f"  {line}", file=sys.stderr)
            print("  (nothing back-derived from the 9/10 headline; the claim targets "
                  "are validation only — re-check the inputs or pass --no-claim-check)",
                  file=sys.stderr)
            return 2

    provenance = {
        "script": "experiments/rebuild_seed_stability.py",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "rule": RULE,
        "inputs": [
            {"role": role, "path": str(path), "sha256": sha256_file(path)}
            for role, path in inputs
        ],
        "labels_sha256": labels_sha,
        "seeds": {"run3": seed_info["seeds_run3"], "run8": seed_info["seeds_run8"]},
        "n_boot": seed_info["n_boot"],
        "features_sha256": {
            "run3": seed_info["features_sha256_run3"],
            "run8": seed_info["features_sha256_run8"],
        },
        "counts": {
            "n_cells": comparison["n_cells"],
            "flips_run3": comparison["flips_run3"],
            "flips_run8": comparison["flips_run8"],
            "stable": comparison["stable"],
            "lost": [list(k) for k in comparison["lost"]],
            "gained": [list(k) for k in comparison["gained"]],
        },
        "claim_check": None if args.no_claim_check else {
            "expected": {
                "flips_run3": args.expect_flips3,
                "flips_run8": args.expect_flips8,
                "stable": args.expect_stable,
            },
            "passed": True,
        },
        "cells": comparison["cells"],
    }
    csv_text = render_csv(comparison["cells"])
    out_json = args.out.with_suffix(".json")
    try:
        check_out_path(args.out, args.force)
        check_out_path(out_json, args.force)
    except RebuildError as exc:
        print(f"[rebuild_seed_stability] FAIL-CLOSED: {exc}", file=sys.stderr)
        return 2
    provenance["output"] = {
        "path": str(args.out),
        "sha256": hashlib.sha256(csv_text.encode()).hexdigest(),
    }
    atomic_write(args.out, csv_text)
    atomic_write(out_json, json.dumps(provenance, indent=2, ensure_ascii=False) + "\n")
    print(f"wrote {comparison['n_cells']} cells to {args.out} (provenance: {out_json})")
    print(f"  flips_run3={comparison['flips_run3']} flips_run8={comparison['flips_run8']} "
          f"stable={comparison['stable']} "
          f"lost={[list(k) for k in comparison['lost']]} "
          f"gained={[list(k) for k in comparison['gained']]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
