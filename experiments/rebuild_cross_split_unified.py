#!/usr/bin/env python3
"""Rebuild results/embed_baseline/cross_split_unified.csv from verifiable metrics.

The checked-in 21-cell merge table (LOG 2026-10-24 "跨切分统一检验（形式化）")
was produced by a hand merge whose producer never landed in the repo. This
script rebuilds the same table from frozen upstream metrics instead of
copying the historical numbers:

* family cells (auroc_presence, delta_auroc):
  results/embed_baseline/paired_delta_vs_presence_family.csv,
  model=logreg, status=OK   (producer: scripts/21_g2_paired_delta.py)
* time cells (auroc_presence, delta_auroc):
  results/embed_baseline/paired_delta_vs_presence_time.csv,
  model=logreg, status=OK   (same producer)
* family OOV columns (mean_genome_oov_frac, frac_any_oov):
  results/embed_baseline/family_mechanism_cells.csv
  (producer: experiments/family_mechanism_oov.py, global-train-vocab variant;
  frac_any_oov is degenerate at 1.0 on the family fold and is kept for schema
  parity only)

logreg rows are the headline within-model comparison (see the docstring of
experiments/family_mechanism_oov.py). The unified table carries no OOV columns
for the time fold (empty cells), matching the historical schema:
split,species,drug,auroc_presence,delta_auroc,mean_genome_oov_frac,frac_any_oov

Denominator contract (fail-closed): exactly 8 family OK cells + 13 time OK
cells = 21 rows, one row per (split, species, drug), all metric values finite,
family keys paired 1:1 with the OOV table, one consistent labels_sha256 across
inputs. Expected denominators are claim-check constants used only for
validation; every output number is computed from the inputs.

Spearman correlations reported (LOG definitions; scipy two-sided asymptotic
test on rank pairs, computed on the rebuilt table):
* pooled_delta_vs_presence   n=21  Spearman(delta_auroc, auroc_presence)
* family_delta_vs_presence   n=8   same pair, family rows only
* time_delta_vs_presence     n=13  same pair, time rows only
* family_delta_vs_oov        n=8   Spearman(delta_auroc, mean_genome_oov_frac)

Outputs are written atomically and never overwrite existing files under any
results/ directory; the default output directory is tmp/ (repo scratch), an
explicit --out is required for any other location.

Usage (repo root):
  .venv/bin/python experiments/rebuild_cross_split_unified.py \
      --reference results/embed_baseline/cross_split_unified.csv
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
DEFAULT_FAMILY_METRICS = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
DEFAULT_TIME_METRICS = REPO / "results/embed_baseline/paired_delta_vs_presence_time.csv"
DEFAULT_FAMILY_OOV = REPO / "results/embed_baseline/family_mechanism_cells.csv"
DEFAULT_FAMILY_PROVENANCE = REPO / "results/embed_baseline/paired_delta_vs_presence_family.json"
DEFAULT_TIME_PROVENANCE = REPO / "results/embed_baseline/paired_delta_vs_presence_time.json"
DEFAULT_OUT_DIR = REPO / "tmp" / "rebuild_cross_split_unified"

MODEL = "logreg"
CSV_COLUMNS = (
    "split", "species", "drug", "auroc_presence", "delta_auroc",
    "mean_genome_oov_frac", "frac_any_oov",
)
NUMERIC_COLUMNS = ("auroc_presence", "delta_auroc", "mean_genome_oov_frac", "frac_any_oov")
PAIRED_DELTA_COLUMNS = (
    "split", "species", "drug", "labels_sha256", "model",
    "auroc_presence", "delta_auroc", "status",
)
OOV_COLUMNS = ("species", "drug", "mean_genome_oov_frac", "frac_any_oov")

# Denominator contract of the historical artifact (validation only, never
# used to synthesize values).
EXPECT_FAMILY_OK_CELLS = 8
EXPECT_TIME_OK_CELLS = 13
EXPECT_TOTAL_ROWS = EXPECT_FAMILY_OK_CELLS + EXPECT_TIME_OK_CELLS  # 21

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


def _require_columns(fieldnames, required, path: Path) -> None:
    missing = [c for c in required if c not in fieldnames]
    if missing:
        raise RebuildError(f"{path}: missing required columns {missing}")


def _finite(value: str, path: Path, row_id: str, column: str) -> float:
    try:
        v = float(value)
    except (TypeError, ValueError) as exc:
        raise RebuildError(f"{path}: non-numeric {column}={value!r} at {row_id}") from exc
    if not math.isfinite(v):
        raise RebuildError(f"{path}: non-finite {column}={value!r} at {row_id}")
    return v


def load_paired_delta(path: Path, split_name: str, expect_cells: int) -> tuple[list[dict], str]:
    """OK/logreg rows of one paired-delta metrics CSV, validated and sorted."""
    _require_file(path, f"{split_name} paired-delta metrics")
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        _require_columns(reader.fieldnames, PAIRED_DELTA_COLUMNS, path)
        rows = list(reader)
    label_shas = {r["labels_sha256"] for r in rows if r["labels_sha256"]}
    if len(label_shas) != 1:
        raise RebuildError(f"{path}: expected exactly one labels_sha256, got {sorted(label_shas)}")
    bad_split = sorted({r["split"] for r in rows} - {split_name})
    if bad_split:
        raise RebuildError(f"{path}: rows with unexpected split values {bad_split}")
    cells: dict[tuple[str, str], dict] = {}
    for r in rows:
        if r["model"] != MODEL or r["status"] != "OK":
            continue
        key = (r["species"], r["drug"])
        if key in cells:
            raise RebuildError(f"{path}: duplicate OK/{MODEL} row for {key}")
        cells[key] = {
            "split": split_name,
            "species": key[0],
            "drug": key[1],
            "auroc_presence": _finite(r["auroc_presence"], path, str(key), "auroc_presence"),
            "delta_auroc": _finite(r["delta_auroc"], path, str(key), "delta_auroc"),
        }
    if len(cells) != expect_cells:
        raise RebuildError(
            f"{path}: expected {expect_cells} OK/{MODEL} cells, found {len(cells)}")
    ordered = [cells[k] for k in sorted(cells)]
    return ordered, label_shas.pop()


def load_family_oov(path: Path, family_keys: set[tuple[str, str]]) -> dict[tuple[str, str], dict]:
    """Family-fold OOV columns, paired 1:1 with the family metric cells."""
    _require_file(path, "family OOV cells")
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        _require_columns(reader.fieldnames, OOV_COLUMNS, path)
        rows = list(reader)
    oov: dict[tuple[str, str], dict] = {}
    for r in rows:
        key = (r["species"], r["drug"])
        if key in oov:
            raise RebuildError(f"{path}: duplicate OOV row for {key}")
        oov[key] = {
            "mean_genome_oov_frac": _finite(
                r["mean_genome_oov_frac"], path, str(key), "mean_genome_oov_frac"),
            "frac_any_oov": _finite(r["frac_any_oov"], path, str(key), "frac_any_oov"),
        }
    keys = set(oov)
    if keys != family_keys:
        raise RebuildError(
            f"{path}: OOV keys do not pair with family metric cells "
            f"(missing {sorted(family_keys - keys)}, extra {sorted(keys - family_keys)})")
    return oov


def check_sidecar(path: Path, role: str, labels_sha: str) -> dict:
    """Provenance sidecar of a paired-delta run: exists and agrees on labels."""
    _require_file(path, f"{role} provenance sidecar")
    prov = json.loads(path.read_text())
    if prov.get("labels_sha256") != labels_sha:
        raise RebuildError(
            f"{path}: labels_sha256 {prov.get('labels_sha256')!r} != metrics {labels_sha!r}")
    return prov


def build_unified(family_cells: list[dict], time_cells: list[dict],
                  oov: dict[tuple[str, str], dict]) -> list[dict]:
    """Merge to the historical schema; time rows keep OOV columns empty."""
    rows: list[dict] = []
    for c in family_cells:
        key = (c["species"], c["drug"])
        if key not in oov:
            raise RebuildError(f"no OOV row paired with family cell {key}")
        rows.append({
            "split": "family",
            "species": key[0],
            "drug": key[1],
            "auroc_presence": c["auroc_presence"],
            "delta_auroc": c["delta_auroc"],
            "mean_genome_oov_frac": oov[key]["mean_genome_oov_frac"],
            "frac_any_oov": oov[key]["frac_any_oov"],
        })
    for c in time_cells:
        rows.append({
            "split": "time",
            "species": c["species"],
            "drug": c["drug"],
            "auroc_presence": c["auroc_presence"],
            "delta_auroc": c["delta_auroc"],
            "mean_genome_oov_frac": None,
            "frac_any_oov": None,
        })
    rows.sort(key=lambda r: (r["split"], r["species"], r["drug"]))
    if len(rows) != EXPECT_TOTAL_ROWS:
        raise RebuildError(f"merged row count {len(rows)} != {EXPECT_TOTAL_ROWS}")
    seen = set()
    for r in rows:
        key = (r["split"], r["species"], r["drug"])
        if key in seen:
            raise RebuildError(f"duplicate merged cell {key}")
        seen.add(key)
    return rows


def _spearman(x: list[float], y: list[float]) -> tuple[float, float]:
    if len(x) != len(y):
        raise RebuildError("spearman input length mismatch")
    if len(x) < 3:
        raise RebuildError(f"need >=3 paired values for Spearman, got {len(x)}")
    if len(set(x)) < 2 or len(set(y)) < 2:
        raise RebuildError("spearman input is constant; correlation undefined")
    try:
        from scipy.stats import spearmanr
    except ImportError as exc:  # pragma: no cover - CI pins scipy
        raise RebuildError("scipy is required for the Spearman correlations") from exc
    res = spearmanr(x, y)
    rho, p = float(res.statistic), float(res.pvalue)
    if not (math.isfinite(rho) and math.isfinite(p)):
        raise RebuildError("spearman returned non-finite rho/p")
    return rho, p


def spearman_correlations(rows: list[dict]) -> dict:
    """LOG-defined rank correlations on the rebuilt 21-cell table."""

    def pair(subset: list[dict], ycol: str):
        xs = [r["delta_auroc"] for r in subset]
        ys = [r[ycol] for r in subset]
        rho, p = _spearman(xs, ys)
        return {"n": len(subset), "rho": rho, "p": p,
                "x": "delta_auroc", "y": ycol,
                "subset": f"split in ({sorted({r['split'] for r in subset})})"}

    family = [r for r in rows if r["split"] == "family"]
    time = [r for r in rows if r["split"] == "time"]
    return {
        "pooled_delta_vs_presence": pair(rows, "auroc_presence"),
        "family_delta_vs_presence": pair(family, "auroc_presence"),
        "time_delta_vs_presence": pair(time, "auroc_presence"),
        "family_delta_vs_oov": pair(family, "mean_genome_oov_frac"),
    }


def render_csv(rows: list[dict]) -> str:
    from io import StringIO

    buf = StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(CSV_COLUMNS)
    for r in rows:
        writer.writerow([
            r["split"], r["species"], r["drug"],
            repr(r["auroc_presence"]), repr(r["delta_auroc"]),
            "" if r["mean_genome_oov_frac"] is None else repr(r["mean_genome_oov_frac"]),
            "" if r["frac_any_oov"] is None else repr(r["frac_any_oov"]),
        ])
    return buf.getvalue()


def check_out_path(path: Path, force: bool) -> None:
    """Never clobber results/ artifacts; elsewhere require --force to replace."""
    resolved = path.resolve()
    parts = resolved.parts
    if "results" in parts and resolved.exists():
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


def compare_reference(rows: list[dict], reference: Path) -> dict:
    """Read-only comparison against the historical CSV (never modified)."""
    _require_file(reference, "reference CSV")
    with open(reference, newline="") as fh:
        reader = csv.DictReader(fh)
        _require_columns(reader.fieldnames, CSV_COLUMNS, reference)
        ref_rows = list(reader)
    keys_new = [(r["split"], r["species"], r["drug"]) for r in rows]
    keys_ref = [(r["split"], r["species"], r["drug"]) for r in ref_rows]
    report = {
        "path": str(reference),
        "sha256": sha256_file(reference),
        "keys_match": keys_new == keys_ref,
        "n_rows_reference": len(ref_rows),
        "max_abs_diff": {},
    }
    if not report["keys_match"]:
        report["within_tolerance"] = False
        return report
    worst = {c: 0.0 for c in NUMERIC_COLUMNS}
    for key, new, ref in zip(keys_new, rows, ref_rows):
        for col in NUMERIC_COLUMNS:
            if ref[col] == "" and new[col] is None:
                continue
            if ref[col] == "" or new[col] is None:
                raise RebuildError(
                    f"reference mismatch: {col} nullability differs at {key}")
            worst[col] = max(worst[col], abs(new[col] - float(ref[col])))
    report["max_abs_diff"] = worst
    report["within_tolerance"] = all(v <= REFERENCE_ATOL for v in worst.values())
    return report


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--family-metrics", type=Path, default=DEFAULT_FAMILY_METRICS)
    ap.add_argument("--time-metrics", type=Path, default=DEFAULT_TIME_METRICS)
    ap.add_argument("--family-oov", type=Path, default=DEFAULT_FAMILY_OOV)
    ap.add_argument("--family-provenance", type=Path, default=DEFAULT_FAMILY_PROVENANCE)
    ap.add_argument("--time-provenance", type=Path, default=DEFAULT_TIME_PROVENANCE)
    ap.add_argument("--reference", type=Path,
                    help="optional read-only CSV to compare the rebuild against")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT_DIR / "cross_split_unified_rebuild.csv")
    ap.add_argument("--force", action="store_true",
                    help="replace an existing non-results output file")
    args = ap.parse_args(argv)

    try:
        check_out_path(args.out, args.force)
        family_cells, fam_sha = load_paired_delta(
            args.family_metrics, "family", EXPECT_FAMILY_OK_CELLS)
        time_cells, time_sha = load_paired_delta(
            args.time_metrics, "time", EXPECT_TIME_OK_CELLS)
        if fam_sha != time_sha:
            raise RebuildError(
                f"labels_sha256 mismatch between family ({fam_sha}) and time ({time_sha})")
        family_keys = {(c["species"], c["drug"]) for c in family_cells}
        oov = load_family_oov(args.family_oov, family_keys)
        prov_family = check_sidecar(args.family_provenance, "family", fam_sha)
        prov_time = check_sidecar(args.time_provenance, "time", time_sha)

        rows = build_unified(family_cells, time_cells, oov)
        correlations = spearman_correlations(rows)
        reference_check = None
        if args.reference is not None:
            reference_check = compare_reference(rows, args.reference)
            if not reference_check.get("within_tolerance"):
                raise RebuildError(
                    f"rebuild does not reproduce reference within {REFERENCE_ATOL}: "
                    f"{reference_check}")

        provenance = {
            "script": "experiments/rebuild_cross_split_unified.py",
            "generated_at": datetime.now(timezone.utc).isoformat(),
            "inputs": [
                {"role": "family_metrics(logreg,OK)", "path": str(args.family_metrics),
                 "sha256": sha256_file(args.family_metrics)},
                {"role": "time_metrics(logreg,OK)", "path": str(args.time_metrics),
                 "sha256": sha256_file(args.time_metrics)},
                {"role": "family_oov_cells", "path": str(args.family_oov),
                 "sha256": sha256_file(args.family_oov)},
                {"role": "family_metrics_provenance", "path": str(args.family_provenance),
                 "sha256": sha256_file(args.family_provenance)},
                {"role": "time_metrics_provenance", "path": str(args.time_provenance),
                 "sha256": sha256_file(args.time_provenance)},
            ],
            "labels_sha256": fam_sha,
            "seeds": {"family": prov_family.get("seeds"), "time": prov_time.get("seeds")},
            "n_boot": {"family": prov_family.get("n_boot"), "time": prov_time.get("n_boot")},
            "definitions": {
                "model": MODEL,
                "auroc_presence/delta_auroc": (
                    "paired-delta metrics OK rows; delta_auroc = auroc_embedding - "
                    "auroc_presence (paired grouped bootstrap CI in the source CSV)"),
                "mean_genome_oov_frac/frac_any_oov": (
                    "family_mechanism_cells.csv global-train-vocab OOV stats; empty on time"),
            },
            "denominators": {
                "family_ok_cells": len(family_cells),
                "time_ok_cells": len(time_cells),
                "total_rows": len(rows),
                "expected": {
                    "family_ok_cells": EXPECT_FAMILY_OK_CELLS,
                    "time_ok_cells": EXPECT_TIME_OK_CELLS,
                    "total_rows": EXPECT_TOTAL_ROWS,
                },
            },
            "correlations": correlations,
            "reference_check": reference_check,
        }
        csv_text = render_csv(rows)
        out_json = args.out.with_suffix(".json")
        check_out_path(out_json, args.force)
        provenance["output"] = {"path": str(args.out), "sha256": hashlib.sha256(
            csv_text.encode()).hexdigest()}
        atomic_write(args.out, csv_text)
        atomic_write(out_json, json.dumps(provenance, indent=2, ensure_ascii=False) + "\n")
    except RebuildError as exc:
        print(f"[rebuild_cross_split_unified] FAIL-CLOSED: {exc}", file=sys.stderr)
        return 2

    print(f"wrote {len(rows)} rows to {args.out} (provenance: {out_json})")
    for name, c in correlations.items():
        print(f"  {name}: n={c['n']} rho={c['rho']:.6f} p={c['p']:.6f}")
    if reference_check is not None:
        print(f"  reference check within {REFERENCE_ATOL}: "
              f"{reference_check['within_tolerance']} "
              f"max_abs_diff={reference_check['max_abs_diff']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
