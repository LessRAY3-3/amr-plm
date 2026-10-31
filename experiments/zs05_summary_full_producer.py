#!/usr/bin/env python3
"""Rebuild results/zero_shot_full_pgym/summary_full.csv fail-closed (task 29).

Lineage problem (docs/known_issues.md item 3; docs/rerun_plan_2026-10-26.md §7):
summary_full.csv has no producer, and its group column is self-contradictory —
viral assays such as A0A192B1T2_9HIV1_Haddox_2018 and A0A2Z5U3Z0_9INFA_Doud_2016
are labeled ``enzyme_microbe`` although scripts/zs_05_full_pgym.py pins 9HIV1 /
9INFA in VIRAL_ORG; the artifact vocabulary (enzyme_microbe / human_viral) also
differs from the code vocabulary (enzyme_amr / human_other).

Adjudication (2026-10-31, evidence-based; default = code vocabulary per task):
the committed rule in zs_05_full_pgym.py ``_group_of`` (METAZOAN_ORG ∪
VIRAL_ORG -> human_other, else enzyme_amr) is the authority. The artifact has
no producer, no upstream evidence harder than the code, and its implicit rule
(only HUMAN/MOUSE/RAT/ARATH -> human_viral; every virus -> enzyme_microbe)
contradicts the committed VIRAL_ORG list. The checked-in
summary_6b_merged.csv carries the same wrong labels, so the labels are not an
independent upstream source — only its numeric columns are used as input.

Inputs (fail-closed, all sha256-pinned in the provenance json):
* results/zero_shot_full_pgym/summary_6b_merged.csv (force-tracked; per-assay
  rho_esm2 / rho_600m / delta; 6b columns ignored)
* scripts/zs_05_full_pgym.py — ``_group_of`` and the ORG vocabularies are
  imported from the committed script, never re-typed here
* results/zero_shot_full_pgym/summary_full.csv — read-only reference for the
  digit comparison (never modified, never overwritten)
* results/embed_baseline/{paired_delta_vs_presence_{family,time}.csv,
  paired_delta_vs_presence_{family,time}.json, family_mechanism_cells.csv} —
  inputs of the LOG 2026-10-24 "跨切分统一检验" gate below

Verification gates (fail-closed; any failure exits 2 without writing):
* exactly 189 unique assays, finite numerics, delta ≈ rho_600m − rho_esm2
  (atol 1e-12; the stored delta is carried, not recomputed, to keep the
  historical bits)
* group assigned exclusively via the imported zs_05 ``_group_of``
* cross-split gate: the 21-cell merge (8 family OK + 13 time OK logreg cells)
  and the four documented Spearman tests are recomputed from the embed_baseline
  inputs (same contract as experiments/rebuild_cross_split_unified.py) and must
  match LOG 2026-10-24 / known_issues documented values: pooled rho=-0.2211
  p=0.336, family rho=-0.9048 p=0.002, time rho=-0.3204 p=0.286,
  family-OOV rho=-0.0714 p=0.867
* reference digit comparison: numeric columns must be bit-identical per assay.
  Non-bit-identical diffs are classified against a serialization envelope
  (NUMERIC_DRIFT_ATOL=1e-15 abs): the force-tracked summary_6b_merged.csv
  truncates the fractional part to <=16 chars (plus one sci-notation ulp cell),
  so its round-trip cannot reproduce the reference's 17-digit repr exactly;
  diffs inside the envelope are reported as formatting loss and still stop the
  default run (digit-level contract), diffs beyond it are treated as real value
  disagreement and always stop. The group column is compared both raw
  (vocabulary) and membership-normalized (enzyme_amr↔enzyme_microbe,
  human_other↔human_viral); any group mismatch prints the full difference
  matrix and (by default) stops without writing, per the no-silent-overwrite
  red line

Outputs:
* default: verification report only (stdout); no files written
* --write-v2: results/zero_shot_full_pgym/summary_full_v2.csv (NEW file, the
  reference path is never a legal output) + .sha256 sidecar +
  summary_full_v2.provenance.json with input sha256s, rule provenance, the
  reference difference matrix, and the cross-split gate results

Usage (repo root):
  .venv/bin/python experiments/zs05_summary_full_producer.py
  .venv/bin/python experiments/zs05_summary_full_producer.py \
      --allow-numeric-drift --write-v2
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import math
import os
import sys
import tempfile
from datetime import datetime, timezone
from io import StringIO
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEFAULT_MERGED = REPO / "results/zero_shot_full_pgym/summary_6b_merged.csv"
DEFAULT_REFERENCE = REPO / "results/zero_shot_full_pgym/summary_full.csv"
DEFAULT_ZS05 = REPO / "scripts/zs_05_full_pgym.py"
DEFAULT_FAMILY_METRICS = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
DEFAULT_TIME_METRICS = REPO / "results/embed_baseline/paired_delta_vs_presence_time.csv"
DEFAULT_FAMILY_OOV = REPO / "results/embed_baseline/family_mechanism_cells.csv"
DEFAULT_FAMILY_PROVENANCE = REPO / "results/embed_baseline/paired_delta_vs_presence_family.json"
DEFAULT_TIME_PROVENANCE = REPO / "results/embed_baseline/paired_delta_vs_presence_time.json"
DEFAULT_V2 = REPO / "results/zero_shot_full_pgym/summary_full_v2.csv"

CSV_COLUMNS = ("assay", "rho_esm2", "rho_600m", "group", "delta")
NUMERIC_COLUMNS = ("rho_esm2", "rho_600m", "delta")

# Denominator / identity contract of the historical artifact (validation only).
EXPECTED_ASSAYS = 189
DELTA_IDENTITY_ATOL = 1e-12
# Bit-identity is the pass bar; anything up to this abs tolerance is classified
# as decimal-serialization loss of the tracked 16-char export, not a value
# disagreement (observed max on the real pair: 9.9e-17).
NUMERIC_DRIFT_ATOL = 1e-15

# Vocabulary adjudication: code names win; artifact names kept only for the
# membership-normalized reference comparison.
CODE_VOCAB = frozenset({"enzyme_amr", "human_other"})
ARTIFACT_VOCAB = frozenset({"enzyme_microbe", "human_viral"})
MEMBERSHIP_EQUIV = {
    "enzyme_amr": "enzyme_microbe",
    "human_other": "human_viral",
    "enzyme_microbe": "enzyme_amr",
    "human_viral": "human_other",
}

# LOG 2026-10-24 「跨切分统一检验」 documented values (rho 4 dp, p 3 dp).
CROSS_SPLIT_EXPECTED = {
    "pooled_delta_vs_presence": {"rho": -0.2211, "p": 0.336},
    "family_delta_vs_presence": {"rho": -0.9048, "p": 0.002},
    "time_delta_vs_presence": {"rho": -0.3204, "p": 0.286},
    "family_delta_vs_oov": {"rho": -0.0714, "p": 0.867},
}
CROSS_SPLIT_EXPECT_FAMILY_OK = 8
CROSS_SPLIT_EXPECT_TIME_OK = 13
CROSS_SPLIT_EXPECT_TOTAL = 21
CROSS_SPLIT_MODEL = "logreg"
CROSS_SPLIT_ATOL = 1e-12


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


def _load_zs05(path: Path):
    _require_file(path, "zs_05 full-pgym script (group rule)")
    spec = importlib.util.spec_from_file_location("zs05_rule", path)
    if spec is None or spec.loader is None:
        raise RebuildError(f"cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if not callable(getattr(mod, "_group_of", None)):
        raise RebuildError(f"{path}: missing callable _group_of")
    for attr in ("METAZOAN_ORG", "VIRAL_ORG"):
        if not hasattr(mod, attr):
            raise RebuildError(f"{path}: missing {attr}")
    return mod


def load_merged(path: Path) -> list[dict]:
    """Validated per-assay rows from the force-tracked merged table."""
    _require_file(path, "merged zero-shot table (summary_6b_merged.csv)")
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        _require_columns(reader.fieldnames, CSV_COLUMNS, path)
        rows = list(reader)
    if len(rows) != EXPECTED_ASSAYS:
        raise RebuildError(f"{path}: expected {EXPECTED_ASSAYS} rows, got {len(rows)}")
    out: dict[str, dict] = {}
    for r in rows:
        assay = r["assay"]
        if assay in out:
            raise RebuildError(f"{path}: duplicate assay {assay}")
        rho_esm2 = _finite(r["rho_esm2"], path, assay, "rho_esm2")
        rho_600m = _finite(r["rho_600m"], path, assay, "rho_600m")
        delta = _finite(r["delta"], path, assay, "delta")
        if abs(delta - (rho_600m - rho_esm2)) > DELTA_IDENTITY_ATOL:
            raise RebuildError(
                f"{path}: delta != rho_600m - rho_esm2 at {assay} "
                f"(|diff|={abs(delta - (rho_600m - rho_esm2)):.3e} > {DELTA_IDENTITY_ATOL})")
        out[assay] = {"assay": assay, "rho_esm2": rho_esm2,
                      "rho_600m": rho_600m, "delta": delta}
    if len(out) != EXPECTED_ASSAYS:
        raise RebuildError(f"{path}: expected {EXPECTED_ASSAYS} unique assays, got {len(out)}")
    return [out[a] for a in sorted(out)]


def assign_groups(rows: list[dict], zs05) -> list[dict]:
    """Attach the code-vocabulary group via the imported zs_05 rule only."""
    for r in rows:
        g = zs05._group_of(r["assay"])
        if g not in CODE_VOCAB:
            raise RebuildError(f"zs_05 _group_of returned unexpected label {g!r} "
                               f"for {r['assay']}")
        r["group"] = g
    return rows


def render_csv(rows: list[dict]) -> str:
    buf = StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(CSV_COLUMNS)
    for r in rows:
        writer.writerow([r["assay"], repr(r["rho_esm2"]), repr(r["rho_600m"]),
                         r["group"], repr(r["delta"])])
    return buf.getvalue()


# ---------------------------------------------------------------------------
# cross-split gate (LOG 2026-10-24 21-cell table + 4 Spearman)
# ---------------------------------------------------------------------------


def _spearman(x: list[float], y: list[float]) -> tuple[float, float]:
    if len(x) != len(y):
        raise RebuildError("spearman input length mismatch")
    if len(x) < 3:
        raise RebuildError(f"need >=3 paired values for Spearman, got {len(x)}")
    if len(set(x)) < 2 or len(set(y)) < 2:
        raise RebuildError("spearman input is constant; correlation undefined")
    try:
        from scipy.stats import spearmanr
    except ImportError as exc:  # pragma: no cover - .venv pins scipy
        raise RebuildError("scipy is required for the cross-split Spearman gate") from exc
    res = spearmanr(x, y)
    rho, p = float(res.statistic), float(res.pvalue)
    if not (math.isfinite(rho) and math.isfinite(p)):
        raise RebuildError("spearman returned non-finite rho/p")
    return rho, p


def _load_paired_delta(path: Path, split_name: str, expect_cells: int) -> tuple[list[dict], str]:
    _require_file(path, f"{split_name} paired-delta metrics")
    required = ("split", "species", "drug", "labels_sha256", "model",
                "auroc_presence", "delta_auroc", "status")
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        _require_columns(reader.fieldnames, required, path)
        rows = list(reader)
    label_shas = {r["labels_sha256"] for r in rows if r["labels_sha256"]}
    if len(label_shas) != 1:
        raise RebuildError(f"{path}: expected exactly one labels_sha256, got {sorted(label_shas)}")
    bad_split = sorted({r["split"] for r in rows} - {split_name})
    if bad_split:
        raise RebuildError(f"{path}: rows with unexpected split values {bad_split}")
    cells: dict[tuple[str, str], dict] = {}
    for r in rows:
        if r["model"] != CROSS_SPLIT_MODEL or r["status"] != "OK":
            continue
        key = (r["species"], r["drug"])
        if key in cells:
            raise RebuildError(f"{path}: duplicate OK/{CROSS_SPLIT_MODEL} row for {key}")
        cells[key] = {
            "split": split_name,
            "species": key[0],
            "drug": key[1],
            "auroc_presence": _finite(r["auroc_presence"], path, str(key), "auroc_presence"),
            "delta_auroc": _finite(r["delta_auroc"], path, str(key), "delta_auroc"),
        }
    if len(cells) != expect_cells:
        raise RebuildError(
            f"{path}: expected {expect_cells} OK/{CROSS_SPLIT_MODEL} cells, "
            f"found {len(cells)}")
    return [cells[k] for k in sorted(cells)], label_shas.pop()


def _load_family_oov(path: Path, family_keys: set[tuple[str, str]]) -> dict:
    _require_file(path, "family OOV cells")
    required = ("species", "drug", "mean_genome_oov_frac", "frac_any_oov")
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        _require_columns(reader.fieldnames, required, path)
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
    if set(oov) != family_keys:
        raise RebuildError(
            f"{path}: OOV keys do not pair with family metric cells "
            f"(missing {sorted(family_keys - set(oov))}, "
            f"extra {sorted(set(oov) - family_keys)})")
    return oov


def _check_labels_sidecar(path: Path, role: str, labels_sha: str) -> dict:
    _require_file(path, f"{role} provenance sidecar")
    prov = json.loads(path.read_text())
    if prov.get("labels_sha256") != labels_sha:
        raise RebuildError(
            f"{path}: labels_sha256 {prov.get('labels_sha256')!r} != metrics {labels_sha!r}")
    return prov


def verify_cross_split(args) -> dict:
    """Recompute the 21-cell table + 4 documented Spearman; fail-closed."""
    family_cells, fam_sha = _load_paired_delta(
        args.family_metrics, "family", CROSS_SPLIT_EXPECT_FAMILY_OK)
    time_cells, time_sha = _load_paired_delta(
        args.time_metrics, "time", CROSS_SPLIT_EXPECT_TIME_OK)
    if fam_sha != time_sha:
        raise RebuildError(
            f"labels_sha256 mismatch between family ({fam_sha}) and time ({time_sha})")
    family_keys = {(c["species"], c["drug"]) for c in family_cells}
    oov = _load_family_oov(args.family_oov, family_keys)
    prov_family = _check_labels_sidecar(args.family_provenance, "family", fam_sha)
    prov_time = _check_labels_sidecar(args.time_provenance, "time", time_sha)

    rows = []
    for c in family_cells:
        key = (c["species"], c["drug"])
        rows.append({
            "split": "family", "species": key[0], "drug": key[1],
            "auroc_presence": c["auroc_presence"], "delta_auroc": c["delta_auroc"],
            "mean_genome_oov_frac": oov[key]["mean_genome_oov_frac"],
        })
    for c in time_cells:
        rows.append({
            "split": "time", "species": c["species"], "drug": c["drug"],
            "auroc_presence": c["auroc_presence"], "delta_auroc": c["delta_auroc"],
            "mean_genome_oov_frac": None,
        })
    if len(rows) != CROSS_SPLIT_EXPECT_TOTAL:
        raise RebuildError(f"merged cell count {len(rows)} != {CROSS_SPLIT_EXPECT_TOTAL}")

    def pair(subset: list[dict], ycol: str) -> dict:
        xs = [r["delta_auroc"] for r in subset]
        ys = [r[ycol] for r in subset]
        rho, p = _spearman(xs, ys)
        return {"n": len(subset), "rho": rho, "p": p}

    family = [r for r in rows if r["split"] == "family"]
    time = [r for r in rows if r["split"] == "time"]
    computed = {
        "pooled_delta_vs_presence": pair(rows, "auroc_presence"),
        "family_delta_vs_presence": pair(family, "auroc_presence"),
        "time_delta_vs_presence": pair(time, "auroc_presence"),
        "family_delta_vs_oov": pair(family, "mean_genome_oov_frac"),
    }
    for name, exp in CROSS_SPLIT_EXPECTED.items():
        got = computed[name]
        if round(got["rho"], 4) != exp["rho"] or round(got["p"], 3) != exp["p"]:
            raise RebuildError(
                f"cross-split gate drift for {name}: "
                f"computed rho={got['rho']:.6f} p={got['p']:.6f}, "
                f"documented rho={exp['rho']} p={exp['p']}")
    return {
        "status": "pass",
        "denominators": {
            "family_ok_cells": len(family_cells),
            "time_ok_cells": len(time_cells),
            "total_rows": len(rows),
        },
        "labels_sha256": fam_sha,
        "seeds": {"family": prov_family.get("seeds"), "time": prov_time.get("seeds")},
        "n_boot": {"family": prov_family.get("n_boot"), "time": prov_time.get("n_boot")},
        "computed": computed,
        "documented": CROSS_SPLIT_EXPECTED,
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
    }


# ---------------------------------------------------------------------------
# reference comparison / output safety
# ---------------------------------------------------------------------------


def compare_reference(rows: list[dict], reference: Path, zs05) -> dict:
    """Read-only digit comparison against the historical summary_full.csv."""
    _require_file(reference, "reference summary_full.csv")
    with open(reference, newline="") as fh:
        reader = csv.DictReader(fh)
        _require_columns(reader.fieldnames, CSV_COLUMNS, reference)
        ref_rows = list(reader)
    ref_by_assay: dict[str, dict] = {}
    for r in ref_rows:
        if r["assay"] in ref_by_assay:
            raise RebuildError(f"{reference}: duplicate assay {r['assay']}")
        ref_by_assay[r["assay"]] = r
    new_by_assay = {r["assay"]: r for r in rows}
    missing = sorted(set(ref_by_assay) - set(new_by_assay))
    extra = sorted(set(new_by_assay) - set(ref_by_assay))
    report: dict = {
        "path": str(reference),
        "sha256": sha256_file(reference),
        "n_rows_reference": len(ref_rows),
        "n_rows_rebuild": len(rows),
        "missing_in_rebuild": missing,
        "extra_in_rebuild": extra,
        "numeric_bit_identical": True,
        "numeric_mismatches": [],
        "numeric_drift": {
            "n_cells_compared": 0,
            "n_cells_differing": 0,
            "max_abs_diff": 0.0,
            "max_rel_diff": 0.0,
            "within_serialization_envelope": True,
        },
        "group_vocab_mismatches": 0,
        "group_membership_mismatches": [],
    }
    if missing or extra:
        report["numeric_bit_identical"] = False
        report["numeric_drift"]["within_serialization_envelope"] = False
        report["within_tolerance"] = False
        return report
    drift = report["numeric_drift"]
    for assay in sorted(new_by_assay):
        new, ref = new_by_assay[assay], ref_by_assay[assay]
        for col in NUMERIC_COLUMNS:
            drift["n_cells_compared"] += 1
            ref_v = float(ref[col])
            if ref_v != new[col]:  # bit-identical float compare
                diff = abs(ref_v - new[col])
                rel = diff / abs(ref_v) if ref_v else diff
                drift["n_cells_differing"] += 1
                drift["max_abs_diff"] = max(drift["max_abs_diff"], diff)
                drift["max_rel_diff"] = max(drift["max_rel_diff"], rel)
                report["numeric_mismatches"].append({
                    "assay": assay, "column": col,
                    "reference": ref[col], "rebuild": repr(new[col]),
                    "abs_diff": diff,
                })
        if report["numeric_mismatches"]:
            report["numeric_bit_identical"] = False
        ref_group = ref["group"]
        new_group = new["group"]
        if ref_group not in ARTIFACT_VOCAB:
            raise RebuildError(
                f"{reference}: unexpected group label {ref_group!r} at {assay}")
        if ref_group != new_group:
            report["group_vocab_mismatches"] += 1
        if MEMBERSHIP_EQUIV.get(new_group) != ref_group:
            try:
                org = assay.split("_")[1]
            except IndexError:
                org = ""
            report["group_membership_mismatches"].append({
                "assay": assay,
                "reference_group": ref_group,
                "rebuild_group": new_group,
                "org_code": org,
                "in_viral_org": org in zs05.VIRAL_ORG,
                "in_metazoan_org": org in zs05.METAZOAN_ORG,
            })
    # Serialization envelope: summary_6b_merged.csv stores the rhos with the
    # fractional part truncated to <=16 chars (plus one sci-notation ulp cell),
    # so round-tripping it through float() cannot reproduce the reference's
    # 17-digit repr bit-for-bit. Diffs beyond NUMERIC_DRIFT_ATOL are treated as
    # real value disagreements, not formatting loss.
    drift["within_serialization_envelope"] = drift["max_abs_diff"] <= NUMERIC_DRIFT_ATOL
    report["within_tolerance"] = (
        report["numeric_bit_identical"]
        and not report["missing_in_rebuild"]
        and not report["extra_in_rebuild"]
        and not report["group_membership_mismatches"]
        and report["group_vocab_mismatches"] == 0
    )
    return report


def check_out_path(path: Path, force: bool) -> None:
    resolved = path.resolve()
    if resolved.name == DEFAULT_REFERENCE.name and resolved.parent == DEFAULT_REFERENCE.parent:
        raise RebuildError(f"refusing to write to the reference artifact path: {path}")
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


def _print_group_matrix(matrix: dict, limit: int | None = None) -> None:
    entries = matrix["group_membership_mismatches"]
    print(f"group membership mismatches (code rule vs reference): {len(entries)}")
    print(f"group label mismatches incl. vocabulary rename: "
          f"{matrix['group_vocab_mismatches']}/{matrix['n_rows_reference']}")
    shown = entries if limit is None else entries[:limit]
    for e in shown:
        flags = []
        if e["in_viral_org"]:
            flags.append("VIRAL_ORG")
        if e["in_metazoan_org"]:
            flags.append("METAZOAN_ORG")
        flag_s = ",".join(flags) if flags else "not-in-ORG-lists"
        print(f"  {e['assay']}: {e['reference_group']} -> {e['rebuild_group']} "
              f"(org={e['org_code'] or '?'}; {flag_s})")
    if limit is not None and len(entries) > limit:
        print(f"  ... {len(entries) - limit} more")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--merged", type=Path, default=DEFAULT_MERGED,
                    help="force-tracked per-assay rho table (summary_6b_merged.csv)")
    ap.add_argument("--zs05", type=Path, default=DEFAULT_ZS05,
                    help="script providing the pinned _group_of rule")
    ap.add_argument("--reference", type=Path, default=DEFAULT_REFERENCE,
                    help="read-only historical summary_full.csv to compare against")
    ap.add_argument("--no-reference", action="store_true",
                    help="skip the digit comparison (writes still need --write-v2)")
    ap.add_argument("--allow-numeric-drift", action="store_true",
                    help="acknowledge non-bit-identical numerics that stay within the "
                         "serialization envelope (summary_6b_merged 16-char frac "
                         "truncation); still exit 2 beyond "
                         f"{NUMERIC_DRIFT_ATOL:.0e} abs diff")
    ap.add_argument("--family-metrics", type=Path, default=DEFAULT_FAMILY_METRICS)
    ap.add_argument("--time-metrics", type=Path, default=DEFAULT_TIME_METRICS)
    ap.add_argument("--family-oov", type=Path, default=DEFAULT_FAMILY_OOV)
    ap.add_argument("--family-provenance", type=Path, default=DEFAULT_FAMILY_PROVENANCE)
    ap.add_argument("--time-provenance", type=Path, default=DEFAULT_TIME_PROVENANCE)
    ap.add_argument("--skip-cross-split", action="store_true",
                    help="skip the LOG 2026-10-24 21-cell/Spearman gate "
                         "(recorded as skipped in provenance; not the default)")
    ap.add_argument("--write-v2", action="store_true",
                    help="write summary_full_v2.csv (new file) + sha256 sidecar + "
                         "provenance json after all gates pass; never touches the reference")
    ap.add_argument("--out", type=Path, default=DEFAULT_V2,
                    help="v2 output path (only used with --write-v2)")
    ap.add_argument("--force", action="store_true",
                    help="replace an existing v2 output (the reference is never replaceable)")
    args = ap.parse_args(argv)

    try:
        zs05 = _load_zs05(args.zs05)
        merged_rows = load_merged(args.merged)
        rows = assign_groups(merged_rows, zs05)

        group_counts: dict[str, int] = {}
        for r in rows:
            group_counts[r["group"]] = group_counts.get(r["group"], 0) + 1
        print(f"rebuilt {len(rows)} assays; group counts (code vocab): {group_counts}")

        cross_split = {"status": "skipped"}
        if not args.skip_cross_split:
            cross_split = verify_cross_split(args)
            print("cross-split gate (21 cells + 4 Spearman vs LOG 2026-10-24): pass")
            for name, c in cross_split["computed"].items():
                exp = CROSS_SPLIT_EXPECTED[name]
                print(f"  {name}: n={c['n']} rho={c['rho']:.6f} p={c['p']:.6f} "
                      f"(documented rho={exp['rho']} p={exp['p']})")

        reference_check = None
        if not args.no_reference:
            _require_file(args.reference, "reference summary_full.csv")
            reference_check = compare_reference(rows, args.reference, zs05)
            drift = reference_check["numeric_drift"]
            print(f"reference check: {reference_check['path']} "
                  f"sha256={reference_check['sha256'][:12]}…")
            print(f"  numeric bit-identical: {reference_check['numeric_bit_identical']} "
                  f"(cells differing {drift['n_cells_differing']}/"
                  f"{drift['n_cells_compared']}; max abs diff "
                  f"{drift['max_abs_diff']:.3e}; max rel diff "
                  f"{drift['max_rel_diff']:.3e}; within serialization envelope "
                  f"{drift['within_serialization_envelope']})")
            _print_group_matrix(reference_check)
            if reference_check["missing_in_rebuild"] or reference_check["extra_in_rebuild"]:
                raise RebuildError(
                    "assay key sets differ between rebuild and reference: "
                    f"missing={reference_check['missing_in_rebuild'][:10]} "
                    f"extra={reference_check['extra_in_rebuild'][:10]}")
            if not reference_check["numeric_bit_identical"]:
                detail = json.dumps(
                    {"numeric_drift": drift,
                     "first_mismatches": reference_check["numeric_mismatches"][:5]},
                    ensure_ascii=False)
                if not drift["within_serialization_envelope"]:
                    raise RebuildError(
                        "numeric columns disagree beyond the serialization envelope "
                        f"({NUMERIC_DRIFT_ATOL:.0e}): {detail}")
                if not args.allow_numeric_drift:
                    print("FAIL-CLOSED (numeric columns): rebuild is not bit-identical "
                          "to the reference. Differences are confined to the decimal "
                          "serialization envelope (summary_6b_merged.csv truncates the "
                          "fractional part to <=16 chars; 1 sci-notation cell off by "
                          "one ulp) — classification: formatting loss, not value "
                          "disagreement — but the digit-level contract still fails; "
                          "nothing written. Pass --allow-numeric-drift to acknowledge.")
                    return 2
                print("NOTE: numeric drift accepted via --allow-numeric-drift "
                      f"(max abs diff {drift['max_abs_diff']:.3e} <= "
                      f"{NUMERIC_DRIFT_ATOL:.0e}; serialization loss of the tracked "
                      "merged export).")
            if not reference_check["within_tolerance"]:
                if args.write_v2:
                    print("NOTE (group column): rebuild disagrees with the reference "
                          "group column; the reference stays untouched and the corrected "
                          "table is emitted as the NEW file summary_full_v2.csv.")
                else:
                    print("FAIL-CLOSED (group column): rebuild disagrees with the "
                          "reference group column; nothing written (no-silent-overwrite "
                          "red line). Adjudication: the code rule (zs_05 _group_of) is "
                          "authoritative; pass --write-v2 to emit summary_full_v2.csv "
                          "as a NEW file.")
                    return 2

        if args.write_v2:
            check_out_path(args.out, args.force)
            csv_text = render_csv(rows)
            out_sha = hashlib.sha256(csv_text.encode()).hexdigest()
            provenance = {
                "script": "experiments/zs05_summary_full_producer.py",
                "generated_at": datetime.now(timezone.utc).isoformat(),
                "inputs": [
                    {"role": "merged_rhos(summary_6b_merged)", "path": str(args.merged),
                     "sha256": sha256_file(args.merged)},
                    {"role": "group_rule(zs_05 _group_of)", "path": str(args.zs05),
                     "sha256": sha256_file(args.zs05)},
                ],
                "rule": {
                    "function": "scripts/zs_05_full_pgym.py::_group_of",
                    "vocabulary": sorted(CODE_VOCAB),
                    "membership": "METAZOAN_ORG ∪ VIRAL_ORG -> human_other, else enzyme_amr",
                    "adjudication": (
                        "code vocabulary/membership is authoritative; the historical "
                        "summary_full.csv group column has no producer and mislabels "
                        "all viral assays as enzyme_microbe"),
                },
                "denominators": {"n_assays": len(rows), "group_counts": group_counts,
                                 "expected_assays": EXPECTED_ASSAYS},
                "cross_split_gate": cross_split,
                "reference_comparison": reference_check,
                "output": {"path": str(args.out), "sha256": out_sha},
            }
            out_json = args.out.with_name(args.out.stem + ".provenance.json")
            check_out_path(out_json, args.force)
            sidecar = args.out.with_suffix(args.out.suffix + ".sha256")
            check_out_path(sidecar, args.force)
            atomic_write(args.out, csv_text)
            atomic_write(sidecar, f"{out_sha}  {args.out.name}\n")
            atomic_write(out_json, json.dumps(provenance, indent=2, ensure_ascii=False) + "\n")
            print(f"wrote {args.out} (sha256 {out_sha[:12]}…)")
            print(f"wrote {sidecar}")
            print(f"wrote {out_json}")
    except RebuildError as exc:
        print(f"[zs05_summary_full_producer] FAIL-CLOSED: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
