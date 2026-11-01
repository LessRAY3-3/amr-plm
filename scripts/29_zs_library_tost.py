#!/usr/bin/env python3
"""Zero-shot full-library TOST on assay-level Δ (rho_600m − rho_esm2), v2 rerun.

Per-assay deltas carry no CI, so equivalence of the library-level central
tendency is tested on the *assay-level delta distribution*: statistic = median
Δ, percentile CI from a nonparametric assay bootstrap (B=10,000, seed 42),
then a two one-sided test (TOST) equivalence check with margin ±0.01 against
the classical TOST rule "CI entirely inside (−margin, +margin)". Both the
classical 90% TOST interval and the repo-convention 95% interval (AGENTS.md
statistics contract; same conservative choice as scripts/28_g4_tost.py) are
reported; the headline verdict uses the classical 90% interval, with the 95%
verdict kept alongside. Scopes: full library (189 assays) plus the two
group-vocabulary scopes.

Input lineage (task 29 v2 rerun, 2026-11-01):
* results/zero_shot_full_pgym/summary_full_v2.csv — NEW artifact written by
  ``experiments/zs05_summary_full_producer.py --allow-numeric-drift
  --write-v2``; its group column is assigned exclusively by the committed
  rule ``scripts/zs_05_full_pgym.py::_group_of`` (vocabulary
  ``enzyme_amr`` / ``human_other``). See summary_full_v2.provenance.json.
* scripts/zs_05_full_pgym.py — the group rule is imported here and re-applied
  to every assay; any disagreement with the CSV group column aborts without
  writing (fail-closed). The vocabulary is never re-typed locally.

The historical summary_full.csv / library_tie_tost.csv / group_headline.csv
(vocabulary ``enzyme_microbe`` / ``human_viral``; 15 mis-grouped assays, see
summary_full_v2.provenance.json) are read-only references and are never
written by this script, even with --force.

Outputs (NEW files; sha256 sidecar + provenance json each run):
* library_tie_tost_v2.csv — scope-level median/mean/win_rate + TOST verdicts
* group_headline_v2.csv — group-level median/mean/win_rate (the
  group_headline chain, code vocabulary)
* *.sha256 sidecars + library_tie_tost_v2.provenance.json (input shas, rule
  provenance, config, full numbers, historical-reference shas proving they
  were not touched)

Usage (repo root):
    .venv/bin/python scripts/29_zs_library_tost.py
    .venv/bin/python scripts/29_zs_library_tost.py --in-csv <v2> --out-dir <dir>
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

import numpy as np

REPO = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO / "results" / "zero_shot_full_pgym"
# Input lineage: written by experiments/zs05_summary_full_producer.py
# --allow-numeric-drift --write-v2 (group rule = scripts/zs_05_full_pgym.py
# ::_group_of; see summary_full_v2.provenance.json for input sha256s).
DEFAULT_IN_CSV = RESULTS_DIR / "summary_full_v2.csv"
DEFAULT_ZS05 = REPO / "scripts" / "zs_05_full_pgym.py"
DEFAULT_OUT_DIR = RESULTS_DIR
OUT_STEM = "library_tie_tost_v2"
HEADLINE_STEM = "group_headline_v2"
DELTA_MARGIN = 0.01
N_BOOT = 10_000
BOOT_SEED = 42
EXPECTED_ASSAYS = 189
DELTA_IDENTITY_ATOL = 1e-12
# Vocabulary of scripts/zs_05_full_pgym.py::_group_of (imported, not re-typed;
# this tuple only fixes the scope *order* for the output table).
SCOPES = ("all", "enzyme_amr", "human_other")
CODE_VOCAB = frozenset({"enzyme_amr", "human_other"})
# Historical artifacts that must never be written, even with --force
# (no-silent-overwrite red line; old vocabulary / no-producer lineage).
FORBIDDEN_OUTPUT_NAMES = frozenset({
    "summary_full.csv",
    "summary_full_v2.csv",  # the input itself
    "library_tie_tost.csv",
    "group_headline.csv",
})
HISTORICAL_REFERENCES = (
    RESULTS_DIR / "summary_full.csv",
    RESULTS_DIR / "library_tie_tost.csv",
    RESULTS_DIR / "group_headline.csv",
)


class AnalysisError(Exception):
    """Input validation / output safety failure (fail-closed)."""


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _require_file(path: Path, role: str) -> Path:
    if not path.is_file():
        raise AnalysisError(f"missing required input ({role}): {path}")
    return path


def load_zs05(path: Path):
    """Import the committed group rule (scripts/zs_05_full_pgym.py)."""
    _require_file(path, "zs_05 full-pgym script (group rule)")
    spec = importlib.util.spec_from_file_location("zs05_rule_29", path)
    if spec is None or spec.loader is None:
        raise AnalysisError(f"cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if not callable(getattr(mod, "_group_of", None)):
        raise AnalysisError(f"{path}: missing callable _group_of")
    for attr in ("METAZOAN_ORG", "VIRAL_ORG"):
        if not hasattr(mod, attr):
            raise AnalysisError(f"{path}: missing {attr}")
    return mod


def load_rows(in_csv: Path, zs05) -> list[dict]:
    """Validated per-assay rows; group column re-verified via zs_05 rule."""
    _require_file(in_csv, "per-assay summary (summary_full_v2.csv)")
    with open(in_csv, newline="") as fh:
        reader = csv.DictReader(fh)
        required = ("assay", "rho_esm2", "rho_600m", "group", "delta")
        missing = [c for c in required if c not in (reader.fieldnames or [])]
        if missing:
            raise AnalysisError(f"{in_csv}: missing required columns {missing}")
        raw = list(reader)
    if len(raw) != EXPECTED_ASSAYS:
        raise AnalysisError(f"{in_csv}: expected {EXPECTED_ASSAYS} rows, got {len(raw)}")
    rows: dict[str, dict] = {}
    for r in raw:
        assay = r["assay"]
        if assay in rows:
            raise AnalysisError(f"{in_csv}: duplicate assay {assay}")
        try:
            rho_esm2 = float(r["rho_esm2"])
            rho_600m = float(r["rho_600m"])
            delta = float(r["delta"])
        except (TypeError, ValueError) as exc:
            raise AnalysisError(f"{in_csv}: non-numeric value at {assay}") from exc
        if not (math.isfinite(rho_esm2) and math.isfinite(rho_600m)
                and math.isfinite(delta)):
            raise AnalysisError(f"{in_csv}: non-finite value at {assay}")
        if abs(delta - (rho_600m - rho_esm2)) > DELTA_IDENTITY_ATOL:
            raise AnalysisError(
                f"{in_csv}: delta != rho_600m - rho_esm2 at {assay} "
                f"(|diff|={abs(delta - (rho_600m - rho_esm2)):.3e})")
        csv_group = r["group"]
        rule_group = zs05._group_of(assay)
        if rule_group not in CODE_VOCAB:
            raise AnalysisError(
                f"{Path(zs05.__file__).name}: _group_of returned unexpected "
                f"label {rule_group!r} for {assay}")
        if csv_group != rule_group:
            raise AnalysisError(
                f"{in_csv}: group column {csv_group!r} disagrees with "
                f"zs_05 _group_of {rule_group!r} at {assay} (fail-closed; "
                "regenerate the input via experiments/zs05_summary_full_producer.py)")
        rows[assay] = {"assay": assay, "rho_esm2": rho_esm2,
                       "rho_600m": rho_600m, "group": rule_group, "delta": delta}
    if len(rows) != EXPECTED_ASSAYS:
        raise AnalysisError(f"{in_csv}: expected {EXPECTED_ASSAYS} unique assays, "
                            f"got {len(rows)}")
    return [rows[a] for a in sorted(rows)]


def bootstrap_median_ci(deltas: np.ndarray, pct: tuple[float, float],
                        n_boot: int = N_BOOT, seed: int = BOOT_SEED) -> tuple[float, float]:
    """Percentile CI of the median under assay resampling."""
    rng = np.random.default_rng(seed)
    medians = np.median(rng.choice(deltas, size=(n_boot, len(deltas)), replace=True), axis=1)
    lo, hi = np.percentile(medians, pct)
    return float(lo), float(hi)


def tost_verdict(ci_lo: float, ci_hi: float, margin: float = DELTA_MARGIN) -> str:
    if ci_lo > -margin and ci_hi < margin:
        return "equivalent_to_zero"
    if ci_hi < -margin:
        return "inferior_to_zero"
    if ci_lo > margin:
        return "superior_to_zero"
    return "uncertain"


def scope_stats(deltas: np.ndarray, scope: str) -> dict:
    n = len(deltas)
    if n == 0:
        raise AnalysisError(f"scope {scope}: no assays")
    if not np.isfinite(deltas).all():
        raise AnalysisError(f"scope {scope}: non-finite delta values")
    med = float(np.median(deltas))
    lo90, hi90 = bootstrap_median_ci(deltas, (5.0, 95.0))
    lo95, hi95 = bootstrap_median_ci(deltas, (2.5, 97.5))
    return {
        "scope": scope,
        "n_assays": n,
        "median_delta": med,
        "mean_delta": float(np.mean(deltas)),
        "win_rate_delta_gt_0": float(np.mean(deltas > 0)),
        "ci90_lo": lo90,
        "ci90_hi": hi90,
        "tost_verdict_90": tost_verdict(lo90, hi90),
        "ci95_lo": lo95,
        "ci95_hi": hi95,
        "tost_verdict_95": tost_verdict(lo95, hi95),
        "n_boot": N_BOOT,
        "boot_seed": BOOT_SEED,
        "margin": DELTA_MARGIN,
    }


def compute_scopes(rows: list[dict]) -> list[dict]:
    deltas_all = np.array([r["delta"] for r in rows])
    groups_all = np.array([r["group"] for r in rows])
    out = []
    for scope in SCOPES:
        d = deltas_all if scope == "all" else deltas_all[groups_all == scope]
        out.append(scope_stats(np.asarray(d, dtype=float), scope))
    return out


def render_tost_csv(stats: list[dict]) -> str:
    fields = ("scope", "n_assays", "median_delta", "mean_delta", "win_rate_delta_gt_0",
              "ci90_lo", "ci90_hi", "tost_verdict_90",
              "ci95_lo", "ci95_hi", "tost_verdict_95",
              "n_boot", "boot_seed", "margin")
    buf = StringIO()
    writer = csv.DictWriter(buf, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    for s in stats:
        writer.writerow({
            "scope": s["scope"], "n_assays": s["n_assays"],
            "median_delta": f"{s['median_delta']:.6f}",
            "mean_delta": f"{s['mean_delta']:.6f}",
            "win_rate_delta_gt_0": f"{s['win_rate_delta_gt_0']:.6f}",
            "ci90_lo": f"{s['ci90_lo']:.6f}", "ci90_hi": f"{s['ci90_hi']:.6f}",
            "tost_verdict_90": s["tost_verdict_90"],
            "ci95_lo": f"{s['ci95_lo']:.6f}", "ci95_hi": f"{s['ci95_hi']:.6f}",
            "tost_verdict_95": s["tost_verdict_95"],
            "n_boot": s["n_boot"], "boot_seed": s["boot_seed"], "margin": s["margin"],
        })
    return buf.getvalue()


def render_headline_csv(stats: list[dict]) -> str:
    """group_headline chain: group-level median/mean/win_rate (code vocab)."""
    fields = ("group", "n_assays", "median_delta", "mean_delta", "win_rate_delta_gt_0")
    buf = StringIO()
    writer = csv.DictWriter(buf, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    for s in stats:
        if s["scope"] == "all":
            continue
        writer.writerow({
            "group": s["scope"], "n_assays": s["n_assays"],
            "median_delta": repr(s["median_delta"]),
            "mean_delta": repr(s["mean_delta"]),
            "win_rate_delta_gt_0": repr(s["win_rate_delta_gt_0"]),
        })
    return buf.getvalue()


def check_out_path(path: Path, in_csv: Path, force: bool) -> None:
    resolved = path.resolve()
    if path.name in FORBIDDEN_OUTPUT_NAMES and resolved.parent == RESULTS_DIR.resolve():
        raise AnalysisError(f"refusing to write to a historical/input artifact path: {path}")
    if resolved == in_csv.resolve():
        raise AnalysisError(f"refusing to overwrite the input artifact: {path}")
    if resolved.exists() and not force:
        raise AnalysisError(f"output exists (pass --force to replace): {path}")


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


def _conclusion_lines(stats: list[dict]) -> list[str]:
    lines = []
    for s in stats:
        med = s["median_delta"]
        sign = "+" if med >= 0 else ""
        v90, v95 = s["tost_verdict_90"], s["tost_verdict_95"]
        if v90 == "equivalent_to_zero" and v95 == "equivalent_to_zero":
            tag = "与零差异等价"
            detail = (f"90% CI [{s['ci90_lo']:.3f}, {s['ci90_hi']:.3f}] 与 "
                      f"95% CI [{s['ci95_lo']:.3f}, {s['ci95_hi']:.3f}] "
                      f"均全含于 ±0.01")
        elif v90 == "equivalent_to_zero":
            tag = "与零差异等价（仅经典 90% TOST 区间口径；95% 仓库口径不判等价）"
            detail = (f"90% CI [{s['ci90_lo']:.3f}, {s['ci90_hi']:.3f}] "
                      f"含于 ±0.01，95% CI "
                      f"[{s['ci95_lo']:.3f}, {s['ci95_hi']:.3f}] 触边")
        else:
            tag = "与零差异不等价（未建立等价）"
            detail = (f"90% CI [{s['ci90_lo']:.3f}, {s['ci90_hi']:.3f}]、"
                      f"95% CI [{s['ci95_lo']:.3f}, {s['ci95_hi']:.3f}] "
                      f"均越过 ±0.01 等价界（{v90}/{v95}）")
        lines.append(
            f"结论[{s['scope']}]：{s['n_assays']} assay 中位 Δ={sign}{med:.3f}，"
            f"胜率(Δ>0)={s['win_rate_delta_gt_0']:.3f}，TOST 判定{tag}——{detail}")
    return lines


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--in-csv", type=Path, default=DEFAULT_IN_CSV,
                    help="per-assay summary with code-vocabulary group column "
                         "(default: summary_full_v2.csv from "
                         "experiments/zs05_summary_full_producer.py --write-v2)")
    ap.add_argument("--zs05", type=Path, default=DEFAULT_ZS05,
                    help="script providing the pinned _group_of rule")
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--force", action="store_true",
                    help="replace existing v2 outputs (historical references and "
                         "the input are never replaceable)")
    args = ap.parse_args(argv)
    out_dir = args.out_dir

    try:
        zs05 = load_zs05(args.zs05)
        rows = load_rows(args.in_csv, zs05)
        group_counts: dict[str, int] = {}
        for r in rows:
            group_counts[r["group"]] = group_counts.get(r["group"], 0) + 1
        print(f"loaded {len(rows)} assays from {args.in_csv}; "
              f"group counts (zs_05 rule): {group_counts}")

        stats = compute_scopes(rows)
        for s in stats:
            med = s["median_delta"]
            sign = "+" if med >= 0 else ""
            print(f"[{s['scope']}] n={s['n_assays']} median Δ={sign}{med:.3f} "
                  f"win_rate={s['win_rate_delta_gt_0']:.3f} "
                  f"90% CI [{s['ci90_lo']:.4f}, {s['ci90_hi']:.4f}] → {s['tost_verdict_90']}; "
                  f"95% CI [{s['ci95_lo']:.4f}, {s['ci95_hi']:.4f}] → {s['tost_verdict_95']}")

        tost_path = out_dir / f"{OUT_STEM}.csv"
        tost_sidecar = out_dir / f"{OUT_STEM}.csv.sha256"
        headline_path = out_dir / f"{HEADLINE_STEM}.csv"
        headline_sidecar = out_dir / f"{HEADLINE_STEM}.csv.sha256"
        prov_path = out_dir / f"{OUT_STEM}.provenance.json"
        for p in (tost_path, tost_sidecar, headline_path, headline_sidecar, prov_path):
            check_out_path(p, args.in_csv, args.force)

        tost_text = render_tost_csv(stats)
        headline_text = render_headline_csv(stats)
        tost_sha = hashlib.sha256(tost_text.encode()).hexdigest()
        headline_sha = hashlib.sha256(headline_text.encode()).hexdigest()

        historical = []
        for ref in HISTORICAL_REFERENCES:
            entry = {"path": str(ref), "present": ref.is_file()}
            if ref.is_file():
                entry["sha256"] = sha256_file(ref)
            historical.append(entry)

        provenance = {
            "script": "scripts/29_zs_library_tost.py",
            "generated_at": datetime.now(timezone.utc).isoformat(),
            "lineage_note": (
                "input produced by experiments/zs05_summary_full_producer.py "
                "--allow-numeric-drift --write-v2; see "
                "summary_full_v2.provenance.json for its input sha256s and the "
                "15-assay group-migration difference matrix vs the historical "
                "summary_full.csv"),
            "inputs": [
                {"role": "per-assay summary (v2, code vocab)", "path": str(args.in_csv),
                 "sha256": sha256_file(args.in_csv)},
                {"role": "group rule (zs_05 _group_of)", "path": str(args.zs05),
                 "sha256": sha256_file(args.zs05)},
            ],
            "rule": {
                "function": "scripts/zs_05_full_pgym.py::_group_of",
                "vocabulary": sorted(CODE_VOCAB),
                "membership": "METAZOAN_ORG ∪ VIRAL_ORG -> human_other, else enzyme_amr",
                "verified_against_input_group_column": True,
            },
            "config": {"n_boot": N_BOOT, "boot_seed": BOOT_SEED,
                       "delta_margin": DELTA_MARGIN, "scopes": list(SCOPES),
                       "expected_assays": EXPECTED_ASSAYS},
            "group_counts": group_counts,
            "results": stats,
            "historical_references_read_only": historical,
            "outputs": [
                {"path": str(tost_path), "sha256": tost_sha},
                {"path": str(headline_path), "sha256": headline_sha},
            ],
        }
        atomic_write(tost_path, tost_text)
        atomic_write(tost_sidecar, f"{tost_sha}  {tost_path.name}\n")
        atomic_write(headline_path, headline_text)
        atomic_write(headline_sidecar, f"{headline_sha}  {headline_path.name}\n")
        atomic_write(prov_path, json.dumps(provenance, indent=2, ensure_ascii=False) + "\n")
        print(f"wrote {tost_path} (sha256 {tost_sha[:12]}…)")
        print(f"wrote {headline_path} (sha256 {headline_sha[:12]}…)")
        print(f"wrote {prov_path}")
        for line in _conclusion_lines(stats):
            print(line)
    except AnalysisError as exc:
        print(f"[29_zs_library_tost] FAIL-CLOSED: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
