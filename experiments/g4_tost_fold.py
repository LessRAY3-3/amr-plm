#!/usr/bin/env python3
"""G4 TOST equivalence summary for one non-random outer fold (family|time).

Reads the five ``paired_delta_<tier>_<fold>_vs_presence.csv`` products of
``scripts/24_ft_paired_delta.py`` for one outer fold (tier1/ft01/ft02/tier4
focus cells + ft03's 19 multitask heads) and writes a per-cell TOST summary
``g4_tost_summary_<fold>.csv`` (+ sha256 sidecar). The random-fold authority
table ``g4_tost_summary.csv`` (``scripts/28_g4_tost.py``) is never written.

Quality control is fail-closed over the *full* denominator, unlike 28 (which
kept only status==OK rows before counting cells, silently shrinking the
denominator). All 39 cells (5+5+5+5+19) must be present and each cell must
carry exactly one row per presence model (logreg/rf/xgb). Missing cells or
models, duplicate cell/model rows, unknown cells/models, non-finite CI values
on OK rows and empty input files all abort before any TOST runs.

Cell semantics: TOST (margin delta-AUROC = +-0.01, as in 28) runs only when
all three presence models of a cell are status OK, using the model with the
best ``auroc_presence``. Any non-OK status makes the whole cell
``not_evaluable`` with ``tost_verdict=not_evaluable`` and the original status
kept (a mixed cell is never reduced to its OK subset). Output is one row per
cell (39 rows) with fold/family/tier/cell/model/statuses/delta/ci/tost_verdict.

Existing outputs are never overwritten with different content. ``--force``
may replace a differing summary only outside ``results/``; authoritative
``results/`` products are refused even with ``--force``.

Usage (repo root):
    .venv/bin/python experiments/g4_tost_fold.py --fold family
    .venv/bin/python experiments/g4_tost_fold.py --fold time
    .venv/bin/python experiments/g4_tost_fold.py --fold family \\
        --in-dir /tmp/in --out-dir /tmp/out --force
"""
from __future__ import annotations

import argparse
import csv
import io
import math
import os
import sys
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from amr_contract import sha256_file  # noqa: E402

DEFAULT_IN_DIR = REPO / "results" / "ft_paired_delta"
DEFAULT_OUT_DIR = REPO / "results" / "ft_paired_delta"
DELTA_MARGIN = 0.01
MODEL_ORDER = ("logreg", "rf", "xgb")
OUT_FIELDS = ("fold", "family", "tier", "cell", "model", "statuses",
              "delta", "ci_lo", "ci_hi", "tost_verdict")

FOCUS_CELLS = (
    ("Klebsiella pneumoniae", "meropenem"),
    ("Klebsiella pneumoniae", "piperacillin/tazobactam"),
    ("Escherichia coli", "aztreonam"),
    ("Escherichia coli", "ceftazidime"),
    ("Klebsiella pneumoniae", "ertapenem"),
)

# ft03 multitask heads: 17 G1 heads + 2 CASE_ONLY heads (ceftazidime/avibactam).
# The cell universe is pinned here on purpose: a row outside it is an unknown
# cell and fails QC instead of silently joining the denominator.
FT03_CELLS = (
    ("Escherichia coli", "ampicillin"),
    ("Escherichia coli", "aztreonam"),
    ("Escherichia coli", "cefotaxime"),
    ("Escherichia coli", "ceftazidime"),
    ("Escherichia coli", "ceftazidime/avibactam"),
    ("Escherichia coli", "ceftriaxone"),
    ("Escherichia coli", "ertapenem"),
    ("Escherichia coli", "imipenem"),
    ("Escherichia coli", "meropenem"),
    ("Escherichia coli", "piperacillin/tazobactam"),
    ("Klebsiella pneumoniae", "aztreonam"),
    ("Klebsiella pneumoniae", "cefotaxime"),
    ("Klebsiella pneumoniae", "ceftazidime"),
    ("Klebsiella pneumoniae", "ceftazidime/avibactam"),
    ("Klebsiella pneumoniae", "ceftriaxone"),
    ("Klebsiella pneumoniae", "ertapenem"),
    ("Klebsiella pneumoniae", "imipenem"),
    ("Klebsiella pneumoniae", "meropenem"),
    ("Klebsiella pneumoniae", "piperacillin/tazobactam"),
)

# (tier label, 24 family key stem, expected cells) — same tier labels as
# scripts/28_g4_tost.py so random/family/time summaries stay comparable.
TIER_SPECS = (
    ("tier1_frozen600m_head", "ft_tier1", FOCUS_CELLS),
    ("tier2_lora600m", "ft01", FOCUS_CELLS),
    ("tier3_fullft300m", "ft02", FOCUS_CELLS),
    ("tier4_fullft600m", "ft_tier4", FOCUS_CELLS),
    ("tier5_multitask", "ft03", FT03_CELLS),
)

N_EXPECTED_CELLS = sum(len(cells) for _, _, cells in TIER_SPECS)


def tier_specs(fold: str) -> tuple[tuple[str, str, tuple], ...]:
    return tuple((tier, f"{stem}_{fold}", cells) for tier, stem, cells in TIER_SPECS)


def tost_verdict(ci_lo: float, ci_hi: float, margin: float = DELTA_MARGIN) -> str:
    if not (math.isfinite(ci_lo) and math.isfinite(ci_hi)):
        raise ValueError(f"non-finite CI [{ci_lo}, {ci_hi}] cannot be classified")
    if ci_lo > -margin and ci_hi < margin:
        return "equivalent_to_zero"
    if ci_hi < -margin:
        return "inferior_to_zero"
    if ci_lo > margin:
        return "superior_to_zero"
    return "uncertain"


def _checked_float(row: dict, col: str, family: str, cell, model: str, line: int):
    """Parse one OK-row numeric field; NaN/blank/non-finite fails closed."""
    raw = (row.get(col) or "").strip()
    where = (f"{family}: {cell[0]}|{cell[1]}/{model} line {line}")
    try:
        value = float(raw)
    except ValueError:
        raise SystemExit(f"{where}: non-numeric {col}={raw!r} on status OK row")
    if not math.isfinite(value):
        raise SystemExit(f"{where}: non-finite {col}={raw!r} on status OK row")
    return value


def load_family_rows(path: Path, family: str,
                     expected_cells: tuple) -> dict[tuple[str, str], dict[str, dict]]:
    """Per-cell/per-model rows of one paired-delta file, fully QC-checked.

    The denominator is the expected cell universe, not the OK subset: every
    expected cell must exist with all three presence models whatever their
    status, and every row must belong to a known cell/model with no duplicates.
    """
    if not path.is_file():
        raise SystemExit(f"{family}: missing input file {path}")
    if path.stat().st_size == 0:
        raise SystemExit(f"{family}: empty input file {path}")
    with path.open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise SystemExit(f"{family}: input file has no data rows {path}")

    expected = set(expected_cells)
    per_cell: dict[tuple[str, str], dict[str, dict]] = {}
    for line, row in enumerate(rows, start=2):
        species = (row.get("species") or "").strip()
        drug = (row.get("drug") or "").strip()
        cell = (species, drug)
        if cell not in expected:
            raise SystemExit(f"{family}: unknown cell {species}|{drug} (line {line})")
        model = (row.get("model") or "").strip()
        if model not in MODEL_ORDER:
            raise SystemExit(
                f"{family}: unknown model {model!r} for cell {species}|{drug} (line {line})")
        status = (row.get("status") or "").strip()
        if not status:
            raise SystemExit(
                f"{family}: missing status for cell {species}|{drug} model {model} "
                f"(line {line})")
        entry: dict = {"status": status}
        if status == "OK":
            entry["auroc_presence"] = _checked_float(
                row, "auroc_presence", family, cell, model, line)
            for col in ("delta_auroc", "delta_ci_lo", "delta_ci_hi"):
                entry[col] = _checked_float(row, col, family, cell, model, line)
        by_model = per_cell.setdefault(cell, {})
        if model in by_model:
            raise SystemExit(
                f"{family}: duplicate cell/model {species}|{drug}/{model} (line {line})")
        by_model[model] = entry

    for cell in sorted(expected - set(per_cell)):
        raise SystemExit(f"{family}: missing cell {cell[0]}|{cell[1]}")
    for cell in sorted(per_cell):
        missing = [m for m in MODEL_ORDER if m not in per_cell[cell]]
        if missing:
            raise SystemExit(
                f"{family}: missing model(s) {','.join(missing)} for cell "
                f"{cell[0]}|{cell[1]}")
    return per_cell


def classify_cell(fold: str, family: str, tier: str, cell, by_model) -> dict:
    """One output row per cell; TOST only for all-OK cells (never a subset)."""
    statuses = {m: by_model[m]["status"] for m in MODEL_ORDER}
    base = {"fold": fold, "family": family, "tier": tier,
            "cell": f"{cell[0]}|{cell[1]}"}
    if all(s == "OK" for s in statuses.values()):
        best = max(MODEL_ORDER,
                   key=lambda m: (by_model[m]["auroc_presence"], -MODEL_ORDER.index(m)))
        r = by_model[best]
        return {
            **base, "model": best, "statuses": "OK",
            "delta": r["delta_auroc"], "ci_lo": r["delta_ci_lo"],
            "ci_hi": r["delta_ci_hi"],
            "tost_verdict": tost_verdict(r["delta_ci_lo"], r["delta_ci_hi"]),
        }
    status_text = (statuses[MODEL_ORDER[0]] if len(set(statuses.values())) == 1
                   else ";".join(f"{m}:{statuses[m]}" for m in MODEL_ORDER))
    return {
        **base, "model": "", "statuses": status_text,
        "delta": "", "ci_lo": "", "ci_hi": "", "tost_verdict": "not_evaluable",
    }


def _atomic_write(path: Path, data: bytes) -> None:
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_bytes(data)
    os.replace(tmp, path)


def _is_authoritative(out_dir: Path) -> bool:
    """True for outputs under the repo results/ tree (never overwritten)."""
    return Path(out_dir).resolve().is_relative_to((REPO / "results").resolve())


def write_summary(out_dir: Path, fold: str, payload: bytes,
                  force: bool) -> tuple[Path, str]:
    out_csv = out_dir / f"g4_tost_summary_{fold}.csv"
    if out_csv.name == "g4_tost_summary.csv":  # the random-fold authority table
        raise SystemExit("refusing to write the random-fold g4_tost_summary.csv")
    if out_csv.exists():
        existing = out_csv.read_bytes()
        if existing != payload:
            if _is_authoritative(out_dir):
                raise SystemExit(
                    f"refusing to overwrite authoritative results file {out_csv} "
                    "(content differs); results/ products are never overwritten")
            if not force:
                raise SystemExit(
                    f"refusing to overwrite {out_csv} (content differs); "
                    "pass --force to replace a non-results summary")
    if not out_csv.exists() or out_csv.read_bytes() != payload:
        out_dir.mkdir(parents=True, exist_ok=True)
        _atomic_write(out_csv, payload)
    digest = sha256_file(out_csv)
    _atomic_write(out_dir / f"{out_csv.name[:-4]}.sha256",
                  f"{digest}  {out_csv.name}\n".encode())
    return out_csv, digest


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fold", required=True, choices=("family", "time"),
                    help="outer fold of the five paired-delta inputs to summarise")
    ap.add_argument("--in-dir", type=Path, default=DEFAULT_IN_DIR,
                    help="directory holding paired_delta_<tier>_<fold>_vs_presence.csv")
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR,
                    help="summary destination (default results/ft_paired_delta)")
    ap.add_argument("--force", action="store_true",
                    help="replace a differing summary outside results/ only")
    args = ap.parse_args(argv)

    specs = tier_specs(args.fold)
    out_rows: list[dict] = []
    tier_counts: dict[str, Counter] = {}
    for tier, family, cells in specs:
        per_cell = load_family_rows(
            args.in_dir / f"paired_delta_{family}_vs_presence.csv", family, cells)
        counts: Counter = Counter()
        for cell in sorted(per_cell):
            row = classify_cell(args.fold, family, tier, cell, per_cell[cell])
            counts[row["tost_verdict"]] += 1
            out_rows.append(row)
        tier_counts[tier] = counts
    if len(out_rows) != N_EXPECTED_CELLS:
        raise SystemExit(f"expected {N_EXPECTED_CELLS} cell rows, got {len(out_rows)}")

    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=OUT_FIELDS, lineterminator="\n")
    writer.writeheader()
    writer.writerows(out_rows)
    out_csv, digest = write_summary(
        args.out_dir, args.fold, buf.getvalue().encode(), args.force)

    n_not = sum(1 for r in out_rows if r["tost_verdict"] == "not_evaluable")
    n_eval = len(out_rows) - n_not
    print(f"wrote {out_csv} ({len(out_rows)} rows, sha256 {digest[:12]}...)")
    print(f"evaluable cells: {n_eval} (TOST applied)")
    print(f"not_evaluable cells: {n_not} (status kept, TOST skipped)")
    print(f"{'tier':24s} {'cells':>5s} {'equiv':>6s} {'infer':>6s} {'super':>6s} "
          f"{'uncert':>7s} {'not_eval':>8s}")
    total: Counter = Counter()
    for tier, _, cells in specs:
        c = tier_counts[tier]
        total.update(c)
        print(f"{tier:24s} {len(cells):5d} {c['equivalent_to_zero']:6d} "
              f"{c['inferior_to_zero']:6d} {c['superior_to_zero']:6d} "
              f"{c['uncertain']:7d} {c['not_evaluable']:8d}")
    print(f"{'TOTAL':24s} {N_EXPECTED_CELLS:5d} {total['equivalent_to_zero']:6d} "
          f"{total['inferior_to_zero']:6d} {total['superior_to_zero']:6d} "
          f"{total['uncertain']:7d} {total['not_evaluable']:8d}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
