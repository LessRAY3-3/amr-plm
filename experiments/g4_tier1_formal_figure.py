#!/usr/bin/env python
"""One summary figure for the tier1 formal TOST / non-inferiority layer.

Reads only the published tables of ``results/g4_tier1_formal_statistics_20261115``
and draws the 27 paired comparisons (nine canonical tier1 cells x logreg/rf/xgb)
twice: ``genome_id`` resampling units (primary) on the left, ANI99 components
(sensitivity) on the right.

What the figure has to say, and what it must not say:

* Δ = AUROC(3-seed mean pLM ensemble) − AUROC(3-seed mean presence ensemble),
  B=10,000 paired percentile bootstrap 95% CI, one-sided alpha=0.05, research
  margin ±0.01, no multiplicity correction.
* Every marker is a *classification*, not a win: hollow = uncertain in the four-way classification; non-inferiority requires
  its separate lower-margin test and the unit diagnostics. Filled = one of
  equivalent / inferior / superior beyond the margin.
* Rows whose resampling units collapse (``se_ratio_collapse``: bootstrap SD far
  below the analytic DeLong SE, i.e. almost no positive-class variation between
  units) are drawn as dashed grey crosses on a shaded row. Their p-values exist
  but are a structure artifact — in particular the ANI99 ``equivalent`` and
  ``superior`` labels for time/meropenem must never be read as reliable
  positives.
* Effective sampling (``n_boot_valid`` < 10,000) and the ANI99 component count
  are printed on the right so a narrow interval cannot be mistaken for
  precision.

Usage::

    .venv/bin/python experiments/g4_tier1_formal_figure.py \
        --in-dir results/g4_tier1_formal_statistics_20261115 \
        --out figures/g4_tier1_formal_statistics_reviewed_20261118.png

Every read is fail-closed: row counts, unit sets, Δ agreement between the two
tables, interval ordering, draw counts, collapse flags and the published
outcome tallies are re-checked before anything is drawn.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
DEFAULT_IN = REPO / "results" / "g4_tier1_formal_statistics_20261115"
DEFAULT_OUT = REPO / "figures" / "g4_tier1_formal_statistics_reviewed_20261118.png"

MARGIN = 0.01
N_BOOT = 10000
UNITS = ("genome_id", "ani99")
MODELS = ("logreg", "rf", "xgb")

# Canonical cells in published order (docs/g4_tier1_formal_statistics_2026-11-15.md §1).
CELL_ORDER = (
    ("random", "Escherichia coli", "ceftazidime"),
    ("random", "Klebsiella pneumoniae", "meropenem"),
    ("random", "Klebsiella pneumoniae", "piperacillin/tazobactam"),
    ("random", "Klebsiella pneumoniae", "ertapenem"),
    ("time", "Klebsiella pneumoniae", "meropenem"),
    ("time", "Klebsiella pneumoniae", "piperacillin/tazobactam"),
    ("time", "Klebsiella pneumoniae", "ertapenem"),
    ("family", "Escherichia coli", "aztreonam"),
    ("family", "Escherichia coli", "ceftazidime"),
)
# Tallies the published document states; re-checked so a silent change upstream
# stops the figure instead of being drawn.
EXPECTED_OUTCOMES = {
    "genome_id": {
        "equivalent_within_margin": 0,
        "inferior_beyond_margin": 13,
        "superior_beyond_margin": 0,
        "uncertain": 14,
    },
    "ani99": {
        "equivalent_within_margin": 2,
        "inferior_beyond_margin": 2,
        "superior_beyond_margin": 1,
        "uncertain": 22,
    },
}
EXPECTED_COLLAPSE_ROWS = 7

SPECIES_SHORT = {"Escherichia coli": "Ec", "Klebsiella pneumoniae": "Kp"}
FOLD_LABEL = {"random": "random", "time": "time", "family": "family"}
MODEL_STYLE = {"logreg": "o", "rf": "s", "xgb": "^"}
OUTCOME_COLORS = {
    "inferior_beyond_margin": "#C44E52",
    "superior_beyond_margin": "#55A868",
    "equivalent_within_margin": "#4C78A8",
    "uncertain": "#8C8C8C",
}
OUTCOME_SHORT = {
    "inferior_beyond_margin": "inferior",
    "superior_beyond_margin": "superior",
    "equivalent_within_margin": "equivalent",
    "uncertain": "uncertain",
}
COLLAPSE_COLOR = "#5A5A5A"


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise SystemExit(f"[g4_tier1_formal_figure] {message}")


def cell_key(fold: str, species: str, drug: str) -> str:
    return f"{fold}|{species}|{drug}"


def load_tables(directory: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    master_path = directory / "tier1_master.csv"
    tost_path = directory / "formal_tost.csv"
    for path in (master_path, tost_path):
        _require(path.exists(), f"missing input table: {path}")
    master = pd.read_csv(master_path)
    tost = pd.read_csv(tost_path)
    for column in ("cell", "fold", "species", "drug", "model", "delta"):
        _require(column in master.columns, f"tier1_master.csv lacks column {column!r}")
    for column in ("cell", "model", "unit", "delta", "se_ratio_collapse", "outcome_primary"):
        _require(column in tost.columns, f"formal_tost.csv lacks column {column!r}")
    return master, tost


def build_frame(master: pd.DataFrame, tost: pd.DataFrame) -> pd.DataFrame:
    """Validate both tables against each other and return one long comparison frame."""
    _require(len(master) == 27, f"expected 27 master comparisons, got {len(master)}")
    _require(len(tost) == 54, f"expected 54 TOST rows (27 x 2 units), got {len(tost)}")
    _require(set(tost["unit"]) == set(UNITS), f"unexpected units: {sorted(set(tost['unit']))}")

    master_keys = set(zip(master["cell"], master["model"], strict=True))
    counted = master.groupby(["cell", "model"]).size()
    _require(bool((counted == 1).all()), "tier1_master.csv repeats a (cell, model) pair")
    tost_keys = set(zip(tost["cell"], tost["model"], strict=True))
    _require(master_keys == tost_keys, "master and TOST tables cover different comparisons")
    pairs_per_unit = tost.groupby(["unit", "cell", "model"]).size()
    _require(
        bool((pairs_per_unit == 1).all()),
        "formal_tost.csv repeats a (unit, cell, model) triple",
    )

    keys = [(f, s, d) for f, s, d in CELL_ORDER]
    expected_cells = {cell_key(*k) for k in keys}
    _require(set(master["cell"]) == expected_cells, "unexpected cell set in tier1_master.csv")
    for fold, species, drug in CELL_ORDER:
        sub = master[master["cell"] == cell_key(fold, species, drug)]
        _require(len(sub) == 3, f"cell {cell_key(fold, species, drug)} lacks three models")
        _require(set(sub["fold"]) == {fold}, f"fold mismatch for {cell_key(fold, species, drug)}")
        _require(
            set(sub["model"]) == set(MODELS),
            f"model set mismatch for {cell_key(fold, species, drug)}",
        )

    for unit in UNITS:
        lo, hi = f"ci95_lo_{unit}", f"ci95_hi_{unit}"
        for column in (lo, hi, f"n_boot_valid_{unit}", f"outcome_{unit}"):
            _require(column in master.columns, f"tier1_master.csv lacks column {column!r}")
        bad = master[~((master[lo] <= master["delta"] + 1e-9) & (master["delta"] - 1e-9 <= master[hi]))]
        _require(bad.empty, f"{unit}: Δ outside its own 95% CI for {len(bad)} rows")
        draws = master[f"n_boot_valid_{unit}"]
        _require(bool(((draws > 0) & (draws <= N_BOOT)).all()), f"{unit}: n_boot_valid outside 1..{N_BOOT}")

    merged = tost.merge(
        master[["cell", "model", "delta"]],
        on=["cell", "model"],
        how="left",
        suffixes=("", "_master"),
        validate="many_to_one",
    )
    _require(merged["delta_master"].notna().all(), "TOST rows without a master Δ")
    drift = (merged["delta"] - merged["delta_master"]).abs()
    _require(float(drift.max()) <= 1e-12, f"Δ disagrees between tables (max {float(drift.max()):.3g})")
    for unit in UNITS:
        got = merged.loc[merged["unit"] == unit].set_index(["cell", "model"])
        want = master.set_index(["cell", "model"])
        for bound in ("lo", "hi"):
            diff = (got[f"ci95_{bound}"] - want[f"ci95_lo_{unit}" if bound == "lo" else f"ci95_hi_{unit}"]).abs()
            _require(
                float(diff.max()) <= 1e-9,
                f"{unit}: 95% CI {bound} disagrees between formal_tost.csv and tier1_master.csv",
            )
        bad = got[~((got["ci95_lo"] <= got["delta"] + 1e-9) & (got["delta"] - 1e-9 <= got["ci95_hi"]))]
        _require(bad.empty, f"{unit}: TOST Δ outside its own 95% CI for {len(bad)} rows")

    for unit in UNITS:
        block = merged[merged["unit"] == unit]
        counts = block["outcome_primary"].value_counts().to_dict()
        expected = EXPECTED_OUTCOMES[unit]
        _require(
            {k: int(counts.get(k, 0)) for k in expected} == expected
            and set(counts) <= set(expected),
            f"{unit}: outcome tally {counts} != published {expected}",
        )
        for value in block["se_ratio_collapse"].unique():
            _require(value in (True, False, "True", "False"), f"{unit}: non-boolean collapse flag {value!r}")

    collapsed = merged[merged["se_ratio_collapse"].astype(str) == "True"]
    _require(
        len(collapsed) == EXPECTED_COLLAPSE_ROWS,
        f"expected {EXPECTED_COLLAPSE_ROWS} collapsed rows, got {len(collapsed)}",
    )
    _require(set(collapsed["unit"]) == {"ani99"}, "se_ratio_collapse must be an ANI99-only flag")
    _require(
        bool((collapsed["se_ratio_boot_over_delong"] < 0.5).all()),
        "collapse flag set without bootstrap-SD/DeLong-SE < 0.5",
    )
    flagged = merged[(merged["unit"] == "ani99") & (merged["se_ratio_boot_over_delong"] < 0.5)]
    _require(len(flagged) == len(collapsed), "collapse flag disagrees with the SE-ratio diagnostic")

    non_uncertain = merged[merged["outcome_primary"] != "uncertain"]
    collapsed_non_uncertain = non_uncertain[
        (non_uncertain["unit"] == "ani99") & (non_uncertain["se_ratio_collapse"].astype(str) == "True")
    ]
    _require(
        len(collapsed_non_uncertain) == 4,
        f"expected 4 non-uncertain ANI99 rows in collapsed units, got {len(collapsed_non_uncertain)}",
    )

    frame = merged.copy()
    frame["is_collapse"] = frame["se_ratio_collapse"].astype(str) == "True"
    frame["cell_label"] = frame["cell"].map(
        {cell_key(f, s, d): f"{SPECIES_SHORT[s]} · {d}" for f, s, d in CELL_ORDER}
    )
    frame["fold_ord"] = frame["fold"].map({f: i for i, f in enumerate(("random", "time", "family"))})
    frame["cell_ord"] = frame["cell"].map(
        {cell_key(*k): i for i, k in enumerate(CELL_ORDER)}
    )
    frame["model_ord"] = frame["model"].map({m: i for i, m in enumerate(MODELS)})
    frame = frame.sort_values(["unit", "fold_ord", "cell_ord", "model_ord"], kind="mergesort")
    return frame.reset_index(drop=True)


def layout_rows(frame: pd.DataFrame) -> tuple[list[dict], list[tuple[str, float, float]]]:
    """y positions with a gap between folds; returns rows and fold bands."""
    rows: list[dict] = []
    bands: list[tuple[str, float, float]] = []
    y = 0.0
    previous_fold = None
    band_start = -0.6
    for _, r in frame.iterrows():
        if previous_fold is not None and r["fold"] != previous_fold:
            bands.append((previous_fold, band_start, y - 0.15))
            y += 0.9
            band_start = y - 0.6
        rows.append(
            {
                "y": y,
                "cell_label": r["cell_label"],
                "model": r["model"],
                "fold": r["fold"],
                "delta": float(r["delta"]),
                "lo": float(r["ci95_lo"]),
                "hi": float(r["ci95_hi"]),
                "n_units": int(r["n_units"]),
                "n_boot_valid": int(r["n_boot_valid"]),
                "outcome": r["outcome_primary"],
                "collapse": bool(r["is_collapse"]),
                "se_ratio": float(r["se_ratio_boot_over_delong"]),
            }
        )
        previous_fold = r["fold"]
        y += 1.0
    bands.append((previous_fold, band_start, y - 0.15))
    return rows, bands


def _panel(ax, rows, bands, unit: str, xlim: tuple[float, float]) -> list:
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    ymax = max(r["y"] for r in rows)
    ax.axvspan(-MARGIN, MARGIN, color="#B0B0B0", alpha=0.16, zorder=0, lw=0)
    ax.axvline(0.0, color="black", lw=1.0, zorder=1)
    for value in (-MARGIN, MARGIN):
        ax.axvline(value, color="#6B6B6B", lw=0.9, ls=(0, (4, 3)), zorder=1)

    for name, y0, y1 in bands:
        index = [i for i, f in enumerate(("random", "time", "family")) if f == name][0]
        if index % 2 == 1:
            ax.axhspan(y0, y1, color="#4C78A8", alpha=0.05, zorder=0)
        ax.axhline(y1, color="#9A9A9A", lw=0.6, zorder=0)
        n = sum(1 for r in rows if r["fold"] == name)
        n_bad = sum(1 for r in rows if r["fold"] == name and r["outcome"] != "uncertain")
        ax.text(
            0.010,
            y0 + 0.02,
            f"{FOLD_LABEL[name]} fold — {n} comparisons, {n_bad} non-uncertain",
            transform=ax.get_yaxis_transform(),
            ha="left",
            va="top",
            fontsize=8,
            color="#303030",
            zorder=5,
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.82, "pad": 1.2},
        )

    for r in rows:
        color = OUTCOME_COLORS[r["outcome"]]
        marker = MODEL_STYLE[r["model"]]
        lo = max(r["lo"], xlim[0])
        hi = min(r["hi"], xlim[1])
        xerr = [[r["delta"] - lo], [hi - r["delta"]]]
        if r["collapse"]:
            ax.axhspan(r["y"] - 0.42, r["y"] + 0.42, color=COLLAPSE_COLOR, alpha=0.10, zorder=0, lw=0)
            ax.errorbar(
                r["delta"],
                r["y"],
                xerr=xerr,
                fmt="X",
                color=COLLAPSE_COLOR,
                markerfacecolor=COLLAPSE_COLOR,
                markeredgecolor=COLLAPSE_COLOR,
                markersize=6.5,
                elinewidth=1.1,
                capsize=2,
                linestyle="none",
                ecolor=COLLAPSE_COLOR,
                zorder=3,
            )
        else:
            filled = r["outcome"] != "uncertain"
            ax.errorbar(
                r["delta"],
                r["y"],
                xerr=xerr,
                fmt=marker,
                color=color,
                markerfacecolor=color if filled else "white",
                markeredgecolor=color,
                markeredgewidth=1.3,
                markersize=6.0,
                elinewidth=1.2,
                capsize=2,
                zorder=3,
            )
        if r["hi"] > xlim[1]:
            ax.annotate(
                f"{r['hi']:+.2f}",
                xy=(xlim[1], r["y"]),
                xytext=(-2, 4),
                textcoords="offset points",
                fontsize=7,
                color=COLLAPSE_COLOR,
                ha="right",
                va="bottom",
            )
        note = []
        if unit == "ani99":
            note.append(f"{r['n_units']} comp")
        if r["n_boot_valid"] < N_BOOT:
            note.append(f"{r['n_boot_valid']}/{N_BOOT} draws")
        if r["collapse"] and r["outcome"] != "uncertain":
            note.append(f"claims {OUTCOME_SHORT[r['outcome']]}: collapsed")
        if note:
            ax.text(
                1.012,
                r["y"],
                " · ".join(note),
                transform=ax.get_yaxis_transform(),
                ha="left",
                va="center",
                fontsize=7,
                color=COLLAPSE_COLOR if r["collapse"] else "#5C5C5C",
                clip_on=False,
            )

    handles = [
        Line2D([0], [0], marker=MODEL_STYLE[m], color=OUTCOME_COLORS["uncertain"], lw=1.0,
               markeredgecolor=OUTCOME_COLORS["uncertain"], markerfacecolor="white", markersize=6,
               label=f"{m} row")
        for m in MODELS
    ]
    handles += [
        Line2D([0], [0], marker="o", color=OUTCOME_COLORS["inferior_beyond_margin"], lw=1.0,
               markerfacecolor=OUTCOME_COLORS["inferior_beyond_margin"], markersize=6,
               label="inferior beyond margin"),
        Line2D([0], [0], marker="o", color=OUTCOME_COLORS["superior_beyond_margin"], lw=1.0,
               markerfacecolor=OUTCOME_COLORS["superior_beyond_margin"], markersize=6,
               label="superior beyond margin"),
        Line2D([0], [0], marker="o", color=OUTCOME_COLORS["equivalent_within_margin"], lw=1.0,
               markerfacecolor=OUTCOME_COLORS["equivalent_within_margin"], markersize=6,
               label="equivalent within margin"),
        Line2D([0], [0], marker="o", color=OUTCOME_COLORS["uncertain"], lw=1.0,
               markeredgecolor=OUTCOME_COLORS["uncertain"], markerfacecolor="white", markersize=6,
               label="uncertain (≠ equivalent)"),
        Line2D([0], [0], marker="X", color=COLLAPSE_COLOR, lw=1.0, ls="none",
               markerfacecolor=COLLAPSE_COLOR, markersize=7,
               label="resampling-unit collapse"),
        Patch(facecolor="#B0B0B0", alpha=0.35, label="±0.01 research margin"),
    ]
    ax.set_xlim(*xlim)
    ax.set_ylim(ymax + 0.9, -1.0)
    ax.grid(axis="x", alpha=0.22, zorder=0)
    ax.tick_params(axis="x", labelsize=8)
    return handles


def render(frame: pd.DataFrame, out: Path, dpi: int = 220) -> dict:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    left = frame[frame["unit"] == "genome_id"].reset_index(drop=True)
    right = frame[frame["unit"] == "ani99"].reset_index(drop=True)
    _require(len(left) == 27 and len(right) == 27, "each panel must carry 27 comparisons")
    _require(
        list(zip(left["cell_label"], left["model"], strict=True))
        == list(zip(right["cell_label"], right["model"], strict=True)),
        "panel rows are not aligned (cell/model order differs between units)",
    )

    rows_left, bands = layout_rows(left)
    rows_right, _ = layout_rows(right)
    for a, b in zip(rows_left, rows_right, strict=True):
        _require(a["y"] == b["y"], "panel row positions diverged")

    xlim = (-0.50, 0.30)
    fig, (ax_l, ax_r) = plt.subplots(1, 2, figsize=(14.4, 10.8), sharey=True,
                                     gridspec_kw={"wspace": 0.42})
    handles = _panel(ax_l, rows_left, bands, "genome_id", xlim)
    _panel(ax_r, rows_right, bands, "ani99", xlim)

    ax_l.set_yticks([r["y"] for r in rows_left])
    ax_l.set_yticklabels(
        [f"{r['cell_label']}  ({r['model']})" for r in rows_left], fontsize=8
    )
    ax_l.set_ylabel("cell · presence baseline model", fontsize=9)

    def tally(rows, unit):
        counts = {k: 0 for k in OUTCOME_SHORT}
        for r in rows:
            counts[r["outcome"]] += 1
        collapse = sum(1 for r in rows if r["collapse"])
        bad = sum(1 for r in rows if r["collapse"] and r["outcome"] != "uncertain")
        return (
            f"{counts['equivalent_within_margin']} equivalent / "
            f"{counts['inferior_beyond_margin']} inferior / "
            f"{counts['superior_beyond_margin']} superior / "
            f"{counts['uncertain']} uncertain"
            f"{f'; {collapse} flagged comparisons ({bad} non-uncertain)' if collapse else ''}"
        )

    ax_l.set_title(f"genome_id — primary resampling units\n{tally(rows_left, 'genome_id')}",
                   fontsize=10)
    ax_r.set_title(f"ANI99 components — sensitivity resampling units\n{tally(rows_right, 'ani99')}",
                   fontsize=10)

    fig.text(
        0.005,
        0.995,
        "G4 tier1 formal TOST / non-inferiority: 27 paired comparisons, nine canonical cells\n"
        "normal-approximation tests · one-sided α=0.05 · research margin ±0.01 · no multiplicity "
        "correction · exploratory, not a decision gate",
        ha="left",
        va="top",
        fontsize=10.5,
        color="#202020",
    )
    fig.text(
        0.005,
        0.012,
        "markers = four-way normal-approximation test outcomes (bootstrap SE); whiskers = "
        "95% percentile bootstrap intervals — different methods, not interchangeable\n"
        "hollow = uncertain in that four-way classification; inspect the separate lower-margin "
        "test for non-inferiority — the category alone cannot decide it\n"
        "grey cross + shading = bootstrap SD / DeLong SE < 0.5; flagged comparisons have "
        "limited resampling variation, not reliable precision or non-inferiority evidence\n"
        "right-hand text = ANI99 components and valid draws (B=10,000); clipped upper bounds "
        "are printed (family/ATM ANI99 +0.75); 7 flags count comparisons, not distinct units",
        ha="left",
        va="bottom",
        fontsize=7.6,
        color="#404040",
    )
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=8, frameon=False,
               bbox_to_anchor=(0.5, 0.065), handletextpad=0.6, columnspacing=1.6)
    fig.text(
        0.535,
        0.115,
        "ΔAUROC (3-seed pLM ensemble − 3-seed presence ensemble), 95% paired bootstrap CI",
        ha="center",
        va="bottom",
        fontsize=9.5,
    )
    fig.subplots_adjust(left=0.185, right=0.885, top=0.905, bottom=0.18)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=dpi, bbox_inches="tight")
    plt.close(fig)

    return {
        "path": str(out),
        "dpi": dpi,
        "n_comparisons": int(len(frame) // len(UNITS)),
        "genome_id": tally(rows_left, "genome_id"),
        "ani99": tally(rows_right, "ani99"),
        "n_collapse": sum(1 for r in rows_right if r["collapse"]),
        "min_delta": float(frame["delta"].min()),
        "max_delta": float(frame["delta"].max()),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--in-dir", default=str(DEFAULT_IN), help="formal statistics directory")
    parser.add_argument("--out", default=str(DEFAULT_OUT), help="PNG path")
    parser.add_argument("--dpi", type=int, default=220)
    args = parser.parse_args()

    master, tost = load_tables(Path(args.in_dir))
    frame = build_frame(master, tost)
    summary = render(frame, Path(args.out), dpi=args.dpi)
    print(f"[fig_g4_tier1_formal] {summary['path']} ({summary['dpi']} dpi)")
    for key in ("n_comparisons", "genome_id", "ani99", "n_collapse", "min_delta", "max_delta"):
        print(f"  {key}: {summary[key]}")


if __name__ == "__main__":
    main()
