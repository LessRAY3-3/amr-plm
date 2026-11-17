"""Render the dated FT03 aggregate evidence summary; no model or sample data needed.

The tracked JSON preserves published receipt counts and source digests. Rendering
does not revalidate remote acceptance or reproduce the underlying statistics.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
CATEGORIES = (
    ("superior_to_zero", "Above +0.01", "#387795"),
    ("equivalent_to_zero", "Inside (-0.01, +0.01)", "#9CBCC9"),
    ("inferior_to_zero", "Below -0.01", "#CB8361"),
    ("uncertain", "Uncertain", "#D7DADD"),
)


def load_summary(path: Path) -> dict:
    summary = json.loads(path.read_text())
    if (summary["margin"] != 0.01 or summary["formal_tost"] is not False
            or summary["multiplicity_corrected"] is not False
            or summary["primary_unit"] != "genome_id"
            or summary["sensitivity_unit"] != "ANI99"
            or summary["seeds"] != [42, 43, 44]
            or summary["baselines"] != ["logreg", "rf", "xgb"]
            or summary["prediction_source"] != "repeat_a"
            or summary["interval"] != "95% percentile"):
        raise ValueError("summary is outside this figure's reviewed statistical scope")
    if [row["fold"] for row in summary["rows"]] != ["random", "family"]:
        raise ValueError("this dated figure covers random and family only")
    if summary["unaccepted_folds"] != ["time", "genome_clonal"]:
        raise ValueError("pending fold scope changed; review the figure before adoption")
    for row in summary["rows"]:
        for key in ("graded_tasks", "comparable_tasks", "unevaluable_tasks", "comparisons"):
            if type(row[key]) is not int or row[key] < 0:
                raise ValueError(f"invalid count: {key}")
        if (row["graded_tasks"] != row["comparable_tasks"] + row["unevaluable_tasks"]
                or row["comparisons"] != row["comparable_tasks"] * 3):
            raise ValueError("task and comparison denominators disagree")
        for unit in ("primary", "ani99"):
            counts = row[unit]
            if set(counts) - {key for key, _, _ in CATEGORIES}:
                raise ValueError("unknown interval category")
            if any(type(n) is not int or n < 0 for n in counts.values()):
                raise ValueError("counts must be nonnegative integers")
            if sum(counts.values()) != row["comparisons"]:
                raise ValueError("interval counts do not match the comparison denominator")
    return summary


def render(summary: dict, output: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    fig, ax = plt.subplots(figsize=(12.8, 8.2), facecolor="#FAFAF8")
    ax.set_facecolor("#FAFAF8")
    fig.subplots_adjust(left=0.23, right=0.94, top=0.69, bottom=0.29)
    fig.text(0.055, 0.93, "FT03 | Accepted-fold evidence", fontsize=22, weight="bold")
    fig.text(0.055, 0.885, f"{summary['snapshot_date']} snapshot  •  Three-seed ensembles vs three presence baselines",
             fontsize=11, color="#444444")
    fig.text(0.055, 0.843, "95% interval position relative to the ±0.01 research margin", fontsize=12)
    fig.legend(handles=[Patch(color=color, label=label) for _, label, color in CATEGORIES],
               loc="upper left", bbox_to_anchor=(0.05, 0.815), ncol=4,
               frameon=False, fontsize=10, handlelength=1.3, columnspacing=2)
    labels = []
    positions = [3.5, 2.65, 1.2, 0.35]
    idx = 0
    for row in summary["rows"]:
        for unit, label in (("primary", "genome_id"), ("ani99", "ANI99")):
            y = positions[idx]
            labels.append(f"{row['fold'].capitalize()} · {label}")
            left = 0
            for key, _, color in CATEGORIES:
                count = row[unit].get(key, 0)
                if count:
                    ax.barh(y, count, left=left, color=color, height=0.57)
                    ax.text(left + count / 2, y, str(count), ha="center", va="center",
                            color="white" if key == "superior_to_zero" else "#202020",
                            fontsize=10, weight="bold")
                left += count
            ax.text(left + 0.7, y, f"n={left}", va="center", fontsize=10)
            idx += 1
    ax.set_yticks(positions, labels, fontsize=11)
    ax.set_xlim(0, max(row["comparisons"] for row in summary["rows"]) + 6)
    ax.set_ylim(-0.2, 4.05)
    ax.set_xlabel("Number of paired baseline comparisons (not independent tasks)", labelpad=10)
    ax.set_axisbelow(True)
    ax.xaxis.grid(True, color="#E5E5E5")
    ax.tick_params(axis="both", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    lines = []
    for row in summary["rows"]:
        lines.append(f"{row['fold'].capitalize()}: {row['comparable_tasks']}/{row['graded_tasks']} graded tasks comparable × 3 baselines = {row['comparisons']}; "
                     f"{row['unevaluable_tasks']} graded tasks unevaluable.")
    lines += [
        "Paired rows reuse the same comparisons under two resampling units; do not add them.",
        "Exploratory percentile intervals; no formal TOST, multiplicity correction or equivalence claim.",
        summary["family_caution"],
        "Time and genome_clonal: NOT ACCEPTED at this snapshot; omitted from the count bars.",
    ]
    for y, line in zip((0.19, 0.16, 0.115, 0.085, 0.055, 0.025), lines):
        fig.text(0.055, y, line, fontsize=10, color="#333333")
    try:
        # Exclusive creation prevents silently replacing an earlier published image.
        with output.open("xb") as stream:
            fig.savefig(stream, format="png", dpi=180, facecolor=fig.get_facecolor())
    finally:
        plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path,
                        default=REPO / "docs/ft03_interval_counts_2026-11-18.json")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    render(load_summary(args.summary), args.out)


if __name__ == "__main__":
    main()
