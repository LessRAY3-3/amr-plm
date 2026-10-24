#!/usr/bin/env python
"""Family-split extrapolation dumbbell figure (matplotlib, English labels, dpi>=200).

fig_extrapolation_dumbbell.png — dual panel:
  A) Dumbbell: 8 evaluable Escherichia coli family-split drug cells; per cell
     three AUROC points on a horizontal line (presence baseline, 600M embedding,
     6B embedding), with Δ(6B) annotated on the right (* marks sign flips vs 600M).
  B) Mechanism scatter: Δ(embedding − presence) vs presence AUROC for both model
     sizes (replicates results/embed_baseline/fig_family_mechanism.png panel B).
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[1]
EB = REPO / "results" / "embed_baseline"
OUT = REPO / "figures" / "fig_extrapolation_dumbbell.png"

SPECIES = "Escherichia coli"
MODEL = "logreg"
DRUG_ORDER = [
    # ascending presence AUROC; plotted bottom-to-top
    "ampicillin",
    "piperacillin/tazobactam",
    "ertapenem",
    "meropenem",
    "aztreonam",
    "ceftazidime",
    "ceftriaxone",
    "cefotaxime",
]
DRUG_LABEL = {
    "ampicillin": "ampicillin",
    "piperacillin/tazobactam": "pip-tazo",
    "ertapenem": "ertapenem",
    "meropenem": "meropenem",
    "aztreonam": "aztreonam",
    "ceftazidime": "ceftazidime",
    "ceftriaxone": "ceftriaxone",
    "cefotaxime": "cefotaxime",
}
# panel-B label offsets (dx, dy in points) to avoid collisions
LABEL_OFFSET = {
    "ampicillin": (5, 5),
    "piperacillin/tazobactam": (5, 5),
    "ertapenem": (5, -11),
    "meropenem": (5, -11),
    "aztreonam": (-48, 6),
    "ceftazidime": (5, 5),
    "ceftriaxone": (5, -11),
    "cefotaxime": (-38, 6),
}
C_PRESENCE = "#4C78A8"
C_600M = "#F28E2B"
C_6B = "#59A14F"


def _load(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    df = df[(df["species"] == SPECIES) & (df["model"] == MODEL) & (df["status"] == "OK")]
    return df.set_index("drug")


def main() -> None:
    d600 = _load(EB / "paired_delta_vs_presence_family.csv")
    d6b = _load(EB / "paired_delta_vs_presence_family_6b.csv")
    drugs = [d for d in DRUG_ORDER if d in d600.index and d in d6b.index]
    assert len(drugs) == 8, drugs

    presence = d600.loc[drugs, "auroc_presence"].to_numpy(float)
    emb600 = d600.loc[drugs, "auroc_embedding"].to_numpy(float)
    emb6b = d6b.loc[drugs, "auroc_embedding"].to_numpy(float)
    # 6B CSV carries the same presence column; verify agreement before using either.
    assert np.allclose(presence, d6b.loc[drugs, "auroc_presence"].to_numpy(float))
    delta600 = emb600 - presence
    delta6b = emb6b - presence
    flip = np.sign(delta600) != np.sign(delta6b)

    def rho(x: np.ndarray, y: np.ndarray, mask: np.ndarray | None = None) -> tuple[float, float, int]:
        if mask is not None:
            x, y = x[mask], y[mask]
        r, p = spearmanr(x, y)
        return float(r), float(p), len(x)

    # ampicillin = degenerate 252R/1S cell; excluded from headline ρ (mechanism note).
    keep7 = np.array([d != "ampicillin" for d in drugs])
    r600, p600, n7 = rho(presence, delta600, keep7)
    r6b, p6b, _ = rho(presence, delta6b, keep7)

    fig = plt.figure(figsize=(11.2, 5.0))
    gs = fig.add_gridspec(
        1, 2, width_ratios=[1.75, 1.0], wspace=0.34, left=0.09, right=0.985, top=0.88, bottom=0.13
    )

    # --- Panel A: dumbbell -------------------------------------------------
    ax = fig.add_subplot(gs[0, 0])
    y = np.arange(len(drugs))
    for yi, p0, e0, e1 in zip(y, presence, emb600, emb6b):
        ax.plot([p0, e0, e1], [yi, yi, yi], color="#B0B0B0", lw=1.2, zorder=1, solid_capstyle="round")
    ax.scatter(presence, y, marker="D", s=42, color=C_PRESENCE, zorder=3, label="presence baseline")
    ax.scatter(emb600, y, marker="s", s=44, color=C_600M, zorder=3, label="600M embedding")
    ax.scatter(emb6b, y, marker="^", s=52, color=C_6B, zorder=3, label="6B embedding")
    ax.axvline(0.5, color="#999999", lw=0.8, ls=":", zorder=0)
    ax.set_yticks(y, [DRUG_LABEL[d] for d in drugs])
    ax.set_ylim(-1.35, len(drugs) - 0.4)
    ax.set_xlim(-0.03, 1.0)
    ax.set_xlabel("AUROC (family split, E. coli, logreg head)")
    ax.set_ylabel("Drug cell (by presence AUROC)")
    ax.set_title("A  Family-split extrapolation: embedding AUROC vs presence", loc="left", fontsize=11)
    ax.legend(loc="lower center", fontsize=8, framealpha=0.95, ncol=3)
    ax.grid(axis="x", color="#E0E0E0", lw=0.6, zorder=0)
    ax.set_axisbelow(True)

    # Δ(6B) annotations on the right of panel A.
    ax.text(
        1.02,
        1.02,
        "Δ(6B)",
        transform=ax.transAxes,
        fontsize=9,
        fontweight="bold",
        ha="left",
        va="bottom",
    )
    for yi, d6, fl in zip(y, delta6b, flip):
        sign = "+" if d6 >= 0 else "−"
        flip_mark = " *" if fl else ""
        ax.text(
            1.02,
            yi,
            f"{sign}{abs(d6):.2f}{flip_mark}",
            transform=ax.get_yaxis_transform(),
            fontsize=9,
            family="monospace",
            va="center",
            ha="left",
            color="#C44E52" if fl else "#333333",
            fontweight="bold" if fl else "normal",
        )

    # --- Panel B: Δ vs presence scatter ------------------------------------
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.axhline(0.0, color="#666666", lw=0.9)
    ax2.axvline(0.5, color="#999999", lw=0.8, ls=":")
    ax2.scatter(presence[~flip], delta600[~flip], marker="s", s=52, color=C_600M, label="600M Δ", zorder=3)
    ax2.scatter(
        presence[flip], delta600[flip], marker="s", s=52, facecolor="none", edgecolor=C_600M, lw=1.6, zorder=3
    )
    ax2.scatter(presence[~flip], delta6b[~flip], marker="^", s=58, color=C_6B, label="6B Δ", zorder=3)
    ax2.scatter(
        presence[flip], delta6b[flip], marker="^", s=58, facecolor="none", edgecolor=C_6B, lw=1.6, zorder=3
    )
    for d, p0, d6, fl in zip(drugs, presence, delta6b, flip):
        ax2.annotate(
            DRUG_LABEL[d],
            (p0, d6),
            textcoords="offset points",
            xytext=LABEL_OFFSET[d],
            fontsize=7.5,
            color="#C44E52" if fl else "#444444",
        )
    ax2.set_xlim(-0.05, 0.95)
    ax2.set_ylim(-0.55, 0.95)
    ax2.set_xlabel("presence AUROC")
    ax2.set_ylabel("ΔAUROC (embedding − presence)")
    ax2.set_title("B  Presence strength vs Δ (mechanism)", loc="left", fontsize=11)
    ax2.legend(loc="upper right", fontsize=8.5, framealpha=0.95)
    ax2.grid(color="#E8E8E8", lw=0.6)
    ax2.set_axisbelow(True)
    ax2.text(
        0.03,
        0.03,
        f"Spearman ρ vs presence (n={n7}, excl. ampicillin):\n"
        f"600M  ρ={r600:.2f} (p={p600:.3g})     6B  ρ={r6b:.2f} (p={p6b:.3g})\n"
        "open markers / red labels: Δ sign flips vs 600M (*)",
        transform=ax2.transAxes,
        fontsize=7.8,
        va="bottom",
        ha="left",
        bbox={"facecolor": "white", "edgecolor": "#CCCCCC", "alpha": 0.9, "pad": 4},
    )

    fig.suptitle(
        "Family-split extrapolation region: ESMC embeddings vs presence baseline (E. coli, logreg)",
        fontsize=12,
        x=0.09,
        ha="left",
        y=0.97,
    )
    fig.savefig(OUT, dpi=220)
    print(f"wrote {OUT}")
    print(f"600M rho={r600:.4f} p={p600:.4g} n={n7}; 6B rho={r6b:.4f} p={p6b:.4g}")
    for row in zip(drugs, presence, emb600, emb6b, delta600, delta6b, flip):
        print(row)


if __name__ == "__main__":
    main()
