#!/usr/bin/env python
"""Review-hardening P2: main figures (matplotlib, English labels, dpi>=200).

a) fig_g4_forest.png        G4 five-tier forest of ΔAUROC(ft − presence) with
                            grouped paired-bootstrap 95% CI, 39 cells (best
                            auroc_presence row per cell).
b) fig_crossprotein.png     Cross-protein zero-shot Spearman: TEM-1 ×4 +
                            zero_shot_extended 8 assays × 3 models (12 unique
                            assays; data contain no duplicate — see caption).
c) fig_s181t.png            S181T positioning across the three evidence lines
                            (600M full scan / 6B full scan / ProSST panel).
d) fig_g3b_scorers.png      G3b four-scorer AUROC bars + CI + baseline lines.
e) fig_kpc2_scan_d178y.png  D178Y in the 6B and ProSST full-scan distributions.

(c)–(e) read ProSST from the ``*_tied`` artifacts only — erratum
``prosst_untied_head_2026-11-02`` retired every pre-tied ProSST number.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
FT_PD = REPO / "results" / "ft_paired_delta"
FIG = REPO / "figures"
G3B = REPO / "results" / "g3b_kpc2"
ZS_EXT = REPO / "results" / "zero_shot_extended"
ZS_TEM1 = REPO / "results" / "zero_shot_tem1_calibration"
# Erratum prosst_untied_head_2026-11-02: ProSST artifacts are read from the *_tied
# files. The pre-tied CSVs (scores.csv, prosst-2048__kpc2_full_scan.csv,
# prosst_g3b_ci_B10000.csv, prosst_design_check/scores.csv) came from a randomly
# initialised LM head and are audit-only — never plot from them.
PANEL = REPO / "results" / "prosst_kpc_panel" / "scores_tied.csv"
DESIGN = REPO / "results" / "prosst_design_check" / "scores_tied.csv"
AUROC_V2 = REPO / "results" / "g3b_kpc2" / "g3b_auroc_summary_v2.csv"
PROSST_CI_TIED = REPO / "results" / "g3b_kpc2" / "prosst_g3b_ci_B10000_tied.csv"
PROSST_SCAN_TIED = REPO / "results" / "g3b_kpc2" / "prosst-2048__kpc2_full_scan_tied.csv"
ERRATUM_ID = "prosst_untied_head_2026-11-02"

TIER_FILES = [
    ("ft_tier1", "tier1 frozen-600M+head", "paired_delta_ft_tier1_vs_presence.csv"),
    ("ft01", "tier2 LoRA-600M", "paired_delta_ft01_vs_presence.csv"),
    ("ft02", "tier3 fullFT-300M", "paired_delta_ft02_vs_presence.csv"),
    ("ft_tier4", "tier4 fullFT-600M", "paired_delta_ft_tier4_vs_presence.csv"),
    ("ft03", "tier5 multitask-ordinal", "paired_delta_ft03_vs_presence.csv"),
]
TIER_COLORS = {
    "ft_tier1": "#4C78A8",
    "ft01": "#59A14F",
    "ft02": "#F28E2B",
    "ft_tier4": "#E15759",
    "ft03": "#B07AA1",
}
MODEL_COLORS = {"esm2-650m": "#4C78A8", "esmc-600m": "#F28E2B", "esmc-6b": "#59A14F"}
MODEL_MARKERS = {"esm2-650m": "o", "esmc-600m": "s", "esmc-6b": "^"}
ASSAY_LABELS = {
    "BLAT_ECOLX_Deng_2012": "TEM-1 · Deng 2012",
    "BLAT_ECOLX_Firnberg_2014": "TEM-1 · Firnberg 2014",
    "BLAT_ECOLX_Jacquier_2013": "TEM-1 · Jacquier 2013",
    "BLAT_ECOLX_Stiffler_2015": "TEM-1 · Stiffler 2015",
    "A4GRB6_PSEAI_Chen_2020": "VIM-2 MBL (PSEAI)",
    "KKA2_KLEPN_Melnikov_2014": "APH(3')-Kleb",
    "AACC1_PSEAI_Dandage_2018": "AAC(6') (PSEAI)",
    "DYR_ECOLI_Thompson_2019": "E. coli DHFR",
    "MTH3_HAEAE_RockahShmuel_2015": "M.HaeIII MTase",
    "TPMT_HUMAN_Matreyek_2018": "TPMT (human)",
    "CP2C9_HUMAN_Amorosi_2021_activity": "CYP2C9 activity (human)",
    "RASH_HUMAN_Bandaru_2017": "HRAS (human)",
}
ASSAY_GROUP = {
    "BLAT_ECOLX_Deng_2012": "TEM-1",
    "BLAT_ECOLX_Firnberg_2014": "TEM-1",
    "BLAT_ECOLX_Jacquier_2013": "TEM-1",
    "BLAT_ECOLX_Stiffler_2015": "TEM-1",
    "A4GRB6_PSEAI_Chen_2020": "bacterial",
    "KKA2_KLEPN_Melnikov_2014": "bacterial",
    "AACC1_PSEAI_Dandage_2018": "bacterial",
    "DYR_ECOLI_Thompson_2019": "bacterial",
    "MTH3_HAEAE_RockahShmuel_2015": "bacterial",
    "TPMT_HUMAN_Matreyek_2018": "human",
    "CP2C9_HUMAN_Amorosi_2021_activity": "human",
    "RASH_HUMAN_Bandaru_2017": "human",
}
SPECIES_SHORT = {"Escherichia coli": "Ec", "Klebsiella pneumoniae": "Kp"}

FIG_BUILDERS: dict = {}  # populated after the builders are defined


def load_forest_cells() -> pd.DataFrame:
    rows = []
    for tier, tier_label, fname in TIER_FILES:
        df = pd.read_csv(FT_PD / fname)
        df = df[df["status"] == "OK"]
        for (species, drug), sub in df.groupby(["species", "drug"], sort=True):
            best = sub.loc[sub["auroc_presence"].idxmax()]
            rows.append(
                {
                    "tier": tier,
                    "tier_label": tier_label,
                    "species": species,
                    "drug": drug,
                    "model": best["model"],
                    "auroc_presence": float(best["auroc_presence"]),
                    "delta_auroc": float(best["delta_auroc"]),
                    "delta_ci_lo": float(best["delta_ci_lo"]),
                    "delta_ci_hi": float(best["delta_ci_hi"]),
                }
            )
    out = pd.DataFrame(rows)
    if len(out) != 39:
        raise SystemExit(f"expected 39 cells, got {len(out)}")
    return out


def fig_g4_forest() -> dict:
    cells = load_forest_cells()
    order = [t for t, _, _ in TIER_FILES]
    cells["tier_ord"] = cells["tier"].map({t: i for i, t in enumerate(order)})
    cells = cells.sort_values(["tier_ord", "delta_auroc"], kind="mergesort").reset_index(drop=True)
    cells["y"] = np.arange(len(cells))[::-1]

    fig, ax = plt.subplots(figsize=(11.5, 12.5))
    for tier, sub in cells.groupby("tier"):
        c = TIER_COLORS[tier]
        for _, r in sub.iterrows():
            sig_neg = r["delta_ci_hi"] < 0
            ax.errorbar(
                r["delta_auroc"],
                r["y"],
                xerr=[[r["delta_auroc"] - r["delta_ci_lo"]], [r["delta_ci_hi"] - r["delta_auroc"]]],
                fmt="o",
                color=c,
                markerfacecolor=c if sig_neg else "white",
                markersize=5.5,
               elinewidth=1.2,
                capsize=2,
                zorder=3,
            )
    labels = []
    for _, r in cells.iterrows():
        labels.append(f"{SPECIES_SHORT[r['species']]} · {r['drug']}  ({r['model']})")
    ax.set_yticks(cells["y"])
    ax.set_yticklabels(labels, fontsize=8)
    ax.axvline(0.0, color="black", lw=1.0, ls="--", zorder=1)
    ax.set_xlabel("ΔAUROC (fine-tuned head − presence baseline), grouped paired bootstrap 95% CI (B=10,000)")
    ax.set_title("G4 five-tier fine-tuning economics: ΔAUROC vs presence baseline (39 cells)", fontsize=12)

    ymin, ymax = -1, len(cells)
    for i, tier in enumerate(order):
        sub = cells[cells["tier"] == tier]
        y0, y1 = sub["y"].min() - 0.5, sub["y"].max() + 0.5
        if i % 2 == 0:
            ax.axhspan(y0, y1, color=TIER_COLORS[tier], alpha=0.06, zorder=0)
        ax.axhline(y0, color="grey", lw=0.6, zorder=0)
        label = sub["tier_label"].iloc[0]
        n_sig = int((sub["delta_ci_hi"] < 0).sum())
        n_pos = int((sub["delta_ci_lo"] > 0).sum())
        ax.text(
            1.01,
            (y0 + y1) / 2,
            f"{label}\n(sig. worse {n_sig}/{len(sub)}; sig. better {n_pos}/{len(sub)})",
            transform=ax.get_yaxis_transform(),
            va="center",
            fontsize=8.5,
            color=TIER_COLORS[tier],
        )
    ax.set_ylim(ymin, ymax)
    ax.grid(axis="x", alpha=0.25, zorder=0)
    fig.tight_layout()
    out = FIG / "fig_g4_forest.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    plt.close(fig)
    summary = {
        "n_cells": len(cells),
        "n_ci_lo_gt_0": int((cells["delta_ci_lo"] > 0).sum()),
        "n_ci_hi_lt_0": int((cells["delta_ci_hi"] < 0).sum()),
        "per_tier": cells.groupby("tier")
        .apply(lambda g: f"{int((g['delta_ci_lo'] > 0).sum())}/{len(g)} better, {int((g['delta_ci_hi'] < 0).sum())}/{len(g)} worse", include_groups=False)
        .to_dict(),
        "delta_range": (float(cells["delta_auroc"].min()), float(cells["delta_auroc"].max())),
    }
    return {"cells": cells, "summary": summary, "path": out}


def load_crossprotein() -> pd.DataFrame:
    tem1 = pd.read_csv(ZS_TEM1 / "g3a_spearman_summary.csv")
    tem1 = tem1[~tem1["model"].str.startswith("delta__")][["assay", "model", "n", "spearman_rho"]]
    tem1 = tem1.rename(columns={"spearman_rho": "rho"})
    tem1["ci_lo"] = np.nan
    tem1["ci_hi"] = np.nan
    ext = pd.read_csv(ZS_EXT / "summary.csv")[["assay", "model", "n", "rho", "ci_lo", "ci_hi"]]
    df = pd.concat([tem1, ext], ignore_index=True)
    models = ["esm2-650m", "esmc-600m", "esmc-6b"]
    df = df[df["model"].isin(models)]
    counts = df.groupby("assay")["model"].nunique()
    if not (counts == 3).all():
        raise SystemExit(f"assays missing models: {counts[counts != 3].to_dict()}")
    if len(df) != 36:
        raise SystemExit(f"expected 36 rows (12 assays x 3 models), got {len(df)}")
    return df


def fig_crossprotein() -> dict:
    df = load_crossprotein()
    by6b = df[df["model"] == "esmc-6b"].set_index("assay")["rho"]
    assays = list(by6b.sort_values().index)
    y = {a: i for i, a in enumerate(assays)}

    fig, ax = plt.subplots(figsize=(10.5, 7.2))
    for a in assays:
        g = ASSAY_GROUP[a]
        if g == "TEM-1":
            ax.axhspan(y[a] - 0.45, y[a] + 0.45, color="#4C78A8", alpha=0.07, zorder=0)
        elif g == "human":
            ax.axhspan(y[a] - 0.45, y[a] + 0.45, color="#E15759", alpha=0.07, zorder=0)
    for model in ["esm2-650m", "esmc-600m", "esmc-6b"]:
        sub = df[df["model"] == model].set_index("assay")
        xs = [sub.loc[a, "rho"] for a in assays]
        ys = [y[a] for a in assays]
        ax.scatter(
            xs, ys,
            color=MODEL_COLORS[model],
            marker=MODEL_MARKERS[model],
            s=58,
            label=model,
            zorder=3,
        )
        ok = [a for a in assays if np.isfinite(sub.loc[a, "ci_lo"])]
        if ok:
            xerr_lo = [sub.loc[a, "rho"] - sub.loc[a, "ci_lo"] for a in ok]
            xerr_hi = [sub.loc[a, "ci_hi"] - sub.loc[a, "rho"] for a in ok]
            ax.errorbar(
                [sub.loc[a, "rho"] for a in ok],
                [y[a] for a in ok],
                xerr=[xerr_lo, xerr_hi],
                fmt="none",
                ecolor=MODEL_COLORS[model],
                alpha=0.55,
                elinewidth=1.0,
                capsize=2,
                zorder=2,
            )
    ax.set_yticks(list(y.values()))
    ax.set_yticklabels([ASSAY_LABELS[a] for a in assays], fontsize=9.5)
    ax.set_ylim(-1.6, len(assays) - 0.5)
    ax.set_xlabel("Spearman ρ (masked-marginal ΔLLR vs DMS score)")
    ax.set_title("Cross-protein zero-shot ranking: 12 DMS assays × 3 protein LMs", fontsize=12)
    ax.legend(loc="lower right", fontsize=9, framealpha=0.9)
    ax.grid(axis="x", alpha=0.25, zorder=0)
    ax.text(
        0.01,
        0.015,
        "blue band: TEM-1 (BLAT) · red band: human proteins · unshaded: bacterial enzymes\n"
        "whiskers: bootstrap 95% CI where available (extended 8 assays)",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=8,
        color="grey",
    )
    fig.tight_layout()
    out = FIG / "fig_crossprotein.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    plt.close(fig)
    table = df.pivot(index="assay", columns="model", values="rho").loc[assays]
    return {"table": table, "path": out, "assays": assays}


def fig_s181t() -> dict:
    scan600 = pd.read_csv(G3B / "esmc-600m__kpc2_full_scan.csv")
    scan6b = pd.read_csv(G3B / "esmc-6b__kpc2_full_scan.csv")
    panel = pd.read_csv(PANEL)
    design = pd.read_csv(DESIGN)
    panel_ok = panel[panel["status"] == "ok"]
    if len(panel_ok) != 233:
        raise SystemExit(f"expected 233 ok panel rows from {PANEL.name}, got {len(panel_ok)}")

    v600 = float(scan600.loc[scan600["mutant"] == "S181T", "dllr"].iloc[0])
    v6b = float(scan6b.loc[scan6b["mutant"] == "S181T", "dllr"].iloc[0])
    rank600 = int((scan600["dllr"] > v600).sum() + 1)
    rank6b = int((scan6b["dllr"] > v6b).sum() + 1)
    n_scan = len(scan600)
    # Tied design-check score (erratum prosst_untied_head_2026-11-02). The legacy
    # untied value was +0.764249 / p97.4; the tied head puts S181T *below* the WT
    # anchor, so the third axis no longer supports the candidate.
    vp = float(design.loc[design["variant"] == "S181T", "prosst_score"].iloc[0])
    pct = (panel_ok["prosst_score"] < vp).mean() * 100
    n_higher = int((panel_ok["prosst_score"] > vp).sum())
    k31 = float(panel_ok.loc[panel_ok["variant"] == "KPC-31", "prosst_score"].iloc[0])
    k31_pct = (panel_ok["prosst_score"] < k31).mean() * 100

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.8))
    specs = [
        (axes[0], scan600["dllr"], v600, rank600, "#4C78A8", "600M full scan", f"ESMC-600M ΔLLR · S181T rank {rank600}/{n_scan}"),
        (axes[1], scan6b["dllr"], v6b, rank6b, "#59A14F", "6B full scan", f"ESMC-6B ΔLLR · S181T rank {rank6b}/{n_scan}"),
    ]
    for ax, vals, v, rank, color, title, subtitle in specs:
        ax.hist(vals, bins=60, color=color, alpha=0.65, edgecolor="white", linewidth=0.3)
        ax.axvline(v, color="black", lw=1.6)
        ax.annotate(
            f"S181T {v:+.3f}\n(top {100 * rank / n_scan:.1f}%)",
            xy=(v, ax.get_ylim()[1] * 0.9),
            xytext=(8, 0),
            textcoords="offset points",
            fontsize=8.5,
            va="top",
        )
        ax.set_title(f"{title}\n{subtitle}", fontsize=9.5)
        ax.set_xlabel("masked-marginal ΔLLR")
        ax.set_ylabel("single mutants" if ax is axes[0] else "")

    ax = axes[2]
    ax.hist(panel_ok["prosst_score"], bins=30, color="#B07AA1", alpha=0.65, edgecolor="white", linewidth=0.3)
    ax.axvline(vp, color="black", lw=1.6)
    ax.axvline(k31, color="grey", lw=1.2, ls=":")
    ax.annotate(
        f"S181T {vp:+.3f}\np{pct:.1f} ({n_higher}/233 higher)",
        xy=(vp, ax.get_ylim()[1] * 0.9),
        xytext=(8, 0),
        textcoords="offset points",
        fontsize=8.5,
        va="top",
    )
    # Under the tied head S181T and KPC-31 sit close together left of centre, so
    # the KPC-31 label goes right of its line at a different height (the old
    # -58pt offset made the two labels overlap once both values turned negative).
    ax.annotate(
        f"KPC-31 {k31:+.3f}\np{k31_pct:.0f}",
        xy=(k31, ax.get_ylim()[1] * 0.55),
        xytext=(8, 0),
        textcoords="offset points",
        fontsize=8,
        color="grey",
        va="top",
    )
    ax.set_title(
        "ProSST-2048 clinical panel, tied LM head (n=233 ok)\nprosst score (WT KPC-2 = 0)",
        fontsize=9.5,
    )
    ax.set_xlabel("prosst score")
    fig.suptitle(
        "S181T across three evidence lines — structural axis flipped under the tied LM head "
        f"(erratum {ERRATUM_ID})",
        fontsize=11,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    out = FIG / "fig_s181t.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    plt.close(fig)
    return {
        "path": out,
        "vp": vp,
        "v600": v600,
        "v6b": v6b,
        "rank600": rank600,
        "rank6b": rank6b,
        "n_scan": n_scan,
        "pct": pct,
        "n_higher": n_higher,
        "k31": k31,
        "k31_pct": k31_pct,
        "panel_source": PANEL.name,
        "design_source": DESIGN.name,
    }


def fig_g3b_scorers() -> dict:
    """Four-scorer G3b AUROC bars with bootstrap CI and the baseline lines.

    ESM rows come from g3b_auroc_summary_v2.csv (unchanged by the erratum); the
    ProSST row is read from prosst_g3b_ci_B10000_tied.csv, so all four rows are
    on one B=10,000 site-grouped bootstrap definition.
    """
    v2 = pd.read_csv(AUROC_V2)
    rows = v2[v2["baseline"] == "masked_marginal_dllr"].copy()
    tied = pd.read_csv(PROSST_CI_TIED).iloc[0]
    rows = rows[rows["model"] != "prosst-2048"]
    rows = pd.concat(
        [
            rows,
            pd.DataFrame(
                [
                    {
                        "model": "prosst-2048",
                        "baseline": "masked_marginal_dllr",
                        "auroc": float(tied["auroc"]),
                        "ci95_lo": float(tied["ci_lo"]),
                        "ci95_hi": float(tied["ci_hi"]),
                    }
                ]
            ),
        ],
        ignore_index=True,
    )
    order = ["esm2-650m", "esmc-600m", "esmc-6b", "prosst-2048"]
    rows["ord"] = rows["model"].map({m: i for i, m in enumerate(order)})
    rows = rows.sort_values("ord")

    base = v2[v2["model"] == "esm2-650m"].set_index("baseline")["auroc"]
    lines = {
        "random 0.5": float(base["random_expectation"]),
        "Ω-loop one-hot": float(base["onehot_omega_loop"]),
        "known-decision one-hot": float(base["onehot_known_decision"]),
    }

    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    colors = {"esm2-650m": "#4C78A8", "esmc-600m": "#F28E2B", "esmc-6b": "#59A14F", "prosst-2048": "#B07AA1"}
    for i, (_, r) in enumerate(rows.iterrows()):
        err = [[r["auroc"] - r["ci95_lo"]], [r["ci95_hi"] - r["auroc"]]]
        ax.bar(i, r["auroc"], color=colors[r["model"]], alpha=0.85, width=0.62)
        ax.errorbar(i, r["auroc"], yerr=err, fmt="none", ecolor="black", elinewidth=1.2, capsize=4)
        ax.text(i, r["auroc"] + 0.012, f"{r['auroc']:.3f}", ha="center", fontsize=9)
    for label, val in lines.items():
        ax.axhline(val, color="grey", lw=1.0, ls="--", zorder=0)
    from matplotlib.lines import Line2D

    handles = [
        Line2D([0], [0], color="grey", lw=1.0, ls="--", label=f"{label} = {val:.3f}")
        for label, val in lines.items()
    ]
    ax.legend(
        handles=handles,
        loc="upper left",
        fontsize=7.5,
        framealpha=0.9,
        borderpad=0.5,
        labelspacing=0.35,
    )
    ax.set_xticks(range(len(rows)))
    ax.set_xticklabels(rows["model"], fontsize=9)
    ax.set_ylabel("AUROC (beneficial vs rest)")
    ax.set_ylim(0.3, 0.9)
    ax.set_xlabel("B=10,000 site-grouped paired bootstrap 95% CI, seed 20261015")
    ax.set_title(
        f"KPC-2 full scan (n=5,567; 37 beneficial): four scorers\n"
        f"ProSST row = tied LM head (erratum {ERRATUM_ID})",
        fontsize=11,
    )
    ax.grid(axis="y", alpha=0.25, zorder=0)
    fig.tight_layout()
    out = FIG / "fig_g3b_scorers.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    plt.close(fig)
    return {
        "path": out,
        "auroc": dict(zip(rows["model"], rows["auroc"].round(6), strict=True)),
        "prosst_ci": [float(tied["ci_lo"]), float(tied["ci_hi"])],
        "baselines": lines,
    }


def fig_kpc2_scan_d178y() -> dict:
    """Where D178Y sits in the 6B and tied-ProSST full-scan distributions."""
    scan6b = pd.read_csv(G3B / "esmc-6b__kpc2_full_scan.csv")
    scanp = pd.read_csv(PROSST_SCAN_TIED)
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 3.9))
    specs = [
        (axes[0], scan6b, "esmc-6b", "#59A14F", "ESMC-6B masked-marginal ΔLLR"),
        (axes[1], scanp, "prosst-2048", "#B07AA1", "ProSST-2048 structural-token ΔLLR (tied LM head)"),
    ]
    readout = {}
    for ax, df, mut_col, color, title in specs:
        v = float(df.loc[df["mutant"] == "D178Y", "dllr"].iloc[0])
        rank = int((df["dllr"] > v).sum() + 1)
        n = len(df)
        ax.hist(df["dllr"], bins=60, color=color, alpha=0.65, edgecolor="white", linewidth=0.3)
        ax.axvline(v, color="black", lw=1.6)
        ax.annotate(
            f"D178Y {v:+.3f}\nrank {rank:,}/{n:,}",
            xy=(v, ax.get_ylim()[1] * 0.92),
            xytext=(8, 0),
            textcoords="offset points",
            fontsize=8.5,
            va="top",
        )
        ax.set_title(title, fontsize=9.5)
        ax.set_xlabel("ΔLLR")
        ax.set_ylabel("single mutants" if ax is axes[0] else "")
        readout[mut_col] = {"dllr": v, "rank": rank, "n": n}
    fig.suptitle(
        "D178Y (Ambler D179Y) in the KPC-2 single-mutant scan — both scorers place it "
        "below the median",
        fontsize=11,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    out = FIG / "fig_kpc2_scan_d178y.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    plt.close(fig)
    return {"path": out, "readout": readout, "prosst_source": PROSST_SCAN_TIED.name}


FIG_BUILDERS.update(
    {
        "fig_g4_forest": fig_g4_forest,
        "fig_crossprotein": fig_crossprotein,
        "fig_s181t": fig_s181t,
        "fig_g3b_scorers": fig_g3b_scorers,
        "fig_kpc2_scan_d178y": fig_kpc2_scan_d178y,
    }
)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument(
        "--figs",
        nargs="+",
        choices=sorted(FIG_BUILDERS),
        default=list(FIG_BUILDERS),
        help="which figures to (re)build; default all",
    )
    p.add_argument("--skip-s181t", action="store_true", help="deprecated alias of --figs without fig_s181t")
    args = p.parse_args()
    FIG.mkdir(parents=True, exist_ok=True)

    names = [n for n in FIG_BUILDERS if n in set(args.figs)]
    if args.skip_s181t:
        names = [n for n in names if n != "fig_s181t"]
    for name in names:
        result = FIG_BUILDERS[name]()
        print(f"[{name}] {result.pop('path')}")
        print(" ", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in result.items()})


if __name__ == "__main__":
    main()
