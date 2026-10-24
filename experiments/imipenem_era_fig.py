#!/usr/bin/env python3
"""Figure: imipenem era-switch case cell (time fold, Escherichia coli).

Two-panel visualization of the Ec imipenem time-fold diagnosis from
results/embed_baseline/time_mechanism.md §4 — the largest negative
Δ(embedding−presence) cell (logreg Δ = −0.80, presence AUROC 1.000 vs
embedding AUROC 0.199):

- Panel A: carbapenemase allele composition of the train-R (24) vs test-R (69)
  genomes as stacked bars (KPC era → NDM era switch). Each genome is counted
  once under its carbapenemase allele; the 10 test-R genomes that co-carry
  OXA-48-like OXA-181 are counted under their NDM allele.
- Panel B: per-genome mean-logreg score ranking (seeds 42/43/44) of the 73 test
  genomes for the embedding head vs the presence one-hot head, R red / S blue.
  The embedding head ranks the 3 clonal CMY-2 S genomes (562.45846/51/52) above
  all 69 R genomes — the reverse-ordering evidence for the −0.80 cell.

Scores are recomputed with the exact 16/20 kernels (same features npz, same
frozen split, logreg seeds 42/43/44); AUROC is asserted against the published
0.199 / 1.000. Per-genome scores are written to
results/embed_baseline/fig_imipenem_era_scores.csv for provenance.

Usage (repo root): .venv/bin/python experiments/imipenem_era_fig.py
"""
from __future__ import annotations

import csv
import importlib.util
import sys
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_VARIANTS = REPO / "data/processed/amrfinder_variants.csv"
DEFAULT_SPLIT = REPO / "data/processed/splits/time.npz"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
OUT_FIG = REPO / "figures/fig_imipenem_era.png"
OUT_CSV = REPO / "results/embed_baseline/fig_imipenem_era_scores.csv"

SPECIES = "Escherichia coli"
DRUG = "imipenem"
SEEDS = (42, 43, 44)
AUROC_EMB_EXPECTED = 0.199
AUROC_PRE_EXPECTED = 1.000
CARB_PREFIXES = ("KPC", "NDM", "IMI", "SME", "GIM", "SIM", "VIM", "IMP")
OXA48_LIKE = ("OXA-48", "OXA-181", "OXA-232", "OXA-244", "OXA-546")

C_R, C_S = "#c0392b", "#2e6da4"
C_NONE = "#bdc3c7"
CARB_COLORS = {
    "KPC-2": "#e67e22", "KPC-3": "#d35400",
    "NDM-1": "#16a085", "NDM-4": "#45b39d", "NDM-5": "#1a5276",
    "NDM-7": "#5dade2", "NDM-9": "#85c1e9",
    "no carbapenemase": C_NONE,
}


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def is_carbapenemase(allele: str) -> bool:
    return allele.split("-")[0] in CARB_PREFIXES or allele.startswith(OXA48_LIKE)


def primary_carbapenemase(alleles: set[str]) -> str:
    """One label per genome: the NDM/KPC/... allele; OXA-181 co-carriage folds
    into the NDM allele (every OXA-181 carrier in this cell also carries NDM)."""
    carb = sorted(a for a in alleles if is_carbapenemase(a))
    if not carb:
        return "no carbapenemase"
    primary = [a for a in carb if not a.startswith("OXA-")]
    return primary[0] if primary else carb[0]


def main() -> int:
    m16 = load_script("kmer16", REPO / "scripts/16_kmer_baseline.py")
    m17 = load_script("amr17b", REPO / "scripts/17b_embed_alleles.py")
    m20 = load_script("amr20", REPO / "scripts/20_embed_baseline.py")

    labels = pd.read_csv(DEFAULT_LABELS, dtype=str, keep_default_na=False)
    variants = pd.read_csv(DEFAULT_VARIANTS, dtype=str, keep_default_na=False)
    sp = dict(np.load(DEFAULT_SPLIT, allow_pickle=False))

    cells = np.flatnonzero(labels.species.eq(SPECIES) & labels.drug.eq(DRUG))
    tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
    te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
    tr_lab, te_lab = labels.iloc[tr], labels.iloc[te]
    y_tr = tr_lab.sir.eq("R").to_numpy(dtype=int)
    y_te = te_lab.sir.eq("R").to_numpy(dtype=int)
    tr_g, te_g = tr_lab.genome_id.tolist(), te_lab.genome_id.tolist()
    assert (len(tr), int(y_tr.sum())) == (1599, 24), (len(tr), y_tr.sum())
    assert (len(te), int(y_te.sum()), int((y_te == 0).sum())) == (73, 69, 4)

    # per-genome scores (exact reproduction of time_mechanism_oov.imipenem_diagnosis)
    from sklearn.feature_extraction import DictVectorizer

    lookup, _ = m20.load_feature_lookup(DEFAULT_FEATURES)
    x_tr, miss_tr = m20.feature_matrix(lookup, tr_g)
    x_te, miss_te = m20.feature_matrix(lookup, te_g)
    mean_e = np.mean(np.stack(m16._seed_scores("logreg", x_tr, y_tr, x_te, SEEDS)), axis=0)
    auroc_e = float(m16.metric_fn("auroc", y_te, mean_e))

    inv = pd.read_csv(REPO / "data/processed/audit_v3/gene_inventory.csv",
                      dtype=str, keep_default_na=False)
    presence = m16.feature_records(inv)
    vec = DictVectorizer(sparse=True)
    xp_tr = vec.fit_transform([presence.get(g, {}) for g in tr_g])
    xp_te = vec.transform([presence.get(g, {}) for g in te_g])
    mean_p = np.mean(np.stack(m16._seed_scores("logreg", xp_tr, y_tr, xp_te, SEEDS)), axis=0)
    auroc_p = float(m16.metric_fn("auroc", y_te, mean_p))

    assert round(auroc_e, 3) == AUROC_EMB_EXPECTED, auroc_e
    assert round(auroc_p, 3) == AUROC_PRE_EXPECTED, auroc_p
    print(f"AUROC embedding={auroc_e:.3f} presence={auroc_p:.3f} "
          f"(missing embeddings train/test: {miss_tr}/{miss_te})")

    records_a = m17.protein_allele_rows(variants).groupby("genome_id")["allele_id"].apply(set).to_dict()

    # ---- panel A data: carbapenemase composition of train-R / test-R
    def r_composition(lab: pd.DataFrame) -> Counter:
        counter: Counter = Counter()
        for g in lab.loc[lab.sir.eq("R"), "genome_id"]:
            counter[primary_carbapenemase(records_a.get(g, set()))] += 1
        return counter

    comp_tr, comp_te = r_composition(tr_lab), r_composition(te_lab)
    n_oxa181_te = sum(
        1 for g in te_lab.loc[te_lab.sir.eq("R"), "genome_id"]
        if any(a.startswith("OXA-181") for a in records_a.get(g, set())))
    order = [k for k in ("KPC-2", "KPC-3", "NDM-1", "NDM-4", "NDM-5", "NDM-7", "NDM-9",
                         "no carbapenemase") if comp_tr.get(k, 0) or comp_te.get(k, 0)]
    print("train-R composition:", dict(comp_tr))
    print("test-R composition:", dict(comp_te), f"(OXA-181 co-carriage: {n_oxa181_te})")

    # ---- panel B data: test-genome ranking table
    rank_e = np.argsort(np.argsort(-mean_e)) + 1
    rank_p = np.argsort(np.argsort(-mean_p)) + 1
    rows = []
    for i, g in enumerate(te_g):
        alleles = sorted(records_a.get(g, set()))
        rows.append({
            "genome_id": g,
            "sir": "R" if y_te[i] else "S",
            "score_embedding": f"{mean_e[i]:.6f}",
            "score_presence": f"{mean_p[i]:.6f}",
            "rank_embedding": int(rank_e[i]),
            "rank_presence": int(rank_p[i]),
            "n_alleles": len(alleles),
            "carbapenemase": primary_carbapenemase(set(alleles)),
            "cmy2_only": int(alleles == ["CMY-2"]),
            "alleles": ";".join(alleles),
        })
    with OUT_CSV.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    top3 = sorted((r for r in rows if r["sir"] == "S"), key=lambda r: int(r["rank_embedding"]))[:3]
    print("top-3 embedding ranks among S:", [(r["genome_id"], r["rank_embedding"], r["alleles"])
                                             for r in top3])

    # ---- figure
    fig, (ax_a, ax_e, ax_p) = plt.subplots(
        1, 3, figsize=(12.0, 4.2), gridspec_kw={"width_ratios": [0.85, 1.1, 1.1]})

    # panel A: stacked bars
    bottoms = np.zeros(2)
    x_pos = np.array([0.0, 1.0])
    width = 0.62
    for key in order:
        vals = np.array([comp_tr.get(key, 0), comp_te.get(key, 0)], dtype=float)
        ax_a.bar(x_pos, vals, width, bottom=bottoms,
                 color=CARB_COLORS.get(key, "#7f8c8d"), edgecolor="white",
                 linewidth=0.6, label=key)
        for xi, (v, b) in enumerate(zip(vals, bottoms)):
            if v >= 3:
                ax_a.text(x_pos[xi], b + v / 2, f"{int(v)}", ha="center", va="center",
                          color="white", fontsize=8, fontweight="bold")
        bottoms += vals
    ax_a.set_xticks(x_pos)
    ax_a.set_xticklabels(["Train R\n(n=24, ≤2017)", "Test R\n(n=69, 2018–22)"], fontsize=9)
    ax_a.set_ylabel("R genomes (carbapenemase)", fontsize=9)
    ax_a.set_title("A  Carbapenemase era switch\nKPC-era train → NDM-era test", fontsize=10)
    ax_a.legend(fontsize=7.5, loc="upper right", framealpha=0.9)
    ax_a.text(0.5, -0.30, f"test: {n_oxa181_te}/69 R co-carry OXA-181 (counted under NDM)",
              transform=ax_a.transAxes, ha="center", fontsize=7.5, color="#555555")

    # panel B: score rankings
    def rank_panel(ax, scores, ranks, title):
        for i in range(len(scores)):
            ax.plot([ranks[i], ranks[i]], [0, scores[i]],
                    color=C_R if y_te[i] else C_S, alpha=0.25, linewidth=0.8)
            ax.scatter(ranks[i], scores[i], s=14,
                       color=C_R if y_te[i] else C_S, edgecolors="none", zorder=3)
        ax.set_xlim(0, 76)
        ax.set_ylim(-0.03, 1.05)
        ax.set_xlabel("test genome rank (by score)", fontsize=9)
        ax.set_title(title, fontsize=10)
        ax.grid(alpha=0.2, linewidth=0.5)
        ax.axhline(0.5, color="#999999", linewidth=0.7, linestyle=":")

    rank_panel(ax_e, mean_e, rank_e, f"B  Embedding head\nAUROC {auroc_e:.3f}")
    rank_panel(ax_p, mean_p, rank_p, "Presence one-hot\nAUROC 1.000")
    ax_e.set_ylabel("mean logreg score (seeds 42/43/44)", fontsize=9)

    # annotate the 3 clonal CMY-2 S genomes at embedding ranks 1–3
    cmy2 = [r for r in rows if r["cmy2_only"] and r["sir"] == "S"]
    cmy2_ranks = sorted(int(r["rank_embedding"]) for r in cmy2)
    assert cmy2_ranks == [1, 2, 3], cmy2_ranks
    top1 = float(np.max(mean_e))
    ax_e.annotate("3 clonal CMY-2 S:\nranks 1–3 of 73,\nabove all 69 R",
                  xy=(3.4, top1 + 0.012), xytext=(4.5, 0.52), fontsize=7.5, color=C_S,
                  arrowprops=dict(arrowstyle="->", color=C_S, linewidth=1.0,
                                  shrinkA=4, shrinkB=2))
    ax_e.scatter(cmy2_ranks,
                 [float(r["score_embedding"]) for r in sorted(cmy2, key=lambda r: r["rank_embedding"])],
                 s=85, facecolors="none", edgecolors=C_S, linewidths=1.5, zorder=4)

    # zoom inset on embedding ranks 1–12 — where the reversal actually lives
    ax_ins = ax_e.inset_axes([0.36, 0.40, 0.60, 0.40])
    for i in range(len(mean_e)):
        if rank_e[i] <= 12:
            ax_ins.plot([rank_e[i], rank_e[i]], [0, mean_e[i]],
                        color=C_R if y_te[i] else C_S, alpha=0.3, linewidth=1.0)
            ax_ins.scatter(rank_e[i], mean_e[i], s=26,
                           color=C_R if y_te[i] else C_S, edgecolors="none", zorder=3)
    ax_ins.set_xlim(0, 13)
    ax_ins.set_ylim(-0.004, max(top1 * 1.35, 0.01))
    ax_ins.set_title("ranks 1–12 (zoom)", fontsize=7.5)
    ax_ins.tick_params(labelsize=7)
    ax_ins.grid(alpha=0.2, linewidth=0.4)

    # R/S legend (placed on the presence panel, whose upper right is empty)
    from matplotlib.lines import Line2D

    handles = [Line2D([], [], marker="o", linestyle="", color=C_R, label="R (n=69)"),
               Line2D([], [], marker="o", linestyle="", color=C_S, label="S (n=4)")]
    ax_p.legend(handles=handles, fontsize=8, loc="upper right", framealpha=0.9)

    fig.suptitle("Ec imipenem time fold: embedding head is reversed by the KPC→NDM era switch "
                 "(post-hoc diagnosis, time_mechanism.md §4)", fontsize=10.5, y=1.02)
    fig.tight_layout()
    OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_FIG, dpi=200, bbox_inches="tight")
    print(f"wrote {OUT_FIG}")
    print(f"wrote {OUT_CSV} ({len(rows)} test genomes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
