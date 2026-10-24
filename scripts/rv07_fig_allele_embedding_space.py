#!/usr/bin/env python
"""Allele embedding-space geometry figure (matplotlib, English labels, dpi>=200).

fig_allele_embedding_space.png — three panels:
  A) UMAP 2-D projection of the ESMC-600M allele embeddings, coloured by
     beta-lactamase family (TEM / SHV / CTX-M / KPC / OXA / CMY / other);
     CTX-M drawn as stars, five reference alleles annotated.
  B) Original-space distance between family centroids (L2-normalised 1152-d)
     — the quantitative "who is whose neighbour" read-out behind panel A.
  C) Within-family distance-to-medoid distributions for TEM / SHV / CTX-M.

Geometry caveat carried into the caption: family-level clustering is not a
functional ordering, and raw centroid proximity does not by itself explain
cross-family zero-shot transfer.

Data: results/embeddings/esmc600m_allele.npz (ids + 1152-d residue mean-pool).
One point per unique protein sequence: the cache holds 354 allele ids but only
342 unique sequences (12 unnumbered family-level calls duplicate a numbered
allele, e.g. CTX-M == CTX-M-15); the numbered allele is kept.
Usage (repo root): .venv/bin/python scripts/rv07_fig_allele_embedding_space.py
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parents[1]
DEFAULT_EMB = REPO / "results" / "embeddings" / "esmc600m_allele.npz"
DEFAULT_LABELS = REPO / "data" / "processed" / "bla_variant_labels.csv"
OUT = REPO / "figures" / "fig_allele_embedding_space.png"

TOKEN_RE = re.compile(r"([A-Za-z]+)")
# token -> display group; everything else collapses to "Other"
GROUP_OF_TOKEN = {
    "TEM": "TEM",
    "SHV": "SHV",
    "CTX": "CTX-M",
    "KPC": "KPC",
    "OXA": "OXA",
    "CMY": "CMY",
}
GROUPS = ["TEM", "SHV", "CTX-M", "KPC", "OXA", "CMY", "Other"]
# Tableau-10 hues, consistent with scripts/rv05_figures.py / rv06
COLOR = {
    "TEM": "#4C78A8",
    "SHV": "#F58518",
    "CTX-M": "#E45756",
    "KPC": "#54A24B",
    "OXA": "#B279A2",
    "CMY": "#FF9DA6",
    "Other": "#BAB0AC",
}
MARKER = {"CTX-M": "*"}
# annotated reference alleles and their label offsets in points (dx, dy)
ANNOTATE = {
    "TEM-1": (14, 16),
    "SHV-1": (-4, -26),
    "CTX-M-15": (16, 18),
    "KPC-2": (-54, 26),
    "KPC-31": (-8, -36),
}
SEED = 42
N_NEIGHBORS = 15
MIN_DIST = 0.5


def family_token(allele_id: str) -> str:
    """Leading alphabetic run, upper-cased ('CTX-M-15' -> 'CTX'); repo convention."""
    m = TOKEN_RE.match(str(allele_id))
    return m.group(1).upper() if m else ""


def display_group(allele_id: str) -> str:
    return GROUP_OF_TOKEN.get(family_token(allele_id), "Other")


def load_allele_sequences(fa_path: Path) -> dict[str, str]:
    """FASTA -> {allele_id: sequence} (header token is the allele id)."""
    seqs: dict[str, str] = {}
    name: str | None = None
    buf: list[str] = []
    for line in fa_path.read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(buf)
            name = line[1:].strip().split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def dedupe_by_sequence(
    ids: list[str], emb: np.ndarray, seqs: dict[str, str]
) -> tuple[list[str], np.ndarray, int]:
    """One row per unique sequence; the numbered allele wins over its bare twin."""
    by_seq: dict[str, list[str]] = {}
    for a in ids:
        by_seq.setdefault(seqs[a], []).append(a)

    kept: list[str] = []
    for members in by_seq.values():
        if len(members) == 1:
            kept.append(members[0])
            continue
        numbered = [m for m in members if any(c.isdigit() for c in m)]
        kept.append(sorted(numbered, key=len)[-1] if numbered else sorted(members)[-1])
    order = {a: i for i, a in enumerate(ids)}
    kept.sort(key=order.__getitem__)
    idx = [order[a] for a in kept]
    return kept, emb[idx], len(ids) - len(kept)


def project(emb: np.ndarray, backend: str, seed: int) -> tuple[np.ndarray, str]:
    """2-D projection; 'umap' falls back to PCA when umap-learn is unavailable."""
    if backend == "umap":
        try:
            import umap
        except ImportError:
            print("umap-learn not installed -> PCA fallback", file=sys.stderr)
        else:
            red = umap.UMAP(
                n_neighbors=N_NEIGHBORS, min_dist=MIN_DIST, metric="euclidean",
                random_state=seed,
            ).fit_transform(emb)
            return np.asarray(red, dtype=float), "UMAP"
    from sklearn.decomposition import PCA

    red = PCA(n_components=2, random_state=seed).fit_transform(emb)
    return np.asarray(red, dtype=float), "PCA"


def l2_normalise(x: np.ndarray) -> np.ndarray:
    return x / np.linalg.norm(x, axis=1, keepdims=True)


def medoid_distances(x: np.ndarray) -> tuple[np.ndarray, int]:
    """Euclidean distance of every row to the family medoid (min summed dist)."""
    d = np.linalg.norm(x[:, None, :] - x[None, :, :], axis=-1)
    m = int(d.sum(axis=1).argmin())
    return d[m], m


def check_against_labels(ids: list[str], labels_path: Path) -> int:
    """Cross-check display groups against bla_variant_labels.gene_family."""
    if not labels_path.exists():
        return 0
    import csv

    mine = {a: display_group(a) for a in ids}
    n = 0
    with labels_path.open() as fh:
        for row in csv.DictReader(fh):
            allele, fam = row["allele"], row["gene_family"]
            if allele not in mine:
                continue
            n += 1
            if family_token(fam) != family_token(allele):
                raise SystemExit(f"label/token mismatch: {allele} vs gene_family={fam}")
    return n


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--emb", type=Path, default=DEFAULT_EMB)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--proj", choices=("umap", "pca"), default="umap")
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args(argv)

    if not args.emb.exists():
        raise SystemExit(
            f"missing {args.emb}\n"
            "scp -o BatchMode=yes win4070:~/amr-plm/results/embeddings/"
            "esmc600m_allele.npz results/embeddings/"
        )
    raw = np.load(args.emb)
    ids = [str(x) for x in raw["ids"]]
    emb = np.asarray(raw["embedding"], dtype=np.float64)
    if emb.shape[1] != 1152:
        raise SystemExit(f"unexpected embedding dim {emb.shape}")

    fa_path = args.emb.parents[2] / "data" / "processed" / "allele_seqs.fa"
    seqs = load_allele_sequences(fa_path) if fa_path.exists() else {}
    if seqs and set(seqs) != set(ids):
        raise SystemExit("allele_seqs.fa ids disagree with embedding ids")
    if seqs:
        ids_u, emb_u, dropped = dedupe_by_sequence(ids, emb, seqs)
    else:
        ids_u, emb_u, dropped = list(ids), emb, 0

    n_labelled = check_against_labels(ids_u, args.labels)
    groups = np.array([display_group(a) for a in ids_u])
    counts = {g: int((groups == g).sum()) for g in GROUPS}

    red, method = project(emb_u, args.proj, args.seed)
    norm = l2_normalise(emb_u)

    # original-space family centroids (L2-normalised)
    cent = {g: norm[groups == g].mean(axis=0) for g in GROUPS}
    cent_d = {
        a: {b: float(np.linalg.norm(cent[a] - cent[b])) for b in GROUPS}
        for a in GROUPS
    }

    # within-family distance to medoid (TEM / SHV / CTX-M)
    spread: dict[str, np.ndarray] = {}
    medoid_name: dict[str, str] = {}
    for g in ("TEM", "SHV", "CTX-M"):
        idx = np.flatnonzero(groups == g)
        d, m = medoid_distances(norm[idx])
        spread[g] = d
        medoid_name[g] = ids_u[idx[m]]

    # ---------------- figure ----------------
    fig = plt.figure(figsize=(16.4, 6.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.55, 0.78, 0.85], wspace=0.28)
    ax = fig.add_subplot(gs[0, 0])
    axh = fig.add_subplot(gs[0, 1])
    axv = fig.add_subplot(gs[0, 2])

    # panel A: Other first so named families stay on top
    for g in sorted(GROUPS, key=lambda x: x == "Other"):
        m = groups == g
        ax.scatter(
            red[m, 0], red[m, 1],
            s=210 if g == "CTX-M" else (34 if g != "Other" else 22),
            c=COLOR[g], marker=MARKER.get(g, "o"),
            label=f"{g} (n={counts[g]})",
            alpha=0.95 if g != "Other" else 0.75,
            edgecolors="k" if g != "Other" else "none",
            linewidths=0.5, zorder=4 if g != "Other" else 2,
        )

    pos = {a: red[i] for i, a in enumerate(ids_u)}
    for name, (dx, dy) in ANNOTATE.items():
        if name not in pos:
            continue
        x, y = pos[name]
        ax.annotate(
            name, xy=(x, y), xytext=(dx, dy), textcoords="offset points",
            fontsize=9, fontweight="bold", color="#222222", zorder=6,
            arrowprops=dict(arrowstyle="-", lw=0.9, color="#333333",
                            shrinkA=0, shrinkB=3),
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#BBBBBB", alpha=0.9),
        )
    ax.set_xlabel("UMAP 1", fontsize=10)
    ax.set_ylabel("UMAP 2", fontsize=10)
    ax.set_title(
        f"A  ESMC-600M allele embedding space ({method}, n={len(ids_u)})",
        loc="left", fontsize=11.5,
    )
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(loc="upper right", fontsize=8.4, framealpha=0.95, borderpad=0.5)

    # panel B: original-space centroid distance matrix
    mat = np.array([[cent_d[a][b] for b in GROUPS] for a in GROUPS])
    np.fill_diagonal(mat, np.nan)
    vmin, vmax = float(np.nanmin(mat)), float(np.nanmax(mat))
    im = axh.imshow(mat, cmap="YlOrRd", vmin=vmin, vmax=vmax)
    axh.set_xticks(range(len(GROUPS)), GROUPS, rotation=40, ha="right", fontsize=8.5)
    axh.set_yticks(range(len(GROUPS)), GROUPS, fontsize=8.5)
    for i in range(len(GROUPS)):
        for j in range(len(GROUPS)):
            if i == j:
                continue
            axh.text(
                j, i, f"{mat[i, j]:.2f}", ha="center", va="center", fontsize=7.8,
                color="white" if mat[i, j] > vmin + 0.62 * (vmax - vmin) else "#333333",
            )
    axh.set_title(
        "B  Family-centroid distance (orig. 1152-d)", loc="left", fontsize=11.5
    )
    cb = fig.colorbar(im, ax=axh, fraction=0.046, pad=0.03)
    cb.set_label("Euclidean distance", fontsize=8.5)
    cb.ax.tick_params(labelsize=7.5)

    # panel C: within-family distance to medoid
    order_c = ["TEM", "SHV", "CTX-M"]
    parts = axv.violinplot(
        [spread[g] for g in order_c], positions=range(len(order_c)),
        showmeans=False, showmedians=True, showextrema=False, widths=0.82,
    )
    for body, g in zip(parts["bodies"], order_c):
        body.set_facecolor(COLOR[g])
        body.set_alpha(0.55)
        body.set_edgecolor(COLOR[g])
        body.set_linewidth(1.4)
    parts["cmedians"].set_color("#222222")
    parts["cmedians"].set_linewidth(1.4)
    rng = np.random.default_rng(args.seed)
    for i, g in enumerate(order_c):
        d = spread[g]
        axv.scatter(
            i + rng.uniform(-0.13, 0.13, size=d.size), d, s=9,
            c=COLOR[g], alpha=0.7, edgecolors="none", zorder=3,
        )
        axv.text(
            i, -0.055 * d.max(), f"medoid\n{medoid_name[g]}",
            ha="center", va="top", fontsize=7.4, color="#444444",
        )
    axv.set_xticks(range(len(order_c)), [f"{g} (n={counts[g]})" for g in order_c])
    axv.set_ylabel("distance to family medoid", fontsize=9.5)
    axv.set_title(
        "C  Within-family spread (TEM / SHV / CTX-M)", loc="left", fontsize=11.5
    )
    axv.margins(y=0.14)
    axv.grid(axis="y", color="#EAEAEA", lw=0.6)
    axv.set_axisbelow(True)
    for s in ("top", "right"):
        axv.spines[s].set_visible(False)
    axv.text(
        0.03, 0.97,
        "L2-normalised 1152-d, Euclidean\n(lower = tighter family)",
        transform=axv.transAxes, fontsize=7.8, va="top", ha="left",
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#CCCCCC", alpha=0.9),
    )

    fig.suptitle(
        "Allele embedding geometry: family-level clustering and within-family gradients",
        fontsize=13, x=0.012, ha="left", y=0.985,
    )
    fig.subplots_adjust(left=0.045, right=0.965, top=0.88, bottom=0.17)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, dpi=220)
    print(f"wrote {args.out}")

    # ---------------- QC ----------------
    print(f"ids={len(ids)} unique_sequences={len(ids_u)} dropped_twin_calls={dropped}")
    print(f"method={method} seed={args.seed} n_neighbors={N_NEIGHBORS} min_dist={MIN_DIST}")
    print(f"label_rows_checked={n_labelled}")
    print("counts:", counts)
    print("centroid distance to CTX-M (orig 1152-d):")
    for g in GROUPS:
        if g != "CTX-M":
            print(f"  {g:7s} {cent_d['CTX-M'][g]:.4f}")
    order = sorted((g for g in GROUPS if g != "CTX-M"), key=lambda g: cent_d["CTX-M"][g])
    print(f"  nearest family centroid to CTX-M: {order[0]} ({cent_d['CTX-M'][order[0]]:.4f})")
    for g in order_c:
        d = spread[g]
        print(
            f"  {g:6s} n={d.size:3d} medoid={medoid_name[g]:10s} "
            f"mean={d.mean():.4f} median={np.median(d):.4f} "
            f"p90={np.percentile(d, 90):.4f} max={d.max():.4f}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
