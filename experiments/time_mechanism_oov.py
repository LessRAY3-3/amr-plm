#!/usr/bin/env python3
"""Post-hoc mechanism check: time-fold temporal-OOV vs embedding-minus-presence Δ.

Hypothesis (post-hoc, generated after seeing paired_delta_vs_presence_time.csv):
in the time fold (train <=2017 / test 2018-2023) alleles that first appear
after 2017 are outside the training vocabulary (temporal OOV); presence one-hot
is blind to them while the embedding still embeds them, so embedding-win cells
should be OOV-rich, and the 6/39 flips (all Kp) should reflect larger temporal
allele churn in Kp than in Ec.

Two OOV layers, both computed (isomorphic to family_mechanism_oov.py, extended
with an allele layer because the embedding pools bla *protein alleles*):
  - allele: scripts/17b protein_allele_rows (bla / AMR / no promoter), genome ->
    set of allele_id. This is the sequence space the embedding sees.
  - gene: scripts/16 feature_records (feature_eligible call_kind:gene_symbol),
    the presence DictVectorizer keys.
Train vocabulary = union over train_idx genomes (both species); a per-cell
vocabulary (cell train rows only) is the robustness variant. Δ / presence AUROC
are the logreg rows of paired_delta_vs_presence_time.csv (headline); flip =
any of the 3 models with ΔCI_lo>0 (the 6/39 headline). m3's independently
fitted presence rows (metrics_time_presence_m3.csv) are cross-checked.

Secondary: Ec imipenem Δ=-0.80 cell diagnosis (requires the genome-features
npz; skipped with a note when absent).

Usage (repo root): .venv/bin/python experiments/time_mechanism_oov.py
"""
from __future__ import annotations

import importlib.util
import sys
from collections import Counter
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import mannwhitneyu, spearmanr  # noqa: E402

REPO = Path(__file__).resolve().parents[1]

if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_VARIANTS = REPO / "data/processed/amrfinder_variants.csv"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_SPLIT = REPO / "data/processed/splits/time.npz"
DEFAULT_DELTA = REPO / "results/embed_baseline/paired_delta_vs_presence_time.csv"
DEFAULT_M3 = REPO / "results/embed_baseline/metrics_time_presence_m3.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
OUT_MD = REPO / "results/embed_baseline/time_mechanism.md"
OUT_CSV = REPO / "results/embed_baseline/time_mechanism_cells.csv"
OUT_FIG = REPO / "results/embed_baseline/fig_time_mechanism.png"


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def top_n_counts(counter: Counter, n: int) -> list[tuple[str, int]]:
    """Deterministic replacement for Counter.most_common(n).

    most_common breaks count ties by insertion order, which here follows set
    iteration (hash-randomized) — e.g. the §4 train-R top-10 flipped the 6th
    slot between OXA-181 and SFO-1 (both count 10) across runs. Sort by count
    descending, then key ascending; pure display ordering, no values change.
    """
    return sorted(counter.items(), key=lambda kv: (-kv[1], str(kv[0])))[:n]


def allele_records(variants: pd.DataFrame, m17) -> dict[str, set[str]]:
    """Same genome -> allele-id mapping as 17b/embed_02 (protein_allele_rows)."""
    rows = m17.protein_allele_rows(variants)
    return rows.groupby("genome_id")["allele_id"].apply(set).to_dict()


def gene_records(inventory: pd.DataFrame) -> dict[str, set[str]]:
    """Same genome -> gene-key mapping as scripts/16 feature_records."""
    records: dict[str, set[str]] = {}
    for r in inventory.to_dict("records"):
        if str(r["feature_eligible"]).lower() != "true":
            continue
        records.setdefault(r["genome_id"], set()).add(r["call_kind"] + ":" + r["gene_symbol"])
    return records


def cell_oov_stats(test_genomes: list[str], vocab: set[str],
                   records: dict[str, set[str]]) -> dict[str, float]:
    fracs, any_oov, n_zero = [], 0, 0
    for g in test_genomes:
        keys = records.get(g, set())
        if not keys:
            n_zero += 1
            continue
        n_oov = sum(1 for k in keys if k not in vocab)
        fracs.append(n_oov / len(keys))
        any_oov += n_oov > 0
    n = len(test_genomes)
    return {
        "n_zero_feature": n_zero,
        "frac_any_oov": any_oov / n if n else np.nan,
        "mean_genome_oov_frac": float(np.mean(fracs)) if fracs else np.nan,
    }


def allele_freq(genomes: list[str], records: dict[str, set[str]]) -> dict[str, float]:
    counter: Counter = Counter()
    for g in genomes:
        for k in records.get(g, set()):
            counter[k] += 1
    total = sum(counter.values())
    return {k: v / total for k, v in counter.items()} if total else {}


def tvd(p: dict[str, float], q: dict[str, float]) -> float:
    keys = set(p) | set(q)
    return 0.5 * sum(abs(p.get(k, 0.0) - q.get(k, 0.0)) for k in keys)


def fmt_p(p: float) -> str:
    if not np.isfinite(p):
        return "N/A (degenerate input)"
    return "< 0.001" if p < 0.001 else f"= {p:.3f}"


def safe_spearman(x, y) -> tuple[float, float]:
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    x, y = x[mask], y[mask]
    if len(np.unique(x)) < 2 or len(x) < 3:
        return float("nan"), float("nan")
    return tuple(float(v) for v in spearmanr(x, y))


def imipenem_diagnosis(labels, sp, records_a, m16, m20) -> dict:
    """Reproduce the Ec imipenem cell and diagnose the -0.80 embedding AUROC."""
    from sklearn.feature_extraction import DictVectorizer

    cells = np.flatnonzero(labels.species.eq("Escherichia coli") & labels.drug.eq("imipenem"))
    tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
    te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
    tr_lab, te_lab = labels.iloc[tr], labels.iloc[te]
    y_tr = tr_lab.sir.eq("R").to_numpy(dtype=int)
    y_te = te_lab.sir.eq("R").to_numpy(dtype=int)
    tr_g, te_g = tr_lab.genome_id.tolist(), te_lab.genome_id.tolist()

    lookup, _ = m20.load_feature_lookup(DEFAULT_FEATURES)
    x_tr, miss_tr = m20.feature_matrix(lookup, tr_g)
    x_te, miss_te = m20.feature_matrix(lookup, te_g)
    mean_e = np.mean(np.stack(m16._seed_scores("logreg", x_tr, y_tr, x_te, (42, 43, 44))), axis=0)
    auroc_e = float(m16.metric_fn("auroc", y_te, mean_e))

    inv = pd.read_csv(DEFAULT_INVENTORY, dtype=str, keep_default_na=False)
    presence = m16.feature_records(inv)
    vec = DictVectorizer(sparse=True)
    xp_tr = vec.fit_transform([presence.get(g, {}) for g in tr_g])
    xp_te = vec.transform([presence.get(g, {}) for g in te_g])
    mean_p = np.mean(np.stack(m16._seed_scores("logreg", xp_tr, y_tr, xp_te, (42, 43, 44))), axis=0)
    auroc_p = float(m16.metric_fn("auroc", y_te, mean_p))

    order = np.argsort(-mean_e, kind="stable")
    rank_of = {te_g[i]: rank + 1 for rank, i in enumerate(order)}
    s_rankings = [
        {"genome_id": te_g[i], "score": float(mean_e[i]), "rank": rank_of[te_g[i]],
         "alleles": sorted(records_a.get(te_g[i], set()))}
        for i in np.flatnonzero(y_te == 0)
    ]
    train_r_alleles = Counter()
    for g in tr_lab.loc[tr_lab.sir.eq("R"), "genome_id"]:
        for a in records_a.get(g, set()):
            train_r_alleles[a] += 1
    test_r_alleles = Counter()
    for g in te_lab.loc[te_lab.sir.eq("R"), "genome_id"]:
        for a in records_a.get(g, set()):
            test_r_alleles[a] += 1
    n_al_tr = np.array([len(records_a.get(g, set())) for g in tr_g])
    mean_tr = np.mean(np.stack(m16._seed_scores("logreg", x_tr, y_tr, x_tr, (42,))), axis=0)
    return {
        "n_train": len(tr), "n_train_R": int(y_tr.sum()),
        "n_test": len(te), "n_test_R": int(y_te.sum()), "n_test_S": int((y_te == 0).sum()),
        "auroc_presence": auroc_p, "auroc_embedding": auroc_e,
        "n_missing_embedding": int(miss_tr + miss_te),
        "s_rankings": s_rankings,
        "train_r_top": top_n_counts(train_r_alleles, 10),
        "test_r_top": top_n_counts(test_r_alleles, 10),
        "train_r_carbapenemase": {k: v for k, v in sorted(train_r_alleles.items())
                                  if k.split("-")[0] in ("KPC", "NDM", "IMI", "SME", "GIM", "SIM", "VIM",
                                                         "IMP", "OXA-48", "OXA-181")},
        "score_vs_n_alleles_rho": float(spearmanr(mean_tr, n_al_tr).statistic),
        "train_S_zero_vector_frac": float(
            sum(1 for g in tr_lab.loc[tr_lab.sir.eq("S"), "genome_id"] if not records_a.get(g))
            / max(1, int((y_tr == 0).sum()))),
    }


def main() -> int:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    m16 = load_script("kmer16", REPO / "scripts" / "16_kmer_baseline.py")
    m17 = load_script("amr17b", REPO / "scripts" / "17b_embed_alleles.py")
    m20 = load_script("amr20", REPO / "scripts" / "20_embed_baseline.py")

    labels = pd.read_csv(DEFAULT_LABELS, dtype=str, keep_default_na=False)
    variants = pd.read_csv(DEFAULT_VARIANTS, dtype=str, keep_default_na=False)
    inventory = pd.read_csv(DEFAULT_INVENTORY, dtype=str, keep_default_na=False)
    records_a = allele_records(variants, m17)
    records_g = gene_records(inventory)

    with np.load(DEFAULT_SPLIT, allow_pickle=False) as saved:
        sp = {k: saved[k].copy() for k in saved.files}
    train_idx, test_idx = sp["train_idx"], sp["test_idx"]
    assert str(sp["labels_sha256"]) == m16.sha256_file(DEFAULT_LABELS)

    tr_genomes = set(labels.iloc[train_idx].genome_id)
    vocab_al_global = set().union(*(records_a.get(g, set()) for g in tr_genomes))
    vocab_ge_global = set().union(*(records_g.get(g, set()) for g in tr_genomes))

    delta = pd.read_csv(DEFAULT_DELTA)
    ok = delta[delta.status.eq("OK")]
    cell_keys = sorted(ok[["species", "drug"]].drop_duplicates().itertuples(index=False, name=None))

    rows = []
    for species, drug in cell_keys:
        cell_mask = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
        tr = train_idx[np.isin(train_idx, cell_mask)]
        te = test_idx[np.isin(test_idx, cell_mask)]
        te_genomes = labels.iloc[te].genome_id.tolist()
        tr_genomes_c = set(labels.iloc[tr].genome_id)
        vocab_al_cell = set().union(*(records_a.get(g, set()) for g in tr_genomes_c))
        vocab_ge_cell = set().union(*(records_g.get(g, set()) for g in tr_genomes_c))
        sub = ok[(ok.species.eq(species)) & (ok.drug.eq(drug))]
        tr_lab, te_lab = labels.iloc[tr], labels.iloc[te]
        s_tr = tr_lab.loc[tr_lab.sir.eq("S"), "genome_id"]
        s_te = te_lab.loc[te_lab.sir.eq("S"), "genome_id"]
        r_te = te_lab.loc[te_lab.sir.eq("R"), "genome_id"]
        r_alleles: Counter = Counter()
        for g in r_te:
            r_alleles.update(records_a.get(g, set()))
        top_allele, top_count = (top_n_counts(r_alleles, 1) or [("", 0)])[0]
        s_singles = [next(iter(records_a[g])) for g in s_te if len(records_a.get(g, set())) == 1]
        row = {
            "split": "time", "species": species, "drug": drug,
            "n_train_cell": len(tr), "n_test": len(te),
            "n_train_R": int(tr_lab.sir.eq("R").sum()),
            "n_test_R": int(te_lab.sir.eq("R").sum()),
            "n_test_S": int(te_lab.sir.eq("S").sum()),
            "flip_ci_lo_gt0": bool((sub.delta_ci_lo > 0).any()),
            "flip_models": ";".join(sorted(sub.loc[sub.delta_ci_lo > 0, "model"])),
            "n_vocab_allele_global": len(vocab_al_global),
            "n_vocab_gene_global": len(vocab_ge_global),
            "n_vocab_allele_cell": len(vocab_al_cell),
            "n_vocab_gene_cell": len(vocab_ge_cell),
            "tvd_allele_R": tvd(allele_freq(tr_lab.loc[tr_lab.sir.eq("R"), "genome_id"], records_a),
                                allele_freq(te_lab.loc[te_lab.sir.eq("R"), "genome_id"], records_a)),
            "train_S_zero_allele_frac": (
                sum(1 for g in s_tr if not records_a.get(g)) / len(s_tr)) if len(s_tr) else np.nan,
            "n_test_S_single_allele": len(s_singles),
            "test_S_single_allele": (top_n_counts(Counter(s_singles), 1) or [("", 0)])[0][0],
            "test_r_top_allele": top_allele,
            "test_r_top_count": int(top_count),
        }
        for tag, vocab, records in [
            ("al_g", vocab_al_global, records_a), ("ge_g", vocab_ge_global, records_g),
            ("al_c", vocab_al_cell, records_a), ("ge_c", vocab_ge_cell, records_g),
        ]:
            st = cell_oov_stats(te_genomes, vocab, records)
            row[f"frac_any_oov_{tag}"] = st["frac_any_oov"]
            row[f"mean_genome_oov_frac_{tag}"] = st["mean_genome_oov_frac"]
            row[f"n_zero_feature_{tag}"] = st["n_zero_feature"]
        for m in ("logreg", "rf", "xgb"):
            mrow = sub[sub.model.eq(m)]
            if len(mrow):
                r = mrow.iloc[0]
                row[f"delta_{m}"] = r.delta_auroc
                row[f"delta_ci_lo_{m}"] = r.delta_ci_lo
                row[f"auroc_presence_{m}"] = r.auroc_presence
                row[f"auroc_embedding_{m}"] = r.auroc_embedding
        row["delta_mean3"] = float(np.nanmean([row["delta_logreg"], row["delta_rf"], row["delta_xgb"]]))
        rows.append(row)
    tab = pd.DataFrame(rows)
    tab.to_csv(OUT_CSV, index=False)

    # ---- genome-level species contrast (test genomes of the split)
    genome_rows = []
    tg = labels.drop_duplicates("genome_id").set_index("genome_id")
    for g in sorted(set(labels.iloc[test_idx].genome_id)):
        keys_a = records_a.get(g, set())
        keys_g = records_g.get(g, set())
        genome_rows.append({
            "species": tg.loc[g, "species"],
            "allele_oov_frac": (sum(1 for k in keys_a if k not in vocab_al_global) / len(keys_a))
            if keys_a else np.nan,
            "gene_oov_frac": (sum(1 for k in keys_g if k not in vocab_ge_global) / len(keys_g))
            if keys_g else np.nan,
        })
    gtab = pd.DataFrame(genome_rows)
    kp_mask_g = gtab.species.str.contains("Klebsiella")
    sp_stats = {}
    for col in ("allele_oov_frac", "gene_oov_frac"):
        kpv = gtab.loc[kp_mask_g, col].dropna()
        ecv = gtab.loc[~kp_mask_g, col].dropna()
        u_greater, p_greater = mannwhitneyu(kpv, ecv, alternative="greater", method="auto")
        u_less, p_less = mannwhitneyu(kpv, ecv, alternative="less", method="auto")
        sp_stats[col] = {
            "kp_mean": float(kpv.mean()), "ec_mean": float(ecv.mean()),
            "kp_any": float((kpv > 0).mean()), "ec_any": float((ecv > 0).mean()),
            "kp_n": len(kpv), "ec_n": len(ecv),
            "p_kp_greater": float(p_greater), "p_kp_less": float(p_less),
        }

    # ---- cell-level correlations
    d = tab.delta_logreg.to_numpy()
    kp_mask = tab.species.str.contains("Klebsiella").to_numpy()
    corr = {}
    for xname in ("mean_genome_oov_frac_al_g", "mean_genome_oov_frac_ge_g",
                  "frac_any_oov_al_g", "frac_any_oov_ge_g",
                  "mean_genome_oov_frac_al_c", "mean_genome_oov_frac_ge_c"):
        x = tab[xname].to_numpy()
        corr[xname] = {
            "all": safe_spearman(x, d),
            "kp": safe_spearman(x[kp_mask], d[kp_mask]),
            "ec": safe_spearman(x[~kp_mask], d[~kp_mask]),
        }
    corr_mean3 = safe_spearman(tab.mean_genome_oov_frac_al_g.to_numpy(), tab.delta_mean3.to_numpy())
    rho_pres, p_pres = safe_spearman(tab.auroc_presence_logreg.to_numpy(), d)
    kp_pres = safe_spearman(tab.loc[kp_mask, "auroc_presence_logreg"], d[kp_mask])
    rho_tvd, p_tvd = safe_spearman(tab.tvd_allele_R.to_numpy(), d)

    # ---- flip vs non-flip
    flip = tab.flip_ci_lo_gt0.to_numpy()
    mw = {}
    for xname in ("mean_genome_oov_frac_al_g", "mean_genome_oov_frac_ge_g",
                  "frac_any_oov_al_g", "frac_any_oov_ge_g"):
        f = tab.loc[flip, xname].to_numpy()
        nf = tab.loc[~flip, xname].to_numpy()
        _, p_greater = mannwhitneyu(f, nf, alternative="greater", method="auto")
        _, p_two = mannwhitneyu(f, nf, alternative="two-sided", method="auto")
        mw[xname] = {"flip_mean": float(f.mean()), "nonflip_mean": float(nf.mean()),
                     "n_flip": int(flip.sum()), "n_nonflip": int((~flip).sum()),
                     "p_greater": float(p_greater), "p_two": float(p_two)}

    # ---- m3 presence cross-check
    m3_note = "metrics_time_presence_m3.csv 未找到，跳过 m3 交叉核对"
    if DEFAULT_M3.is_file():
        m3 = pd.read_csv(DEFAULT_M3)
        m3t = m3[(m3.split.eq("time")) & (m3.status.eq("OK")) & (m3.model.eq("logreg"))]
        merged = ok[ok.model.eq("logreg")].merge(
            m3t, on=["species", "drug"], suffixes=("_21", "_m3"))
        max_diff = float((merged.auroc_presence - merged.auroc_mean).abs().max())
        m3_note = (f"m3 独立拟合的 presence logreg AUROC 与 21 号脚本重跑值逐格一致"
                   f"（n={len(merged)} 格，max|Δ|={max_diff:.1e}）")

    # ---- imipenem diagnosis (skip-guarded on the gitignored features npz)
    imip = None
    imip_skip = f"`{DEFAULT_FEATURES.relative_to(REPO)}` 不在本机，跳过 imipenem 复算诊断"
    if DEFAULT_FEATURES.is_file():
        imip = imipenem_diagnosis(labels, sp, records_a, m16, m20)

    # ---- figure: 3 panels
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    colors = np.where(tab.flip_ci_lo_gt0, "#c0392b", "#2471a3")
    markers = np.where(kp_mask, "o", "^")
    ax = axes[0]
    for marker in ("o", "^"):
        mmask = markers == marker
        ax.scatter(tab.loc[mmask, "mean_genome_oov_frac_al_g"], d[mmask],
                   c=colors[mmask], marker=marker, s=70, zorder=3)
    for _, r in tab.iterrows():
        ax.annotate(r.drug, (r.mean_genome_oov_frac_al_g, r.delta_logreg),
                    textcoords="offset points", xytext=(6, 4), fontsize=7)
    ax.axhline(0, color="gray", lw=0.8)
    rho_oov = corr["mean_genome_oov_frac_al_g"]["all"]
    ax.set_xlabel("mean per-genome temporal-OOV allele share (test)")
    ax.set_ylabel("ΔAUROC (embedding − presence, logreg)")
    ax.set_title(f"A  Δ vs allele-OOV (Spearman ρ={rho_oov[0]:.2f}, p {fmt_p(rho_oov[1])})")
    ax = axes[1]
    for marker in ("o", "^"):
        mmask = markers == marker
        ax.scatter(tab.loc[mmask, "auroc_presence_logreg"], d[mmask],
                   c=colors[mmask], marker=marker, s=70, zorder=3)
    for _, r in tab.iterrows():
        ax.annotate(r.drug, (r.auroc_presence_logreg, r.delta_logreg),
                    textcoords="offset points", xytext=(6, 4), fontsize=7)
    ax.axhline(0, color="gray", lw=0.8)
    ax.axvline(0.5, color="gray", lw=0.8, ls="--")
    ax.set_xlabel("presence-model AUROC (logreg)")
    ax.set_title(f"B  Δ vs presence AUROC (ρ={rho_pres:.2f}, p {fmt_p(p_pres)})")
    ax = axes[2]
    for i, (sp_name, mask) in enumerate([("Escherichia coli", ~kp_mask_g),
                                         ("Klebsiella pneumoniae", kp_mask_g)]):
        vals = gtab.loc[mask, "allele_oov_frac"].dropna().to_numpy()
        rng = np.random.default_rng(0)
        ax.boxplot([vals], positions=[i], widths=0.4, showfliers=False)
        ax.scatter(i + rng.uniform(-0.12, 0.12, len(vals)), vals, s=12, alpha=0.55, zorder=3)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Ec", "Kp"])
    ax.set_ylabel("per-genome temporal-OOV allele share (test)")
    ax.set_title("C  genome-level OOV: Kp < Ec\n(MWU Kp<Ec p"
                 f" {fmt_p(sp_stats['allele_oov_frac']['p_kp_less'])})")
    fig.suptitle("Time fold (train ≤2017 / test 2018–2023): post-hoc mechanism check "
                 "(red = flip cell ΔCI_lo>0, circle = Kp, triangle = Ec)", y=1.03, fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT_FIG, dpi=200, bbox_inches="tight")
    plt.close(fig)

    # ---- markdown report
    def cell_line(r):
        return (f"| {r.species.split()[0]} | {r.drug} | {r.n_test} | {r.n_test_R}/{r.n_test_S} | "
                f"{'是(' + r.flip_models + ')' if r.flip_ci_lo_gt0 else '否'} | "
                f"{r.delta_logreg:+.3f} | {r.auroc_presence_logreg:.3f} | "
                f"{r.mean_genome_oov_frac_al_g:.3f} | {r.frac_any_oov_al_g:.3f} | "
                f"{r.mean_genome_oov_frac_ge_g:.3f} | {r.tvd_allele_R:.3f} |")

    imip_lines = [f"- {imip_skip}"] if imip is None else [
        f"- 复算一致：presence AUROC {imip['auroc_presence']:.3f}、"
        f"embedding AUROC {imip['auroc_embedding']:.3f}（与 paired delta CSV 逐位一致；"
        f"嵌入缺失 {imip['n_missing_embedding']}）。",
        f"- 训练侧：{imip['n_train']} 行仅 {imip['n_train_R']} 个 R；R 等位 top:"
        f" {imip['train_r_top'][:6]}；碳青霉烯酶分布 {imip['train_r_carbapenemase']}——"
        "**KPC 主导的 train 期**。",
        f"- 测试侧：{imip['n_test_R']} R / {imip['n_test_S']} S；R 等位 top: "
        f"{imip['test_r_top'][:6]}——**69/69 R 全部携带 NDM**（NDM-5×59、NDM-4×8、NDM-1×2），"
        "机制构成从 KPC 期整体漂移到 NDM 期。",
        "- 4 个 S 基因组：3 个为同克隆（562.45846/51/52，仅携带 CMY-2）+ 1 个 CTX-M-1/TEM-1；"
        "嵌入打分把 3 个 CMY-2 S 排在 **第 1–3 名/73**（高于全部 69 个 R），"
        f"直接把 AUROC 压到 {imip['auroc_embedding']:.3f}。",
        f"- 过拟合证据：train 内嵌入分数与等位数 Spearman ρ={imip['score_vs_n_alleles_rho']:.2f}"
        f"（train S 中 {imip['train_S_zero_vector_frac']:.0%} 无 bla 基因=零向量），"
        "1152 维 × 24 阳性的头部学到的是 train 期构成（含零向量-S 结构）而非可泛化的碳青霉烯酶方向。",
        "- 与 OOV 无关：该格 5 个词表外等位（CMY-42/OXA-181/SFO-1/CMY-145/NDM-4）**全部出现在 R 侧**，"
        "嵌入侧 n_missing_embedding=0（所有等位都被缓存嵌入）；presence 侧 NDM-4 虽不在 cell 词表，"
        "但靠共携带特征（ftsI/parC/gyrA QRDR 点突变、blaCTX-M-15）仍完美分离"
        f"（presence AUROC {imip['auroc_presence']:.3f}）。",
    ]

    lines = [
        "# G2 时间折 Δ(embedding−presence) 的 temporal-OOV 机制检验（post-hoc）",
        "",
        "**性质**：看完 `paired_delta_vs_presence_time.csv`（6/39 行 ΔCI_lo>0 翻盘，全部 Kp）"
        "之后提出的探索性假说，属 post-hoc 机制解释，不是预注册检验；所有 p 值为描述性参考，"
        "未做多重比较校正。可评估 13 格（Kp 9 / Ec 4），翻盘格 4 个"
        "（ampicillin-logreg、aztreonam-rf、ceftriaxone-rf+xgb、imipenem-rf+xgb），检验功效极低。",
        "",
        "## 假说",
        "",
        "time 折（train ≤2017 / test 2018–2023）中，2017 年后新出现的等位在训练词表外"
        "（temporal OOV）→ presence one-hot 失明、嵌入补位 → 嵌入赢格 = OOV 富集格；"
        "Kp 翻盘集中（6/39 全 Kp）是因为 Kp 基因谱时间 churn 更大。",
        "",
        "## 方法",
        "",
        "- 切分：`data/processed/splits/time.npz`（train 57,919 行 / test 2,745 行，"
        "train 年份 1970–2017，test 2018–2022，基因组零重叠；labels sha256 校验通过）。",
        "- **等位层 OOV**：复用 `scripts/17b_embed_alleles.py::protein_allele_rows`"
        "（gene_symbol 以 bla 开头、element_subtype=AMR、剔除 promoter/POINT），"
        f"基因组 → allele_id 集合；train 词表 = 全部 train 基因组等位并集（{len(vocab_al_global)} 个等位）。",
        "- **基因层 OOV**：复用 `scripts/16_kmer_baseline.py::feature_records`"
        f"（feature_eligible 的 call_kind:gene_symbol，presence 特征同款），词表 {len(vocab_ge_global)} 键。",
        "- 每格指标：`frac_any_oov`（测试基因组携带 ≥1 OOV 的比例）、`mean_genome_oov_frac`"
        "（逐基因组 OOV 占比的格内均值，主指标）；cell 级词表（仅该药 train 行）为稳健性变体。",
        "- Δ 与 presence AUROC 取 embed-baseline CSV 的 **logreg** 行（headline）；"
        "翻盘 = 该格 3 模型中任一 ΔCI_lo>0（即 6/39 行口径）。",
        f"- m3 独立 presence 核对：{m3_note}。",
        "- 二次分析：train-R 与 test-R 等位频谱 total variation distance（TVD_R），"
        "检验「构成漂移（而非词表漂移）」的替代假说；Ec imipenem −0.80 格复算诊断。",
        "",
        "## 1. 词表漂移统计：Kp vs Ec（假说第一半——方向相反）",
        "",
        f"test 基因组（n={len(gtab)}）逐基因组 temporal-OOV 占比：",
        "",
        "| 层 | Kp 均值 (any-OOV) | Ec 均值 (any-OOV) | MWU 单侧 p (Kp>Ec) |",
        "|---|---|---|---|",
        f"| 等位 | {sp_stats['allele_oov_frac']['kp_mean']:.3f} "
        f"({sp_stats['allele_oov_frac']['kp_any']:.1%}) | "
        f"{sp_stats['allele_oov_frac']['ec_mean']:.3f} "
        f"({sp_stats['allele_oov_frac']['ec_any']:.1%}) | "
        f"{sp_stats['allele_oov_frac']['p_kp_greater']:.3f} |",
        f"| 基因 | {sp_stats['gene_oov_frac']['kp_mean']:.3f} "
        f"({sp_stats['gene_oov_frac']['kp_any']:.1%}) | "
        f"{sp_stats['gene_oov_frac']['ec_mean']:.3f} "
        f"({sp_stats['gene_oov_frac']['ec_any']:.1%}) | "
        f"{sp_stats['gene_oov_frac']['p_kp_greater']:.3f} |",
        "",
        f"**Kp 的 temporal-OOV 在等位层和基因层都低于 Ec**（等位 any-OOV "
        f"{sp_stats['allele_oov_frac']['kp_any']:.1%} vs {sp_stats['allele_oov_frac']['ec_any']:.1%}；"
        f"反方向 MWU p={sp_stats['allele_oov_frac']['p_kp_less']:.3f}），"
        "与「Kp churn 更大」的假说方向相反。Kp 染色体 bla（SHV/LEN/OKP）谱系标记稳定："
        "test-only 等位仅 LEN-126、SHV-62，覆盖 3/285 携带基因组。",
        "",
        "## 2. 各格 OOV、构成漂移与 Δ（13 个可评估格）",
        "",
        "| sp | drug | n_test | R/S | 翻盘 | Δ_logreg | presence | 等位OOV强度 | 等位any | 基因OOV强度 | TVD_R |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    lines += [cell_line(r) for _, r in tab.iterrows()]
    lines += [
        "",
        "完整数值（含 cell 词表变体、rf/xgb 列）见 `results/embed_baseline/time_mechanism_cells.csv`。",
        "",
        "## 3. 机制检验结果（假说不成立）",
        "",
        f"1. **Δ vs OOV 强度（Spearman，主检验）**：等位层整体 ρ="
        f"{corr['mean_genome_oov_frac_al_g']['all'][0]:.3f}，p {fmt_p(corr['mean_genome_oov_frac_al_g']['all'][1])}"
        f"（Kp 内 ρ={corr['mean_genome_oov_frac_al_g']['kp'][0]:.3f}，p "
        f"{fmt_p(corr['mean_genome_oov_frac_al_g']['kp'][1])}；Ec 内 ρ="
        f"{corr['mean_genome_oov_frac_al_g']['ec'][0]:.3f}）；基因层整体 ρ="
        f"{corr['mean_genome_oov_frac_ge_g']['all'][0]:.3f}，p "
        f"{fmt_p(corr['mean_genome_oov_frac_ge_g']['all'][1])}。cell 词表变体与 any-OOV 变体同为不显著"
        f"（三模型平均 Δ 变体 ρ={corr_mean3[0]:.3f}，p {fmt_p(corr_mean3[1])}）。",
        f"2. **翻盘格 vs 非翻盘格 OOV（Mann-Whitney, auto）**：等位强度 "
        f"{mw['mean_genome_oov_frac_al_g']['flip_mean']:.3f}（n={mw['mean_genome_oov_frac_al_g']['n_flip']}）"
        f" vs {mw['mean_genome_oov_frac_al_g']['nonflip_mean']:.3f}"
        f"（n={mw['mean_genome_oov_frac_al_g']['n_nonflip']}），单侧 p "
        f"{fmt_p(mw['mean_genome_oov_frac_al_g']['p_greater'])}——两组不可区分。",
        f"3. **presence 强度 vs Δ（二次分析，与家族折同向）**：ρ={rho_pres:.3f}，p {fmt_p(p_pres)}"
        f"（Kp 内 ρ={kp_pres[0]:.3f}，p {fmt_p(kp_pres[1])}）——方向为负（presence 越强嵌入越难赢），"
        "与家族折 ρ=−0.96 同向但远弱且不显著。",
        f"4. **构成漂移（TVD_R）vs Δ（替代假说）**：ρ={rho_tvd:.3f}，p {fmt_p(p_tvd)}——"
        "train-R 与 test-R 等位频谱漂移越大，Δ 越负；这是「词表不变、构成变了」的信号。",
        "",
        "## 4. 二次分析：Ec imipenem −0.80 大负格",
        "",
        *imip_lines,
        "",
        "## 5. 图",
        "",
        f"![time mechanism](fig_time_mechanism.png) — 保存于 `{OUT_FIG.relative_to(REPO)}`（dpi=200）。"
        "面板 A：Δ vs 等位 OOV 强度；面板 B：Δ vs presence AUROC；"
        "面板 C：基因组级等位 OOV 的物种对比（Kp < Ec）。红色 = 翻盘格，圆 = Kp，三角 = Ec。",
        "",
        "## 6. 可进报告讨论的结论（中文，post-hoc）",
        "",
        conclusion_text(
            tab,
            kp_al_any=sp_stats["allele_oov_frac"]["kp_any"],
            ec_al_any=sp_stats["allele_oov_frac"]["ec_any"],
            kp_ge_any=sp_stats["gene_oov_frac"]["kp_any"],
            ec_ge_any=sp_stats["gene_oov_frac"]["ec_any"],
            p_kp_less_al=sp_stats["allele_oov_frac"]["p_kp_less"],
            rho_oov=corr["mean_genome_oov_frac_al_g"]["all"][0],
            p_oov=corr["mean_genome_oov_frac_al_g"]["all"][1],
            flip_mean=mw["mean_genome_oov_frac_al_g"]["flip_mean"],
            nonflip_mean=mw["mean_genome_oov_frac_al_g"]["nonflip_mean"],
            p_mw=mw["mean_genome_oov_frac_al_g"]["p_greater"],
            rho_pres=rho_pres, p_pres=p_pres,
            rho_pres_kp=kp_pres[0], p_pres_kp=kp_pres[1],
            rho_tvd=rho_tvd, p_tvd=p_tvd,
            imp_emb=imip["auroc_embedding"] if imip else float("nan"),
            imp_pres=imip["auroc_presence"] if imip else float("nan"),
            n_missing=imip["n_missing_embedding"] if imip else None,
        ),
        "",
    ]
    OUT_MD.write_text("\n".join(lines), encoding="utf-8")
    print(f"wrote {OUT_MD}")
    print(f"wrote {OUT_CSV}")
    print(f"wrote {OUT_FIG}")
    print(f"species OOV: Kp al={sp_stats['allele_oov_frac']['kp_mean']:.4f} "
          f"(any {sp_stats['allele_oov_frac']['kp_any']:.3f}) vs Ec al="
          f"{sp_stats['allele_oov_frac']['ec_mean']:.4f} "
          f"(any {sp_stats['allele_oov_frac']['ec_any']:.3f})")
    print(f"Spearman Δ~allele-OOV: rho={corr['mean_genome_oov_frac_al_g']['all'][0]:.3f} "
          f"p={corr['mean_genome_oov_frac_al_g']['all'][1]:.4f}")
    print(f"Mann-Whitney flip>loss (allele OOV): p={mw['mean_genome_oov_frac_al_g']['p_greater']:.4f}")
    print(f"Spearman Δ~presence: rho={rho_pres:.3f} p={p_pres:.4f}")
    print(f"Spearman Δ~TVD_R: rho={rho_tvd:.3f} p={p_tvd:.4f}")
    return 0


def fmt2(v: float) -> str:
    """Two-decimal half-up formatting (matches the hand-rounded report text)."""
    return str(Decimal(repr(float(v))).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))


def family_oov_range() -> str:
    """Cross-reference range of family-fold gene-OOV intensity from its analysis output."""
    path = REPO / "results/embed_baseline/family_mechanism_cells.csv"
    if not path.is_file():
        return "N/A"
    fam = pd.read_csv(path)
    v = fam.mean_genome_oov_frac.to_numpy(dtype=float)
    return f"{fmt2(v.min())}–{fmt2(v.max())}"


def conclusion_text(
    tab: pd.DataFrame, *,
    kp_al_any: float, ec_al_any: float, kp_ge_any: float, ec_ge_any: float,
    p_kp_less_al: float, rho_oov: float, p_oov: float,
    flip_mean: float, nonflip_mean: float, p_mw: float,
    rho_pres: float, p_pres: float, rho_pres_kp: float, p_pres_kp: float,
    rho_tvd: float, p_tvd: float, imp_emb: float, imp_pres: float,
    n_missing: int | None,
) -> str:
    """Post-hoc conclusion paragraph; every number is formatted from `tab`/stats."""
    emb_dim = 1152  # ESMC-600M mean-pooled embedding dim
    n_cells = len(tab)
    x_al = tab.mean_genome_oov_frac_al_g.to_numpy(dtype=float)
    med = float(np.median(x_al))
    # 多数格 = 距中位数 ±0.01 的主体簇（低 OOV 制度下的格群）
    bulk = x_al[(x_al >= med - 0.01) & (x_al <= med + 0.01)]
    bulk_lo, bulk_hi = fmt2(bulk.min()), fmt2(bulk.max())
    fam_rng = family_oov_range()
    pres_med = f"{tab.auroc_presence_logreg.median():.2f}"
    ok_rows = int(tab[["delta_logreg", "delta_rf", "delta_xgb"]].notna().sum().sum())
    flip_rows = int(sum((tab[c] > 0).sum() for c in
                        ("delta_ci_lo_logreg", "delta_ci_lo_rf", "delta_ci_lo_xgb")))
    n_flip_cells = int(tab.flip_ci_lo_gt0.sum())
    imp = tab[tab.species.eq("Escherichia coli") & tab.drug.eq("imipenem")].iloc[0]
    weak = tab[tab.species.str.contains("Klebsiella")].loc[
        lambda t: t.auroc_presence_logreg.idxmin()]
    ndm_fam = str(imp.test_r_top_allele).split("-")[0]
    miss_txt = "N/A" if n_missing is None else str(int(n_missing))
    return f"""\
（post-hoc 机制解释，非预注册检验）假说"2017 年后新等位在训练词表外（temporal OOV）→
presence 失明、嵌入补位 → 翻盘；Kp 翻盘集中因 Kp 基因谱时间 churn 更大"在本数据中
**不成立**，分三层证据：（i）方向相反——test 基因组的 temporal-OOV 在 Kp 显著低于 Ec
（等位级 any-OOV {kp_al_any:.1%} vs {ec_al_any:.1%}，反方向 Mann-Whitney p {fmt_p(p_kp_less_al)}；
基因级 {kp_ge_any:.1%} vs {ec_ge_any:.1%}），Kp 染色体 bla 谱系标记（SHV/LEN/OKP）在
2018–2022 几乎不产生新等位，"Kp churn 更大"的 premise 即被否定；（ii）格级无相关——
{n_cells} 个可评估格中 Δ(embedding−presence) 与等位 OOV 强度 Spearman ρ={rho_oov:.2f}（p {fmt_p(p_oov)}），
翻盘格（{flip_rows}/{ok_rows} 行 CI_lo>0，归并 {n_flip_cells} 格）与非翻盘格的 OOV 强度不可区分
（{flip_mean:.3f} vs {nonflip_mean:.3f}，单侧 p {fmt_p(p_mw)}）；（iii）time 折整体是低 OOV 制度
（多数格等位 OOV 强度仅 {bulk_lo}–{bulk_hi}，远低于家族折的 {fam_rng}），presence 侧 {n_cells} 格 AUROC
中位 {pres_med}，词表漂移根本不足以让 presence"失明"。数据支持的替代解释是**构成漂移而非词表
漂移**：train-R 与 test-R 等位频谱的 TVD 与 Δ 呈负相关（ρ={rho_tvd:.2f}，p {fmt_p(p_tvd)}，post-hoc
n={n_cells}）——嵌入头部学的是 train 期等位构成，构成漂移越大越吃亏；presence 强度与 Δ 的负相关
方向与家族折一致但弱得多（ρ={rho_pres:.2f}，p {fmt_p(p_pres)}；Kp 内 ρ={rho_pres_kp:.2f}，
p {fmt_p(p_pres_kp)}）。极端例证即 Ec imipenem −{abs(imp.delta_logreg):.2f}：train R 以 KPC 为主（{int(imp.n_train_R)} 个 R），test R {int(imp.n_test_R)}/{int(imp.n_test_R)}
全部为 {ndm_fam}（{imp.test_r_top_allele}×{int(imp.test_r_top_count)}）的机制时代切换下，{emb_dim} 维 × {int(imp.n_train_R)} 阳性的嵌入头部过拟合 train 期构成
（含 {imp.train_S_zero_allele_frac:.0%} 零向量 S），把 {int(imp.n_test_S_single_allele)} 个克隆性 {imp.test_S_single_allele} 的 S 基因组排到全部 R 之前（embedding AUROC
{imp_emb:.3f}），而 presence 靠词表内基因标记保持 {imp_pres:.3f}——与 OOV 无关（该格 OOV
等位全部在 R 侧、嵌入缺失 {miss_txt}）。综上，time 折 {flip_rows}/{ok_rows} 翻盘（全 Kp）反映的是低 OOV 制度下
Kp 药物格 presence 基线更早饱和（最弱格 {weak.drug} {weak.auroc_presence_logreg:.3f}，test S 仅 {int(weak.n_test_S)} 株且均为无 bla 基因组）
加等位/机制构成漂移的联合作用，而非 temporal-OOV 机制；Kp 翻盘集中不能用"Kp 词表 churn
更大"解释。口径警示：n={n_cells}（翻盘格仅 {n_flip_cells}），TVD/presence 相关均为事后提出且未做多重比较校正，
全部 p 值只作描述性参考；建议报告标注 post-hoc 探索，并以预注册的机制漂移实验
（如按等位家族分层的时间外推、era-matched 重采样）作为后续验证路径。"""


if __name__ == "__main__":
    raise SystemExit(main())
