#!/usr/bin/env python3
"""CTX-M family-split win-cell strengthening package: ST deconfounding +
dual-lens convergence + allele-level formalization.

Builds on scripts/embed_02_ctxm_phenotype_alignment.py (AUROC gate re-used
verbatim). Three tasks on the family-split win cells (piperacillin/tazobactam,
ertapenem; logreg x ESMC-600M genome embeddings, seeds 42/43/44):

  T1 ST decomposition: per major-allele group (resolved CTX-M calls only),
     n_genomes / R_rate / exact binomial 95% CI / dominant ST and share /
     cross-ST R-rate table; within-ST x allele contrast table; stratified
     permutation test (R shuffled within clone_group strata, B=10000) asking
     whether the allele axis carries signal beyond lineage.
  T2 dual-lens convergence: per-allele logreg decision values on the allele
     embeddings (results/embeddings/esmc600m_allele.npz) vs zero-shot dllr
     (results/fusion_features/allele_dllr_600m.csv) vs observed R-rate;
     Spearman pairwise per cell (all alleles with resolved embedding+dllr,
     plus n>=3 sensitivity). Allele-decision vs pure-carrier genome-score
     rank agreement is gated (rho must be 1.0).
  T3 figure: results/embed_baseline/fig_ctxm_allele_level.png (x=embedding
     decision / dllr, y=allele, size=n genomes, color=dominant ST).

Inputs (sha256 recorded in overview json): labels_genome_drug.csv,
splits/family.npz, gene_inventory.csv, genome_clones.csv, ctxm-allele npz,
allele_dllr_600m.csv, family_lofo_eval.csv (AUROC gate), genome features npz.

Outputs (results/embed_baseline/):
  ctxm_st_allele_summary.csv        per cell x allele deconfounding summary
  ctxm_st_within_allele_st.csv      per cell x allele x ST long table
  ctxm_st_within_st_alleles.csv     per cell x ST x allele within-lineage
  ctxm_strengthening_stats.csv      permutation tests + convergence stats
  ctxm_convergence_allele.csv       allele-level two-lens + phenotype table
  ctxm_strengthening_overview.json  provenance + gates
  fig_ctxm_allele_level.png         allele-level formal figure

Usage (repo root): .venv/bin/python scripts/embed_03_ctxm_st_strengthening.py
"""
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_CLONES = REPO / "data/processed/genome_clones.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_ALLELE_NPZ = REPO / "results/embeddings/esmc600m_allele.npz"
DEFAULT_DLLR = REPO / "results/fusion_features/allele_dllr_600m.csv"
DEFAULT_EVAL_CSV = REPO / "results/embed_baseline/family_lofo_eval.csv"
DEFAULT_OUTDIR = REPO / "results/embed_baseline"

WIN_CELLS = (
    ("Escherichia coli", "piperacillin/tazobactam", "logreg"),
    ("Escherichia coli", "ertapenem", "logreg"),
)
DEFAULT_SEEDS = (42, 43, 44)
SPLIT = "family"
N_PERM = 10_000
PERM_SEED = 42
BARE_CALL = "CTX-M"  # family-level unresolved BLASTX/partial call


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def ctxm_alleles_by_genome(inventory: pd.DataFrame, m17b, genome_ids: set[str]) -> pd.DataFrame:
    """feature_eligible bla_protein CTX-M rows for the given genomes."""
    rows = inventory[
        inventory["call_kind"].eq("bla_protein")
        & inventory["feature_eligible"].astype(str).str.lower().eq("true")
    ].copy()
    rows["allele_id"] = rows["gene_symbol"].map(m17b.allele_id)
    rows = rows[rows["allele_id"].fillna("").str.startswith("CTX-M")]
    rows = rows[rows["genome_id"].isin(genome_ids)]
    return rows.reset_index(drop=True)


def major_allele(group: pd.DataFrame) -> str:
    """Highest (identity, coverage); ALLELEX method wins ties; then alphabetical."""
    method_rank = {"ALLELEX": 2, "BLASTX": 1}
    scored = group.copy()
    scored["_m"] = scored["method"].map(method_rank).fillna(0)
    scored["_id"] = pd.to_numeric(scored["identity"], errors="coerce").fillna(0.0)
    scored["_cov"] = pd.to_numeric(scored["coverage"], errors="coerce").fillna(0.0)
    scored = scored.sort_values(["_id", "_cov", "_m", "allele_id"],
                                ascending=[False, False, False, True])
    return str(scored.iloc[0]["allele_id"])


def cp_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Clopper-Pearson exact binomial CI."""
    from scipy.stats import binomtest

    ci = binomtest(k, n).proportion_ci(confidence_level=1.0 - alpha, method="exact")
    return float(ci.low), float(ci.high)


def chi2_stat(r_by_allele: np.ndarray, n_by_allele: np.ndarray) -> float:
    """Pearson chi-square of the (alleles x {R, S}) contingency, margins fixed."""
    r_tot = float(r_by_allele.sum())
    n_tot = float(n_by_allele.sum())
    if r_tot == 0 or r_tot == n_tot or n_tot == 0:
        return 0.0
    p = r_tot / n_tot
    stat = 0.0
    for r_a, n_a in zip(r_by_allele, n_by_allele):
        exp_r = n_a * p
        exp_s = n_a * (1.0 - p)
        obs_s = n_a - r_a
        if exp_r > 0:
            stat += (r_a - exp_r) ** 2 / exp_r
        if exp_s > 0:
            stat += (obs_s - exp_s) ** 2 / exp_s
    return float(stat)


def stratified_permutation(r: np.ndarray, allele_codes: np.ndarray, strata: np.ndarray,
                           n_perm: int = N_PERM, seed: int = PERM_SEED) -> tuple[float, float]:
    """Permute R within strata; return (chi2_obs, one-sided p for allele axis).

    Null = R exchangeable within clone_group (lineage) strata, i.e. the allele
    label adds nothing beyond ST. Large p -> cannot reject pure lineage proxy.
    """
    obs = chi2_stat(
        np.bincount(allele_codes, weights=r, minlength=len(np.unique(allele_codes))),
        np.bincount(allele_codes, minlength=len(np.unique(allele_codes))).astype(float),
    )
    rng = np.random.default_rng(seed)
    strata_idx = [np.flatnonzero(strata == s) for s in np.unique(strata)]
    ge = 0
    for _ in range(n_perm):
        r_perm = r.copy()
        for idx in strata_idx:
            r_perm[idx] = rng.permutation(r_perm[idx])
        stat = chi2_stat(
            np.bincount(allele_codes, weights=r_perm,
                        minlength=len(np.unique(allele_codes))),
            np.bincount(allele_codes, minlength=len(np.unique(allele_codes))).astype(float),
        )
        if stat >= obs - 1e-12:
            ge += 1
    return obs, (1.0 + ge) / (n_perm + 1.0)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--clones", type=Path, default=DEFAULT_CLONES)
    ap.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--allele-npz", type=Path, default=DEFAULT_ALLELE_NPZ)
    ap.add_argument("--dllr", type=Path, default=DEFAULT_DLLR)
    ap.add_argument("--eval-csv", type=Path, default=DEFAULT_EVAL_CSV)
    ap.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    ap.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    args = ap.parse_args(argv)

    args.outdir.mkdir(parents=True, exist_ok=True)
    seeds = tuple(int(s) for s in args.seeds.split(","))
    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
    m17b = load_script("amr_17b_alleles", REPO / "scripts/17b_embed_alleles.py")

    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    sp, contract = m16.verified_split(args.splits_dir / (SPLIT + ".npz"), labels, label_sha)
    if contract.get("split") != SPLIT:
        raise SystemExit(f"expected {SPLIT} split, got {contract.get('split')}")
    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    clones = pd.read_csv(args.clones, dtype=str, keep_default_na=False)
    st_of = dict(zip(clones["genome_id"], clones["mlst"]))
    dllr_df = pd.read_csv(args.dllr, dtype=str, keep_default_na=False)
    dllr_of = {r["allele"]: float(r["dllr"]) for r in dllr_df.to_dict("records")}

    test_g = set(labels.iloc[sp["test_idx"]].genome_id)
    test_rows = ctxm_alleles_by_genome(inventory, m17b, test_g)
    major = {g: major_allele(gr) for g, gr in test_rows.groupby("genome_id")}
    multi = {g for g, gr in test_rows.groupby("genome_id") if len(gr) > 1}

    # ---- win-cell genome scores (AUROC gate vs family_lofo_eval.csv, variant=full)
    lookup, feat_prov = m20.load_feature_lookup(args.features)
    eval_ref = pd.read_csv(args.eval_csv, dtype=str, keep_default_na=False)
    genome_records: list[dict] = []
    cell_meta: dict[str, dict] = {}
    cell_clfs: dict[str, list] = {drug: [] for _, drug, _ in WIN_CELLS}

    for species, drug, model in WIN_CELLS:
        cells = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
        tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
        te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
        y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
        y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
        tr_g = labels.iloc[tr].genome_id.tolist()
        te_g = labels.iloc[te].genome_id.tolist()
        X_tr, _ = m20.feature_matrix(lookup, tr_g)
        X_te, n_missing = m20.feature_matrix(lookup, te_g)
        scores, decisions = [], []
        for seed in seeds:
            clf = m16.get_model(model, seed)
            clf.fit(X_tr, y_tr)
            scores.append(clf.predict_proba(X_te)[:, 1].astype(np.float64))
            decisions.append(clf.decision_function(X_te).astype(np.float64))
            cell_clfs[drug].append(clf)
        score = np.mean(np.stack(scores), axis=0)
        auroc = m16.auroc(y_te, score)
        ref_row = eval_ref[
            eval_ref.split.eq(SPLIT) & eval_ref.species.eq(species) & eval_ref.drug.eq(drug)
            & eval_ref.model.eq(model) & eval_ref.variant.eq("full")
        ]
        ref_auroc = float(ref_row.iloc[0]["auroc_embedding"]) if len(ref_row) == 1 else np.nan
        if not np.isfinite(ref_auroc) or abs(auroc - ref_auroc) > 1e-9:
            raise SystemExit(
                f"AUROC reproduction failed for {drug}: recomputed {auroc} vs eval csv {ref_auroc}")
        cell_meta[drug] = {"n_test": len(te), "n_test_R": int(y_te.sum()),
                           "auroc": auroc, "n_missing_embedding": int(n_missing)}
        for g, y, s in zip(te_g, y_te, score):
            if g not in major:
                continue  # no CTX-M call (none in this cell per prior audit; keep guard)
            genome_records.append({
                "drug": drug, "genome_id": g, "sir": "R" if y else "S",
                "embedding_score": float(s),
                "major_allele": major[g],
                "n_ctxm_alleles": 2 if g in multi else 1,
                "mlst": st_of.get(g, ""),
                "clone_group": "",
            })

    gdf = pd.DataFrame(genome_records)
    cg_of = dict(zip(clones["genome_id"], clones["clone_group"]))
    gdf["clone_group"] = gdf["genome_id"].map(cg_of)
    gdf["resolved"] = gdf["major_allele"].ne(BARE_CALL).astype(int)

    # ---- allele embedding decision values (logreg head, mean over seeds)
    az = np.load(args.allele_npz, allow_pickle=False)
    ids = [str(x) for x in az["ids"]]
    emb = az["embedding"].astype(np.float64)
    emb_idx = {a: i for i, a in enumerate(ids)}

    allele_decision: dict[str, dict[str, float]] = {drug: {} for _, drug, _ in WIN_CELLS}
    for species, drug, _model in WIN_CELLS:
        resolved_alleles = sorted(a for a in gdf[(gdf.drug.eq(drug)) & gdf.resolved.eq(1)]
                                  ["major_allele"].unique())
        missing = [a for a in resolved_alleles if a not in emb_idx]
        if missing:
            raise SystemExit(f"allele embeddings missing for {drug}: {missing}")
        Xa = emb[[emb_idx[a] for a in resolved_alleles]]
        # decision of the mean-proba ensemble is reported via per-seed decision mean;
        # cell_clfs for this drug hold the same seeds in order
        dec = np.mean([clf.decision_function(Xa) for clf in cell_clfs[drug]], axis=0)
        proba = np.mean([clf.predict_proba(Xa)[:, 1] for clf in cell_clfs[drug]], axis=0)
        for a, d, p in zip(resolved_alleles, dec, proba):
            allele_decision[drug][a] = float(d)
            allele_decision.setdefault(drug + "__proba", {})[a] = float(p)

    # gate: allele decision ranks == pure-carrier genome median-score ranks
    from scipy.stats import spearmanr

    gate_rows = []
    for drug in allele_decision:
        if drug.endswith("__proba"):
            continue
        pure = gdf[gdf.drug.eq(drug) & gdf.resolved.eq(1) & gdf.n_ctxm_alleles.eq(1)]
        meds = pure.groupby("major_allele")["embedding_score"].median()
        al = sorted(set(meds.index) & set(allele_decision[drug]))
        rho, _ = spearmanr([allele_decision[drug][a] for a in al], [meds[a] for a in al])
        gate_rows.append({"drug": drug, "n_alleles": len(al), "rho_decision_vs_genome_median": float(rho)})
        if not np.isclose(rho, 1.0):
            raise SystemExit(
                f"allele-decision rank gate failed for {drug}: rho={rho} (expected 1.0)")

    # ================= Task 1: ST decomposition =================
    summary_rows, within_rows, contrast_rows, stats_rows = [], [], [], []
    for drug in sorted(gdf.drug.unique()):
        sub = gdf[gdf.drug.eq(drug) & gdf.resolved.eq(1)]
        r_tot = int(sub.sir.eq("R").sum())
        n_tot = len(sub)
        for al, gr in sub.groupby("major_allele"):
            n_a, r_a = len(gr), int(gr.sir.eq("R").sum())
            lo, hi = cp_ci(r_a, n_a)
            st_counts = (gr.groupby("mlst").size().rename("n").reset_index()
                         .sort_values(["n", "mlst"], ascending=[False, True])
                         .set_index("mlst")["n"])
            dom_st, dom_n = str(st_counts.index[0]), int(st_counts.iloc[0])
            st_rates = gr.groupby("mlst").agg(n=("sir", "size"),
                                              R=("sir", lambda s: int(s.eq("R").sum())))
            st_rates["R_rate"] = st_rates["R"] / st_rates["n"]
            multi_st = st_rates[st_rates.n.ge(2)]
            summary_rows.append({
                "drug": drug, "allele": al, "n_genomes": n_a, "n_R": r_a,
                "R_rate": r_a / n_a, "ci95_low": lo, "ci95_high": hi,
                "n_ST": int(len(st_counts)), "dominant_ST": dom_st,
                "dominant_n": dom_n, "dominant_share": dom_n / n_a,
                "n_ST_with_n_ge_2": int(len(multi_st)),
                "R_rate_min_ST_n_ge_2": float(multi_st.R_rate.min()) if len(multi_st) else np.nan,
                "R_rate_max_ST_n_ge_2": float(multi_st.R_rate.max()) if len(multi_st) else np.nan,
                "n_R_STs": int((st_rates.R > 0).sum()),
                "median_embedding_score": float(gr.embedding_score.median()),
                "median_embedding_decision": allele_decision[drug].get(al, np.nan),
                "dllr": dllr_of.get(al, np.nan),
                "n_multi_allele_carriers": int(gr.n_ctxm_alleles.eq(2).sum()),
            })
            for st, row in st_rates.iterrows():
                within_rows.append({
                    "drug": drug, "allele": al, "ST": str(st),
                    "n_genomes": int(row.n), "n_R": int(row.R), "R_rate": float(row.R_rate),
                    "is_dominant_ST": int(str(st) == dom_st),
                })
        # within-ST allele contrast table (STs with >=2 resolved alleles)
        for st, gr in sub.groupby("mlst"):
            al_counts = gr.groupby("major_allele").size()
            if len(al_counts) < 2:
                continue
            for al, gr2 in gr.groupby("major_allele"):
                contrast_rows.append({
                    "drug": drug, "ST": str(st), "allele": al,
                    "n_genomes": len(gr2), "n_R": int(gr2.sir.eq("R").sum()),
                    "R_rate": float(gr2.sir.eq("R").mean()),
                })
        # stratified permutation (lineage-only null)
        codes, uniq = pd.factorize(sub["major_allele"], sort=True)
        r = sub.sir.eq("R").to_numpy(dtype=int)
        obs, p_perm = stratified_permutation(r, codes, sub["clone_group"].to_numpy())
        n_alleles = len(uniq)
        stats_rows.append({
            "test": f"{drug}|stratified_permutation|allele axis beyond clone_group",
            "n_genomes": n_tot, "n_R": r_tot, "n_alleles": n_alleles,
            "chi2_obs": obs, "p_one_sided": p_perm,
            "n_perm": N_PERM, "seed": PERM_SEED,
            "note": "permute R within clone_group strata; large p = cannot reject "
                    "pure lineage proxy (power limited by tiny R count)",
        })
        # R-event lineage concentration
        r_sub = sub[sub.sir.eq("R")]
        if len(r_sub):
            st_share = r_sub.mlst.value_counts(normalize=True).to_dict()
            st131_frac = st_share.get("131", 0.0)
            base = float(sub.mlst.eq("131").mean())
            stats_rows.append({
                "test": f"{drug}|descriptive|R lineage concentration",
                "n_genomes": n_tot, "n_R": len(r_sub), "n_alleles": n_alleles,
                "chi2_obs": np.nan, "p_one_sided": np.nan,
                "n_perm": np.nan, "seed": PERM_SEED,
                "note": f"R in ST131: {st131_frac:.2f} vs ST131 share among "
                        f"carriers {base:.3f}; R STs=" + json.dumps(
                            {str(k): int(v) for k, v in r_sub.mlst.value_counts().items()}),
            })

    summary_df = pd.DataFrame(summary_rows)
    within_df = pd.DataFrame(within_rows)
    contrast_df = pd.DataFrame(contrast_rows)

    # ================= Task 2: dual-lens convergence =================
    conv_rows = []
    dom_map = summary_df.set_index(["drug", "allele"])["dominant_ST"].to_dict()
    for drug in sorted(gdf.drug.unique()):
        sub = gdf[gdf.drug.eq(drug) & gdf.resolved.eq(1)]
        for al, gr in sub.groupby("major_allele"):
            conv_rows.append({
                "drug": drug, "allele": al, "n_genomes": len(gr),
                "n_R": int(gr.sir.eq("R").sum()),
                "R_rate": float(gr.sir.eq("R").mean()),
                "embedding_decision": allele_decision[drug].get(al, np.nan),
                "embedding_proba": allele_decision.get(drug + "__proba", {}).get(al, np.nan),
                "genome_median_score": float(gr.embedding_score.median()),
                "dllr": dllr_of.get(al, np.nan),
                "dominant_ST": dom_map.get((drug, al), ""),
            })
    conv_df = pd.DataFrame(conv_rows)
    for drug in sorted(conv_df.drug.unique()):
        adf = conv_df[conv_df.drug.eq(drug)].copy()
        for label, x in (("all", adf), ("n>=3", adf[adf.n_genomes.ge(3)])):
            x = x.dropna(subset=["embedding_decision", "dllr"])
            if len(x) < 3:
                stats_rows.append({
                    "test": f"{drug}|convergence|{label}|embedding_vs_dllr",
                    "n_genomes": np.nan, "n_R": np.nan, "n_alleles": len(x),
                    "chi2_obs": np.nan, "p_one_sided": np.nan, "n_perm": np.nan,
                    "seed": PERM_SEED, "note": "degenerate: <3 alleles",
                })
                continue
            for pair, (c1, c2) in (
                ("embedding_vs_dllr", ("embedding_decision", "dllr")),
                ("embedding_vs_Rrate", ("embedding_decision", "R_rate")),
                ("dllr_vs_Rrate", ("dllr", "R_rate")),
            ):
                rho, p = spearmanr(x[c1], x[c2])
                stats_rows.append({
                    "test": f"{drug}|convergence|{label}|{pair}",
                    "n_genomes": np.nan, "n_R": np.nan, "n_alleles": len(x),
                    "chi2_obs": float(rho), "p_one_sided": float(p),
                    "n_perm": np.nan, "seed": PERM_SEED,
                    "note": "Spearman rho in chi2_obs column; ties in R_rate (many 0s) "
                            "limit interpretation",
                })

    stats_df = pd.DataFrame(stats_rows)
    summary_df.to_csv(args.outdir / "ctxm_st_allele_summary.csv", index=False)
    within_df.to_csv(args.outdir / "ctxm_st_within_allele_st.csv", index=False)
    contrast_df.to_csv(args.outdir / "ctxm_st_within_st_alleles.csv", index=False)
    conv_df.to_csv(args.outdir / "ctxm_convergence_allele.csv", index=False)
    stats_df.to_csv(args.outdir / "ctxm_strengthening_stats.csv", index=False)

    # ================= Task 3: figure =================
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    drug_list = [d for _s, d, _m in WIN_CELLS]
    # y order: pip-tazo embedding decision descending
    pip = conv_df[conv_df.drug.eq(drug_list[0])].sort_values("embedding_decision",
                                                             ascending=False)
    alleles = pip.allele.tolist()
    y_of = {a: i for i, a in enumerate(alleles)}
    sts = sorted({str(s) for s in conv_df.dominant_ST})
    cmap = plt.get_cmap("tab20")
    st_color = {st: cmap(i % 20) for i, st in enumerate(sts)}

    fig = plt.figure(figsize=(12.0, 7.2), dpi=220)
    gs = fig.add_gridspec(2, 2, width_ratios=[2.0, 1.0], wspace=0.05, hspace=0.42,
                          left=0.11, right=0.98, top=0.90, bottom=0.16)
    ax_pip = fig.add_subplot(gs[0, 0])
    ax_erta = fig.add_subplot(gs[1, 0], sharey=ax_pip)
    ax_dllr = fig.add_subplot(gs[:, 1], sharey=ax_pip)

    def draw(ax, drug, use_decision: bool):
        sub = conv_df[conv_df.drug.eq(drug)].set_index("allele")
        col = "embedding_decision" if use_decision else "dllr"
        xs = [sub.loc[al, col] for al in alleles if al in sub.index]
        x_max = max(xs) if xs else 0.0
        for al in alleles:
            if al not in sub.index:
                continue
            row = sub.loc[al]
            x = row["embedding_decision"] if use_decision else row["dllr"]
            n, r = int(row["n_genomes"]), int(row["n_R"])
            st = str(row["dominant_ST"])
            ax.scatter(x, y_of[al], s=28 + 18 * np.sqrt(n), color=st_color[st],
                       edgecolors="black" if r else "none",
                       linewidths=1.2 if r else 0, zorder=3)
            if r:
                off = (-28, 7) if x >= x_max - 1e-12 else (10, 6)
                ax.annotate(f"{r}R", (x, y_of[al]), textcoords="offset points",
                            xytext=off, fontsize=8, fontweight="bold")

    draw(ax_pip, drug_list[0], True)
    draw(ax_erta, drug_list[1], True)
    sub_pip = conv_df[conv_df.drug.eq(drug_list[0])].set_index("allele")
    for al in alleles:
        if al not in sub_pip.index:
            continue
        row = sub_pip.loc[al]
        ax_dllr.scatter(row["dllr"], y_of[al], s=28 + 18 * np.sqrt(int(row["n_genomes"])),
                        color=st_color[str(row["dominant_ST"])],
                        edgecolors="black" if int(row["n_R"]) else "none",
                        linewidths=1.2 if int(row["n_R"]) else 0, zorder=3)

    ax_pip.set_title("piperacillin/tazobactam (logreg decision)", fontsize=10)
    ax_erta.set_title("ertapenem (logreg decision)", fontsize=10)
    ax_dllr.set_title("dllr (zero-shot allele lens)", fontsize=10)
    ax_pip.set_xlabel("mean logreg decision value (seeds 42/43/44)", fontsize=9)
    ax_erta.set_xlabel("mean logreg decision value (seeds 42/43/44)", fontsize=9)
    ax_dllr.set_xlabel("joint ΔLLR vs family WT (ESMC-600M)", fontsize=9)
    ax_pip.set_yticks(range(len(alleles)))
    ax_pip.set_yticklabels(alleles, fontsize=9)
    ax_pip.invert_yaxis()
    for ax in (ax_pip, ax_erta, ax_dllr):
        ax.tick_params(labelsize=8)
        ax.grid(True, alpha=0.25, linewidth=0.5)
    ax_erta.tick_params(labelleft=False)
    ax_dllr.tick_params(labelleft=False)

    st_handles = [Line2D([], [], marker="o", linestyle="", color=st_color[st],
                         label=f"ST{st}") for st in sts]
    size_handles = [
        Line2D([], [], marker="o", linestyle="", markersize=np.sqrt(28 + 18 * n) / 2.8,
               color="gray", label=f"n={n}") for n in (1, 20, 138)]
    fig.legend(handles=size_handles, title="genomes per allele group",
               fontsize=7, title_fontsize=8, loc="lower left",
               bbox_to_anchor=(0.11, 0.005), ncol=3, frameon=False)
    fig.legend(handles=st_handles, title="dominant ST (per cell)",
               fontsize=6.5, title_fontsize=8, loc="lower right",
               bbox_to_anchor=(0.98, 0.005), ncol=5, frameon=False)
    fig.suptitle("CTX-M allele-level formalization, family-split win cells "
                 "(black edge + #R = groups with resistant carriers)", fontsize=11)
    fig.savefig(args.outdir / "fig_ctxm_allele_level.png", bbox_inches="tight")
    plt.close(fig)

    overview = {
        "split": SPLIT,
        "test_genomes": len(test_g),
        "cells": cell_meta,
        "gate_auroc_vs_eval_csv": "pass (|delta|<1e-9 each cell)",
        "gate_allele_decision_vs_genome_median": gate_rows,
        "seeds": list(seeds),
        "n_perm": N_PERM, "perm_seed": PERM_SEED,
        "sha256": {
            "labels": label_sha,
            "splits": sha256_file(args.splits_dir / (SPLIT + ".npz")),
            "inventory": sha256_file(args.inventory),
            "clones": sha256_file(args.clones),
            "features": feat_prov.get("sha256", ""),
            "allele_npz": sha256_file(args.allele_npz),
            "dllr": sha256_file(args.dllr),
            "eval_csv": sha256_file(args.eval_csv),
        },
    }
    (args.outdir / "ctxm_strengthening_overview.json").write_text(
        json.dumps(overview, indent=2, ensure_ascii=False) + "\n")

    pd.set_option("display.width", 200)
    print("== allele summary ==")
    print(summary_df.to_string(index=False))
    print("\n== within-ST allele contrasts (STs with >=2 alleles) ==")
    print(contrast_df.to_string(index=False))
    print("\n== stats ==")
    print(stats_df.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
