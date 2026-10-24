#!/usr/bin/env python3
"""CTX-M allele vs literature-phenotype alignment for family-split win cells.

Question: in the family-split win cells (piperacillin/tazobactam, ertapenem;
logreg on ESMC-600M genome embeddings), does the embedding score ranking of
test genomes align with the known enzymology of the CTX-M alleles they carry
(all test alleles are training-unseen by construction of the family split)?

Method:
  1. test genome -> CTX-M allele(s) via audit_v3 gene_inventory (feature_eligible
     bla_protein rows; allele_id per 17b_embed_alleles.allele_id); train-side
     allele set is empty (pure TEM/SHV train), so every test call is unseen.
  2. per-allele phenotype annotation from data/processed/ctxm_allele_phenotype.csv
     (BLDB snapshot + literature; irl_grade 0/1/2 = classic ESBL / positional
     evidence only / published allele-level BLI resistance).
  3. genome embedding score = mean predict_proba(R) over logreg seeds 42/43/44,
     re-fit per cell exactly like 16_kmer_baseline; AUROC re-derived and checked
     against results/embed_baseline/family_lofo_eval.csv (variant=full rows).
  4. Stats: (primary) carriers of IRL-documented alleles (irl_grade>=2) vs rest,
     Mann-Whitney + rank-biserial; sensitivity with >=1 (adds positional-only);
     (allele-level) per-allele median score (alleles with n>=3) vs irl_grade
     Spearman; post-hoc axes d240g_ceftazidimase and BLDB subfamily reported
     descriptively (genome-level Mann-Whitney). Degenerate inputs are reported
     as such, never silently dropped.

Outputs (results/embed_baseline/):
  ctxm_phenotype_alignment_genome.csv  per genome x drug-cell score + alleles
  ctxm_phenotype_alignment_allele.csv  per-allele medians + annotation
  ctxm_phenotype_alignment_stats.csv   every planned test, incl. degenerate
  ctxm_phenotype_alignment.md          methods + tables + conclusion

Usage (repo root): .venv/bin/python scripts/embed_02_ctxm_phenotype_alignment.py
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
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_PHENO = REPO / "data/processed/ctxm_allele_phenotype.csv"
DEFAULT_EVAL_CSV = REPO / "results/embed_baseline/family_lofo_eval.csv"
DEFAULT_OUTDIR = REPO / "results/embed_baseline"

WIN_CELLS = (
    ("Escherichia coli", "piperacillin/tazobactam", "logreg"),
    ("Escherichia coli", "ertapenem", "logreg"),
)
DEFAULT_SEEDS = (42, 43, 44)
SPLIT = "family"
MIN_ALLELE_N = 3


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
    scored = scored.sort_values(["_id", "_cov", "_m", "allele_id"], ascending=[False, False, False, True])
    return str(scored.iloc[0]["allele_id"])


def mw_summary(x: np.ndarray, y: np.ndarray) -> dict:
    """Mann-Whitney two-sided + rank-biserial; degenerate inputs flagged."""
    from scipy.stats import mannwhitneyu

    out = {
        "n1": int(len(x)), "n2": int(len(y)),
        "median1": float(np.median(x)) if len(x) else np.nan,
        "median2": float(np.median(y)) if len(y) else np.nan,
        "U": np.nan, "p_two_sided": np.nan, "rank_biserial": np.nan, "note": "",
    }
    if len(x) == 0 or len(y) == 0:
        out["note"] = "degenerate: empty group"
        return out
    if len(np.unique(np.concatenate([x, y]))) == 1:
        out["note"] = "degenerate: all scores tied"
        return out
    res = mannwhitneyu(x, y, alternative="two-sided")
    out["U"] = float(res.statistic)
    out["p_two_sided"] = float(res.pvalue)
    out["rank_biserial"] = float(2.0 * res.statistic / (len(x) * len(y)) - 1.0)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--pheno", type=Path, default=DEFAULT_PHENO)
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
    pheno = pd.read_csv(args.pheno, dtype=str, keep_default_na=False)
    pheno["irl_grade"] = pd.to_numeric(pheno["irl_grade"], errors="coerce")
    pheno["d240g_ceftazidimase"] = pd.to_numeric(pheno["d240g_ceftazidimase"], errors="coerce")
    pheno_idx = {r["allele"]: r for r in pheno.to_dict("records")}

    def grade_of(allele: str, field: str, default=np.nan) -> float:
        row = pheno_idx.get(allele)
        if row is None:
            return default
        val = pd.to_numeric(pd.Series([row[field]]), errors="coerce").iloc[0]
        return float(val) if pd.notna(val) else default

    train_g = set(labels.iloc[sp["train_idx"]].genome_id)
    test_g = set(labels.iloc[sp["test_idx"]].genome_id)
    train_alleles = set(ctxm_alleles_by_genome(inventory, m17b, train_g)["allele_id"])
    test_rows = ctxm_alleles_by_genome(inventory, m17b, test_g)
    by_genome: dict[str, list[str]] = test_rows.groupby("genome_id")["allele_id"].apply(
        lambda s: sorted(set(s))).to_dict()
    major = {g: major_allele(gr) for g, gr in test_rows.groupby("genome_id")}

    # ---- embedding scores, re-fit per win cell (AUROC checked vs eval CSV)
    lookup, feat_prov = m20.load_feature_lookup(args.features)
    eval_ref = pd.read_csv(args.eval_csv, dtype=str, keep_default_na=False)
    genome_records: list[dict] = []
    stats_records: list[dict] = []
    cell_meta: dict[str, dict] = {}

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
        scores = []
        for seed in seeds:
            clf = m16.get_model(model, seed)
            clf.fit(X_tr, y_tr)
            scores.append(clf.predict_proba(X_te)[:, 1].astype(np.float64))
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
            alleles = by_genome.get(g, [])
            resolved = [a for a in alleles if np.isfinite(grade_of(a, "irl_grade"))]
            genome_records.append({
                "drug": drug, "genome_id": g, "sir": "R" if y else "S",
                "embedding_score": float(s),
                "ctxm_alleles": ";".join(alleles),
                "n_ctxm_alleles": len(alleles),
                "major_allele": major.get(g, ""),
                "unresolved_call": int(bool(alleles) and not resolved),
                "no_call": int(not alleles),
            })

    genome_df = pd.DataFrame(genome_records)

    # ---- attach phenotype annotation (all-alleles 口径: worst-grade allele wins;
    #      also keep major-allele 口径 as separate columns)
    for scope, col_prefix in (("all", "all"), ("major", "major")):
        irl, d240, sub = [], [], []
        for r in genome_records:
            alleles = r["ctxm_alleles"].split(";") if r["ctxm_alleles"] else []
            if scope == "major":
                alleles = [r["major_allele"]] if r["major_allele"] else []
            grades = [grade_of(a, "irl_grade") for a in alleles]
            grades = [g for g in grades if np.isfinite(g)]
            flags = [grade_of(a, "d240g_ceftazidimase") for a in alleles]
            flags = [f for f in flags if np.isfinite(f)]
            subs = [str(pheno_idx[a]["bldb_subfamily"]) for a in alleles
                    if a in pheno_idx and str(pheno_idx[a]["bldb_subfamily"]).strip()]
            irl.append(max(grades) if grades else np.nan)
            d240.append(max(flags) if flags else np.nan)
            sub.append(subs[0] if subs else "")
        genome_df[f"{col_prefix}_irl_grade"] = irl
        genome_df[f"{col_prefix}_d240g"] = d240
        genome_df[f"{col_prefix}_bldb_subfamily"] = sub

    genome_df.to_csv(args.outdir / "ctxm_phenotype_alignment_genome.csv", index=False)

    # ---- allele-level summary (resolved alleles only)
    allele_rows = []
    for drug in sorted(genome_df.drug.unique()):
        sub = genome_df[genome_df.drug.eq(drug)]
        for allele in sorted({a for g in sub.ctxm_alleles for a in g.split(";") if a}):
            carriers = sub[sub.ctxm_alleles.str.split(";").apply(lambda xs, a=allele: a in xs)]
            ann = pheno_idx.get(allele, {})
            allele_rows.append({
                "drug": drug, "allele": allele, "n_carriers": len(carriers),
                "median_score": float(carriers.embedding_score.median()),
                "q1_score": float(carriers.embedding_score.quantile(0.25)),
                "q3_score": float(carriers.embedding_score.quantile(0.75)),
                "median_score_sir_R": float(carriers[carriers.sir.eq("R")].embedding_score.median())
                if carriers.sir.eq("R").any() else np.nan,
                "irl_grade": ann.get("irl_grade", ""),
                "d240g_ceftazidimase": ann.get("d240g_ceftazidimase", ""),
                "bldb_subfamily": ann.get("bldb_subfamily", ""),
                "irl_evidence": ann.get("irl_evidence", ""),
                "sources": ann.get("sources", ""),
            })
    allele_df = pd.DataFrame(allele_rows)
    allele_df.to_csv(args.outdir / "ctxm_phenotype_alignment_allele.csv", index=False)

    # ---- planned tests
    from scipy.stats import spearmanr

    def add_stat(name: str, **kw) -> None:
        stats_records.append({"test": name, **kw})

    for drug, meta in cell_meta.items():
        sub = genome_df[genome_df.drug.eq(drug)]
        resolvable = sub[sub.all_irl_grade.notna()]
        # (a1) primary: documented IRL (grade>=2) vs rest
        mask_doc = resolvable.all_irl_grade.ge(2)
        mw = mw_summary(resolvable[mask_doc].embedding_score.to_numpy(),
                        resolvable[~mask_doc].embedding_score.to_numpy())
        add_stat(f"{drug}|genome_group|irl_grade>=2 (primary)", **mw)
        # (a2) sensitivity: grade>=1 (adds positional-only CTX-M-189)
        mask_pos = resolvable.all_irl_grade.ge(1)
        mw = mw_summary(resolvable[mask_pos].embedding_score.to_numpy(),
                        resolvable[~mask_pos].embedding_score.to_numpy())
        add_stat(f"{drug}|genome_group|irl_grade>=1 (sensitivity)", **mw)
        # (b) allele-level Spearman, n>=3, all-alleles 口径
        adf = allele_df[(allele_df.drug.eq(drug)) & allele_df.n_carriers.ge(MIN_ALLELE_N)
                        & ~allele_df.allele.eq("CTX-M")]
        adf = adf.copy()
        adf["irl_grade"] = pd.to_numeric(adf["irl_grade"], errors="coerce")
        if adf.irl_grade.nunique() <= 1:
            add_stat(f"{drug}|allele_spearman|irl_grade (n>=3)", n_alleles=len(adf),
                     rho=np.nan, p=np.nan,
                     note=f"degenerate: irl_grade constant "
                          f"({adf.irl_grade.iloc[0] if len(adf) else 'NA'}) across alleles")
        else:
            rho, p = spearmanr(adf.irl_grade, adf.median_score)
            add_stat(f"{drug}|allele_spearman|irl_grade (n>=3)", n_alleles=len(adf),
                     rho=float(rho), p=float(p), note="descriptive; n small")
        # post-hoc axes
        for axis, col in (("d240g", "all_d240g"), ("bldb_subfamily", "all_bldb_subfamily")):
            resolvable2 = sub[sub[col].notna() & sub[col].ne("")]
            if axis == "d240g":
                hi = resolvable2[resolvable2[col].ge(0.5)].embedding_score.to_numpy()
                lo = resolvable2[resolvable2[col].lt(0.5)].embedding_score.to_numpy()
            else:
                hi = resolvable2[resolvable2[col].eq("CTX-M-1-like")].embedding_score.to_numpy()
                lo = resolvable2[resolvable2[col].eq("CTX-M-9-like")].embedding_score.to_numpy()
            mw = mw_summary(hi, lo)
            add_stat(f"{drug}|genome_group|post-hoc {axis} (hi/1-like vs lo/9-like)", **mw)
        adf2 = adf.copy()
        adf2["d240g_ceftazidimase"] = pd.to_numeric(adf2["d240g_ceftazidimase"], errors="coerce")
        if adf2.d240g_ceftazidimase.nunique() > 1:
            rho, p = spearmanr(adf2.d240g_ceftazidimase, adf2.median_score)
            add_stat(f"{drug}|allele_spearman|post-hoc d240g (n>=3)", n_alleles=len(adf2),
                     rho=float(rho), p=float(p), note="post-hoc descriptive")
        else:
            add_stat(f"{drug}|allele_spearman|post-hoc d240g (n>=3)", n_alleles=len(adf2),
                     rho=np.nan, p=np.nan, note="degenerate: d240g constant among n>=3 alleles")

    stats_df = pd.DataFrame(stats_records)
    stats_df.to_csv(args.outdir / "ctxm_phenotype_alignment_stats.csv", index=False)

    # ---- summary blocks for the markdown
    overview = {
        "split": SPLIT,
        "train_genomes": len(train_g),
        "test_genomes": len(test_g),
        "train_ctxm_allele_set": sorted(train_alleles),
        "test_genomes_with_ctxm_call": len(by_genome),
        "test_genomes_multi_allele": sum(1 for v in by_genome.values() if len(v) > 1),
        "test_allele_counts": pd.Series(
            [a for v in by_genome.values() for a in v]).value_counts().to_dict(),
        "cells": cell_meta,
        "features_sha256": feat_prov.get("sha256", ""),
        "labels_sha256": label_sha,
        "eval_csv_sha256": sha256_file(args.eval_csv),
        "pheno_csv_sha256": sha256_file(args.pheno),
        "seeds": list(seeds),
    }
    (args.outdir / "ctxm_phenotype_alignment_overview.json").write_text(
        json.dumps(overview, indent=2, ensure_ascii=False) + "\n")

    print(json.dumps({k: overview[k] for k in
                      ("test_genomes", "test_allele_counts", "cells")}, indent=2, ensure_ascii=False))
    print(stats_df.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
