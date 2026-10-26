#!/usr/bin/env python3
"""V4 re-judgment analyses on confirmed-laboratory labels (audit_v3).

Reads data/processed/audit_v3 (produced by 14_build_labels.py) plus the raw
BV-BRC AST and AMRFinder variants tables, and writes the supporting tables for
the 2026-10-15 v4 re-judgment:

  - g1_counts_diff.csv        audit_v3 vs audit_v2 g1_counts deltas
  - g15_five_numbers.csv      per quinolone/polymyxin/carbapenem drug x species:
                              phenotype+point-mutation genome counts (R/S),
                              independent mutation-genome pairs, top mutation
                              phi with R, gyrA co-occurrence rate
  - year_distribution.csv     genome-level collection_year counts (missing incl.)
  - year_split_candidates.csv retrospective time-split boundary candidates
  - funnel.csv                AST -> assembly -> calling -> variants funnel
  - bla_carrying_rates.csv    three-layer bla carriage per species
  - organism_check.json       variants species <-> AST organism consistency
  - overlap_681_check.json    bla x point-mutation row overlap verification

Also renders figures/collection_year_distribution.png.

All phenotype handling reuses 14_build_labels.build_labels (confirmed-laboratory
rows only; conflicts/Intermediate dropped; MIC disabled). v4 ruling: KPC
carriers stay in study A development rows; the D179Y/Ω-loop red line is the
allelic study_b_d179y_exclusion.csv (stage-7 input), never a genome holdout.
Usage (repo root): .venv/bin/python scripts/17_v4_rejudgment.py
"""
from __future__ import annotations

import importlib.util
import json
import math
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from amr_contract import collection_year, sha256_file  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
PROCESSED = REPO / "data/processed"
AUDIT_V3 = PROCESSED / "audit_v3"
AUDIT_V2 = PROCESSED / "audit_v2"
FIGURES = REPO / "figures"
SPECIES = ("Escherichia coli", "Klebsiella pneumoniae")

CLASS_DRUGS = {
    "quinolone": ["ciprofloxacin", "levofloxacin", "nalidixic acid",
                  "moxifloxacin", "norfloxacin", "ofloxacin", "delafloxacin"],
    "polymyxin": ["colistin", "polymyxin b"],
    "carbapenem": ["meropenem", "imipenem", "ertapenem", "doripenem"],
}
ENDOGENOUS_PREFIXES = ("blaSHV", "blaOKP", "blaLEN", "blaEC")
ESBL_FAMILIES = {"CTX-M", "VEB", "GES", "PER", "SFO", "TLA", "BEL", "SHT", "THA", "HK"}
CARBAPENEMASE_FAMILIES = {"KPC", "NDM", "VIM", "IMP", "IMI", "NMC", "SME", "FRI",
                          "GIM", "SIM", "DIM", "PAM"}
OXA_48_LIKE = {"48", "181", "232", "244", "2058"}


def load_labels_module():
    spec = importlib.util.spec_from_file_location(
        "labels14", REPO / "scripts" / "14_build_labels.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def phi_coefficient(a: int, b: int, c: int, d: int) -> float:
    """2x2 phi for (mutation present) x (R); b = mutation+ S, c = mutation- R."""
    denom = math.sqrt((a + b) * (c + d) * (a + c) * (b + d))
    return (a * d - b * c) / denom if denom else float("nan")


def g1_diff() -> pd.DataFrame:
    old = pd.read_csv(AUDIT_V2 / "g1_counts.csv").set_index(["species", "drug"])
    new = pd.read_csv(AUDIT_V3 / "g1_counts.csv").set_index(["species", "drug"])
    rows = []
    for key in sorted(set(old.index) | set(new.index)):
        o = old.loc[key] if key in old.index else pd.Series(dtype=object)
        n = new.loc[key] if key in new.index else pd.Series(dtype=object)
        row = {"species": key[0], "drug": key[1]}
        for col in ("n_genomes", "n_development", "n_R", "n_S", "n_reserved"):
            ov = int(o[col]) if col in o else 0
            nv = int(n[col]) if col in n else 0
            row[f"{col}_v2"] = ov
            row[f"{col}_v3"] = nv
            row[f"{col}_delta"] = nv - ov
        row["verdict_v2"] = o.get("verdict", "")
        row["verdict_v3"] = n.get("verdict", "")
        rows.append(row)
    return pd.DataFrame(rows)


def g15_five_numbers(mod, ast: pd.DataFrame, variants: pd.DataFrame) -> tuple:
    all_drugs = [d for drugs in CLASS_DRUGS.values() for d in drugs]
    labels, _, _, _, _ = mod.build_labels(variants, ast, None, drug_allowlist=set(all_drugs))
    labels = labels[labels.holdout_reason.eq("")]  # same development caliber as G1
    point = variants[variants.point_mutation.eq("1") | variants.method.str.startswith("POINT")]
    pair = point[["genome_id", "gene_symbol"]].drop_duplicates()
    mut_by_genome = pair.groupby("genome_id").gene_symbol.agg(set).to_dict()
    rows = []
    for cls, drugs in CLASS_DRUGS.items():
        for drug in drugs:
            for species in SPECIES:
                g = labels[labels.species.eq(species) & labels.drug.eq(drug)]
                r_genomes = set(g[g.sir.eq("R")].genome_id)
                s_genomes = set(g[g.sir.eq("S")].genome_id)
                r_with = {x for x in r_genomes if x in mut_by_genome}
                s_with = {x for x in s_genomes if x in mut_by_genome}
                carriers = r_with | s_with
                counts = pair[pair.genome_id.isin(carriers)].groupby("gene_symbol").genome_id.nunique()
                row = {"class": cls, "drug": drug, "species": species,
                       "n_pheno_R": len(r_genomes), "n_pheno_S": len(s_genomes),
                       "n_pheno_with_point_R": len(r_with),
                       "n_pheno_with_point_S": len(s_with),
                       "n_mutation_genome_pairs": int(len(pair[pair.genome_id.isin(carriers)]))}
                if len(counts):
                    top = counts.sort_values(ascending=False).index[0]
                    top_carriers = set(pair[pair.gene_symbol.eq(top)].genome_id) & carriers
                    a = len(top_carriers & r_genomes)
                    b = len(top_carriers & s_genomes)
                    c = len(r_genomes - top_carriers)
                    d = len(s_genomes - top_carriers)
                    gyrA = set(point[point.gene_symbol.str.startswith("gyrA") &
                                    ~point.gene_symbol.eq(top)].genome_id)
                    row.update({"top_mutation": top, "top_carrier_R": a, "top_carrier_S": b,
                                "top_phi": round(phi_coefficient(a, b, c, d), 4),
                                "gyrA_cooccur_top": round(len(top_carriers & gyrA) / len(top_carriers), 4)
                                if top_carriers else float("nan")})
                else:
                    row.update({"top_mutation": "", "top_carrier_R": 0, "top_carrier_S": 0,
                                "top_phi": float("nan"), "gyrA_cooccur_top": float("nan")})
                rows.append(row)
    return pd.DataFrame(rows), labels


def year_tables(ast: pd.DataFrame, labels: pd.DataFrame) -> tuple:
    records = ast[["genome_id", "species", "collection_year", "collection_date"]].to_dict("records")
    frame = pd.DataFrame({"genome_id": ast.genome_id, "species": ast.species,
                          "year": [collection_year(r) for r in records]}).drop_duplicates("genome_id")
    dist = (frame.assign(year=frame.year.replace("", "missing"))
            .groupby("year").species.value_counts().unstack(fill_value=0))
    for species in SPECIES:
        if species not in dist:
            dist[species] = 0
    dist = dist[list(SPECIES)]
    dist["n_genomes"] = dist.sum(axis=1)
    dist.index.name = "year"
    dist = dist.reset_index().sort_values("year")
    label_years = labels.assign(year=labels.genome_id.map(frame.set_index("genome_id").year))
    candidates = []
    known = frame[frame.year.ne("")]
    known_labels = label_years[label_years.year.ne("")]
    for cut in (2017, 2018, 2019, 2020):
        train = known[known.year.astype(int) <= cut]
        test = known[known.year.astype(int) > cut]
        train_lab = known_labels[known_labels.year.astype(int) <= cut]
        test_lab = known_labels[known_labels.year.astype(int) > cut]
        candidates.append(
            {"boundary": f"<={cut} | {cut + 1}-2023",
             "train_genomes": len(train), "test_genomes": len(test),
             "test_share": round(len(test) / len(known), 4),
             "excluded_missing_genomes": int((frame.year == "").sum()),
             "train_label_rows": len(train_lab), "test_label_rows": len(test_lab),
             "excluded_missing_label_rows": int((label_years.year == "").sum())})
    return dist, pd.DataFrame(candidates), frame


def funnel(ast: pd.DataFrame, variants: pd.DataFrame, labels: pd.DataFrame) -> pd.DataFrame:
    ast_map = ast.drop_duplicates("genome_id").set_index("genome_id").species
    ast_genomes = len(ast_map)
    variant_by_species = variants.drop_duplicates("genome_id").species.value_counts().to_dict()
    record_audit = pd.read_csv(AUDIT_V3 / "ast_record_audit.csv",
                               usecols=["genome_id", "source_status"],
                               dtype=str, keep_default_na=False)
    predicted_genomes = set(record_audit[record_audit.source_status.eq("predicted")].genome_id)
    unverified_genomes = set(record_audit[record_audit.source_status.eq("unverified")].genome_id)
    label_genomes = set(labels.genome_id)

    def split(genomes):
        return (sum(ast_map.get(g) == SPECIES[0] for g in genomes),
                sum(ast_map.get(g) == SPECIES[1] for g in genomes))

    def row(step, genomes, note, ec=None, kp=None):
        if not isinstance(genomes, int):
            if ec is None:
                ec, kp = split(genomes)
            genomes = len(genomes)
        return {"step": step, "n_genomes": genomes, "n_ec": ec, "n_kp": kp, "note": note}

    variant_genomes = set(variants.genome_id)
    zero_hit = set(ast_map.index) - variant_genomes
    return pd.DataFrame([
        row("AST genomes (BV-BRC, two species)", ast_genomes,
            "genome_id distinct in bvbrc_ast_raw",
            *ast_map.value_counts().reindex(SPECIES).tolist()),
        row("with assembly (download campaign)", 22866,
            "manifest status=ok (LOG 2026-10-10, win4070)", 12912, 9954),
        row("download success (contig md5 ok)", 22866,
            "22,866/22,866 status=ok", 12912, 9954),
        row("AMRFinder report produced", 22866,
            "tsv 100% incl. retry pass", 12912, 9954),
        row("in variants table (>=1 row)", len(variant_genomes),
            "amrfinder_variants.csv",
            variant_by_species.get(SPECIES[0], 0), variant_by_species.get(SPECIES[1], 0)),
        row("zero-hit genomes (report header only)", len(zero_hit),
            "no bla / no point rows", *split(zero_hit)),
        row("genomes with >=1 predicted AST row", predicted_genomes,
            "method=Computational Prediction etc."),
        row("predicted genomes surviving confirmed-only labels",
            predicted_genomes & label_genomes, "retain >=1 accepted confirmed label"),
        row("predicted genomes with no accepted label left",
            predicted_genomes - label_genomes, "dropped from labels_genome_drug"),
        row("genomes with >=1 unverified AST row", unverified_genomes,
            "evidence empty and no prediction marker"),
    ])


def bla_family(symbol: str) -> str:
    rest = symbol[3:]
    if rest.upper().startswith("CTX-M"):
        return "CTX-M"
    return re.split(r"[-_]", rest)[0]


def is_carbapenemase(symbol: str) -> bool:
    family = bla_family(symbol).upper()
    if family in CARBAPENEMASE_FAMILIES:
        return True
    if family == "OXA":
        suffix = re.split(r"[-_]", symbol[3:], maxsplit=1)[-1]
        return suffix in OXA_48_LIKE
    return False


def bla_rates(variants: pd.DataFrame, ast: pd.DataFrame) -> pd.DataFrame:
    point = variants.point_mutation.eq("1") | variants.method.str.startswith("POINT")
    # Carriage = bla allele/protein calls; promoter point rows (blaSHV_C-112A,
    # blaTEMp_C32T, ...) are mutations of a locus, not evidence of carriage.
    bla = variants[variants.gene_symbol.str.startswith("bla") & ~point].copy()
    bla["family"] = bla.gene_symbol.map(bla_family)
    bla["endogenous"] = bla.gene_symbol.str.startswith(ENDOGENOUS_PREFIXES)
    bla["esbl"] = (~bla.endogenous) & bla.family.isin(ESBL_FAMILIES)
    bla["carbapenemase"] = (~bla.endogenous) & bla.gene_symbol.map(is_carbapenemase)
    per_genome = bla.groupby(["species", "genome_id"]).agg(
        any_bla=("gene_symbol", "size"), endogenous=("endogenous", "all"),
        esbl=("esbl", "any"), carbapenemase=("carbapenemase", "any")).reset_index()
    totals = ast.drop_duplicates("genome_id").species.value_counts().to_dict()
    rows = []
    for species in SPECIES:
        g = per_genome[per_genome.species.eq(species)]
        n_total = totals[species]
        any_bla = len(g)
        rows.append({"species": species, "n_genomes": n_total, "n_any_bla": any_bla,
                     "rate_any_bla": round(any_bla / n_total, 4),
                     "n_endogenous_only": int(g.endogenous.sum()),
                     "rate_endogenous_only": round(g.endogenous.sum() / n_total, 4),
                     "n_acquired": int((~g.endogenous).sum()),
                     "rate_acquired": round((~g.endogenous).sum() / n_total, 4),
                     "n_acquired_esbl": int(g.esbl.sum()),
                     "n_acquired_carbapenemase": int(g.carbapenemase.sum())})
    return pd.DataFrame(rows)


def organism_check(variants: pd.DataFrame, ast: pd.DataFrame) -> dict:
    ast_map = ast.drop_duplicates("genome_id").set_index("genome_id").species
    v_genomes = set(variants.genome_id)
    mismatches = sum(1 for g, s in zip(variants.genome_id, variants.species)
                     if ast_map.get(g) != s)
    marker = {}
    for gene in ("ompK36", "ompK35", "uhpT"):
        sub = variants[variants.gene_symbol.str.startswith(gene)]
        marker[gene] = sub.species.value_counts().to_dict()
    return {"variants_species_counts": variants.species.value_counts().to_dict(),
            "variants_genomes": len(v_genomes),
            "genomes_absent_from_ast_cohort": len(v_genomes - set(ast_map.index)),
            "species_mismatch_rows": mismatches,
            "species_specific_marker_rows": marker,
            "expected_organism_flag": {"Escherichia coli": "-O Escherichia",
                                       "Klebsiella pneumoniae": "-O Klebsiella_pneumoniae"},
            "verdict": "PASS" if mismatches == 0 and not (v_genomes - set(ast_map.index))
            else "FAIL"}


def overlap_681(variants: pd.DataFrame) -> dict:
    point = variants.point_mutation.eq("1") | variants.method.str.startswith("POINT")
    overlap = variants[variants.gene_symbol.str.startswith("bla") & point]
    counts = overlap.gene_symbol.value_counts().to_dict()
    return {"overlap_rows": int(len(overlap)),
            "by_gene_symbol": counts,
            "expected": {"blaSHV_C-112A": 354, "blaTEMp_C32T": 262,
                         "blaTEMp_G162T": 62, "blaTEMp_C141G": 3},
            "verdict": "PASS" if counts == {"blaSHV_C-112A": 354, "blaTEMp_C32T": 262,
                                            "blaTEMp_G162T": 62, "blaTEMp_C141G": 3}
            else "MISMATCH"}


def year_figure(dist: pd.DataFrame) -> None:
    FIGURES.mkdir(exist_ok=True)
    known = dist[dist.year.ne("missing")]
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.bar(known.year, known.n_genomes, color="#3b6ea5")
    ax.set_xlabel("collection_year (genome level, BV-BRC AST cohort)")
    ax.set_ylabel("genomes")
    ax.set_title("Collection-year distribution, E. coli + K. pneumoniae AST cohort (n=22,866)")
    ax.tick_params(axis="x", rotation=45)
    missing = int(dist[dist.year.eq("missing")].n_genomes.iloc[0]) if (dist.year == "missing").any() else 0
    ax.text(0.01, 0.98, f"missing year: {missing} genomes", transform=ax.transAxes,
            va="top", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIGURES / "collection_year_distribution.png", dpi=150)
    plt.close(fig)


def main() -> int:
    ast = pd.read_csv(PROCESSED / "bvbrc_ast_raw.csv", dtype=str, keep_default_na=False)
    variants = pd.read_csv(PROCESSED / "amrfinder_variants.csv", dtype=str, keep_default_na=False)
    labels = pd.read_csv(AUDIT_V3 / "labels_genome_drug.csv", dtype=str, keep_default_na=False)
    mod = load_labels_module()

    g1_diff().to_csv(AUDIT_V3 / "g1_counts_diff.csv", index=False)
    g15, _ = g15_five_numbers(mod, ast, variants)
    g15.to_csv(AUDIT_V3 / "g15_five_numbers.csv", index=False)
    dist, candidates, _frame = year_tables(ast, labels)
    dist.to_csv(AUDIT_V3 / "year_distribution.csv", index=False)
    candidates.to_csv(AUDIT_V3 / "year_split_candidates.csv", index=False)
    year_figure(dist)
    funnel(ast, variants, labels).to_csv(AUDIT_V3 / "funnel.csv", index=False)
    bla_rates(variants, ast).to_csv(AUDIT_V3 / "bla_carrying_rates.csv", index=False)
    (AUDIT_V3 / "organism_check.json").write_text(
        json.dumps(organism_check(variants, ast), indent=2) + "\n")
    (AUDIT_V3 / "overlap_681_check.json").write_text(
        json.dumps(overlap_681(variants), indent=2) + "\n")

    outputs = ["g1_counts_diff.csv", "g15_five_numbers.csv", "year_distribution.csv",
               "year_split_candidates.csv", "funnel.csv", "bla_carrying_rates.csv",
               "organism_check.json", "overlap_681_check.json"]
    manifest = {name: {"sha256": sha256_file(AUDIT_V3 / name)} for name in outputs}
    manifest["figures/collection_year_distribution.png"] = {
        "sha256": sha256_file(FIGURES / "collection_year_distribution.png")}
    print(json.dumps(manifest, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
