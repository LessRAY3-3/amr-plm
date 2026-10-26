#!/usr/bin/env python3
"""Clone QC for G1/G1.5 — lifts PENDING_CLONE_QC (v4 plan 3.6-c closure).

Joins the species-prefixed clone groups of data/processed/genome_clones.csv
(scripts/18_fetch_mlst.py build; ``Ec_ST<st>`` / ``Kp_ST<st>`` / ``SINGLE_*``)
onto the development rows of data/processed/audit_v3/labels_genome_drug.csv
(development = ``holdout_reason == ""``, the same caliber as G1/G1.5). The
groups are MLST ST-clones — the same ST-clone caliber the genome_clonal split
freezes (not 40% identity clusters) — and unmapped genomes count as their own
singletons. v4 ruling: KPC carriers are development rows; only clinical-case
holdouts (nonempty holdout_reason) leave the development set. The QC then
annotates the 2026-10-15 verdict tables with per-cell clone concentration:

  audit_v3/g1_counts_with_clones.csv        22 G1 cells: + n_clones, top1_st,
                                            top3_st, final verdict
  audit_v3/g15_five_numbers_with_clones.csv 26 G1.5 rows: + n_clones, top1_st,
                                            top3_st

Verdict contract (final, supersedes PENDING_CLONE_QC):
  n_development >= 300 and n_R >= 30 and n_S >= 30  ->  PASS
  top3_st >= 0.50 on a PASS cell                  ->  verdict +CLONE_WARNING
  (top-3 STs covering half the development set = single-lineage collapse risk:
  random splits would leak lineage signal; read those cells on the 40%-cluster
  and family-extrapolation splits)
  anything else                                   ->  CASE_ONLY (unchanged)
  n_clones is a mandatory report column for every cell but sets no hard bar;
  badly collapsed cells are named in the report instead of being gated.

Usage (repo root): .venv/bin/python scripts/19_clone_qc.py
"""
from __future__ import annotations

import importlib.util
from collections import Counter
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
PROCESSED = REPO / "data" / "processed"
AUDIT_V3 = PROCESSED / "audit_v3"
CLONES_PATH = PROCESSED / "genome_clones.csv"
LABELS_PATH = AUDIT_V3 / "labels_genome_drug.csv"
AST_PATH = PROCESSED / "bvbrc_ast_raw.csv"
VARIANTS_PATH = PROCESSED / "amrfinder_variants.csv"
G1_PATH = AUDIT_V3 / "g1_counts.csv"
G15_PATH = AUDIT_V3 / "g15_five_numbers.csv"
G1_OUT = AUDIT_V3 / "g1_counts_with_clones.csv"
G15_OUT = AUDIT_V3 / "g15_five_numbers_with_clones.csv"

TOP3_WARNING = 0.50  # top-3 clone-group share triggering CLONE_WARNING
N_DEV_MIN, N_R_MIN, N_S_MIN = 300, 30, 30


def load_clone_map(path: Path = CLONES_PATH) -> dict[str, str]:
    """genome_id -> clone_group from scripts/18 output."""
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    return dict(zip(frame.genome_id, frame.clone_group))


def dev_genome_set(labels: pd.DataFrame, species: str, drug: str) -> set[str]:
    """Development genomes for one species x drug cell (clinical-case holdouts excluded)."""
    cell = labels[labels.species.eq(species) & labels.drug.eq(drug)]
    return set(cell[cell.holdout_reason.eq("")].genome_id)


def cell_clone_stats(genome_ids: set[str], clone_map: dict[str, str]) -> dict:
    """Clone concentration of one cell's development genome set.

    n_clones counts distinct clone groups (singletons each count once);
    top1_st / top3_st are the shares of the set covered by the largest /
    three largest groups (== STs, groups are species-prefixed).
    """
    groups = [clone_map.get(g, "UNMAPPED_" + g) for g in genome_ids]
    counts = Counter(groups)
    n = len(groups)
    top1 = counts.most_common(1)[0][1] if n else 0
    top3 = sum(c for _g, c in counts.most_common(3))
    n_unmapped = sum(1 for g in groups if g.startswith("UNMAPPED_"))
    return {
        "n_clones": len(counts),
        "top1_st": round(top1 / n, 4) if n else 0.0,
        "top3_st": round(top3 / n, 4) if n else 0.0,
        "n_unmapped": n_unmapped,
    }


def g1_verdict(n_dev: int, n_r: int, n_s: int, top3_st: float) -> str:
    """Final G1 verdict; CLONE_WARNING flags lineage-collapsed PASS cells."""
    if n_dev >= N_DEV_MIN and n_r >= N_R_MIN and n_s >= N_S_MIN:
        return "PASS+CLONE_WARNING" if top3_st >= TOP3_WARNING else "PASS"
    return "CASE_ONLY"


def attach_g1(g1: pd.DataFrame, labels: pd.DataFrame,
              clone_map: dict[str, str]) -> pd.DataFrame:
    rows = []
    for rec in g1.to_dict("records"):
        genomes = dev_genome_set(labels, rec["species"], rec["drug"])
        if len(genomes) != int(rec["n_development"]):
            raise SystemExit("caliber mismatch: %s/%s dev genomes %d != n_development %s"
                             % (rec["species"], rec["drug"], len(genomes),
                                rec["n_development"]))
        stats = cell_clone_stats(genomes, clone_map)
        rec.update({k: stats[k] for k in ("n_clones", "top1_st", "top3_st")})
        rec["verdict"] = g1_verdict(int(rec["n_development"]), int(rec["n_R"]),
                                    int(rec["n_S"]), stats["top3_st"])
        rows.append(rec)
    return pd.DataFrame(rows)


def load_labels_module():
    """scripts/14_build_labels.py loaded the same way scripts/17 does it."""
    spec = importlib.util.spec_from_file_location(
        "labels14", REPO / "scripts" / "14_build_labels.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_g15_labels(g15: pd.DataFrame) -> pd.DataFrame:
    """Development labels for the G1.5 drug panel.

    labels_genome_drug.csv only carries the 11 G1 beta-lactams, so the
    quinolone/polymyxin/doripenem cells are rebuilt with 14_build_labels on the
    raw AST at the exact caliber of scripts/17's g15_five_numbers (confirmed-only;
    KPC carriers stay in under v4 — the study B red line is allelic;
    drug_allowlist = the panel found in g15_five_numbers.csv).
    """
    mod = load_labels_module()
    ast = pd.read_csv(AST_PATH, dtype=str, keep_default_na=False)
    variants = pd.read_csv(VARIANTS_PATH, dtype=str, keep_default_na=False)
    labels, _inv, _audit, _groups, _stats = mod.build_labels(
        variants, ast, None, drug_allowlist=set(g15.drug))
    return labels


def attach_g15(g15: pd.DataFrame, labels: pd.DataFrame,
               clone_map: dict[str, str]) -> pd.DataFrame:
    rows = []
    for rec in g15.to_dict("records"):
        genomes = dev_genome_set(labels, rec["species"], rec["drug"])
        n_pheno = int(rec["n_pheno_R"]) + int(rec["n_pheno_S"])
        if len(genomes) != n_pheno:
            raise SystemExit("caliber mismatch: %s/%s phenotype genomes %d != R+S %d"
                             % (rec["species"], rec["drug"], len(genomes), n_pheno))
        stats = cell_clone_stats(genomes, clone_map)
        rec.update({k: stats[k] for k in ("n_clones", "top1_st", "top3_st")})
        rows.append(rec)
    return pd.DataFrame(rows)


def main() -> int:
    clone_map = load_clone_map()
    labels = pd.read_csv(LABELS_PATH, dtype=str, keep_default_na=False)
    g1 = pd.read_csv(G1_PATH, dtype=str, keep_default_na=False)
    g15 = pd.read_csv(G15_PATH, dtype=str, keep_default_na=False)

    g1_out = attach_g1(g1, labels, clone_map)
    g15_out = attach_g15(g15, load_g15_labels(g15), clone_map)
    g1_out.to_csv(G1_OUT, index=False)
    g15_out.to_csv(G15_OUT, index=False)

    n_unmapped = len(set(labels.genome_id) - set(clone_map))
    print("label genomes without clone group (zero AMRFinder rows, "
          "each counted as its own UNMAPPED group): %d/%d"
          % (n_unmapped, labels.genome_id.nunique()))

    n_pass = int(g1_out.verdict.str.startswith("PASS").sum())
    n_warn = int(g1_out.verdict.eq("PASS+CLONE_WARNING").sum())
    n_case = int(g1_out.verdict.eq("CASE_ONLY").sum())
    print("G1 final: %d PASS (%d with CLONE_WARNING) / %d CASE_ONLY"
          % (n_pass, n_warn, n_case))
    for rec in g1_out.to_dict("records"):
        print("  %-22s %-26s n_dev=%5s R=%5s S=%5s n_clones=%5s top1=%.3f "
              "top3=%.3f %s"
              % (rec["species"], rec["drug"], rec["n_development"], rec["n_R"],
                 rec["n_S"], rec["n_clones"], rec["top1_st"], rec["top3_st"],
                 rec["verdict"]))
    for rec in g15_out.to_dict("records"):
        print("  [G1.5] %-10s %-22s %-22s n_clones=%5s top1=%.3f top3=%.3f"
              % (rec["drug"], rec["species"], rec["class"], rec["n_clones"],
                 rec["top1_st"], rec["top3_st"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
