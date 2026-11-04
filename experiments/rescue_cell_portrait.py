#!/usr/bin/env python3
"""B5: rescue-cell portrait — on the V >= 2 plateau, which cells flip and which don't.

The v2 dose-response study established two things quantitatively: the embedding
channel needs at least two distinct test-side genome vectors for a credible flip
to be mechanically possible (0/20 degenerate cells, threshold in (1, 2]), and
above that gate the credible-flip rate is a low plateau (6/49 = 12.2%) that does
not rise with diversity. It left the natural follow-up unanswered: among the 49
cells that clear the gate, what distinguishes the 6 that flip from the 43 that
do not?

This script answers that question descriptively. It builds one row per gate cell
(69 OK cells -> 49 with n_vec_cell >= 2) annotated with:

  * outcome ladder: delta > 0, delta_ci_lo > 0, credible_flip (the frozen
    reportable / train_fragile rules are carried over, never re-tuned);
  * the two channels: presence AUROC, embedding AUROC, delta and its CI;
  * family, held symbol, species, drug, drug class and the bla-side lineage
    composition of the cell's test genomes (AMRFinder allele_name parsed with
    the exact ``classify_functional`` kernel from rescue_lineage_catalog.py);
  * cell size (n_test / n_test_R / n_test_S), n_vec_cell and n_cell_test_genomes;
  * era window and year TVD (computed from the frozen split tables with the
    same TVD definition the published era-quality tables use; those tables are
    re-verified against it, fail-closed);
  * secondary-model readouts (canonical win4070 rf/xgb): v1 arms from the v1
    canonical table, v2 extension arms from the 2026-11-05
    ``rescue_law_generalization_v2_canonical`` replay (logreg stays the v2
    table's own row; the two agree on every shared citation arm).

Everything is descriptive: proportions, fixed buckets and rank correlations,
explicitly labelled as such in every product. No new model is trained, no
hypothesis test is used as a gate, and no pre-registered criterion is changed.
The only fail-closed checks are consistency anchors (69 OK / 49 gate / 6
credible cells, one replication row per cell, a labels/feature/CI agreement
check) so a drifted input aborts instead of producing a softer portrait.

Read-only inputs; all products land in ``results/rescue_cell_portrait/`` with a
``.sha256`` sidecar each. Nothing under results/rescue_law_generalization*/
or results/embed_baseline/ is written.

Usage (repo root):
  .venv/bin/python experiments/rescue_cell_portrait.py
  .venv/bin/python experiments/rescue_cell_portrait.py --self-check
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import sha256_file  # noqa: E402

V1 = REPO / "results/rescue_law_generalization"
V2 = REPO / "results/rescue_law_generalization_v2"
CANON = REPO / "results/rescue_law_generalization_canonical"
OUT_DIR = REPO / "results/rescue_cell_portrait"

DOSE_CELLS = V2 / "dose_response_cells.csv"
V2_REPL = V2 / "cross_domain_replication_v2.csv"
V2_CANONICAL = REPO / "results/rescue_law_generalization_v2_canonical"
V2_CANONICAL_REPL = V2_CANONICAL / "cross_domain_replication_v2.csv"
CANON_REPL = CANON / "cross_domain_replication.csv"
V1_ERA = V1 / "era_matching_quality_nonbla.csv"
V2_ERA = V2 / "era_matching_quality_nonbla_v2.csv"
MULTI_ERA = REPO / "results/multi_family_holdout/era_matching_quality.csv"
V1_SPLITS = V1 / "splits"
V2_SPLITS = V2 / "splits"
BLA_SPLITS = {
    "family_era_matched": REPO / "data/processed/splits_era_matched/family_era_matched.csv",
    "family_era_matched_shv":
        REPO / "results/multi_family_holdout/splits/family_era_matched_shv.csv",
    "family_era_matched_tem":
        REPO / "results/multi_family_holdout/splits/family_era_matched_tem.csv",
}
BLA_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
BLA_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
LINEAGE_PARSER = REPO / "experiments/rescue_lineage_catalog.py"

OUT_CELLS = OUT_DIR / "cells_annotated.csv"
OUT_BUCKETS = OUT_DIR / "bucket_stats.csv"
OUT_STATS = OUT_DIR / "portrait_stats.json"
OUT_REPORT = OUT_DIR / "report.md"
OUT_FIG = OUT_DIR / "fig_rescue_cell_portrait.png"
OUT_PROV = OUT_DIR / "provenance.json"

GATE_MIN_NVEC = 2
MODELS = ("logreg", "rf", "xgb")
PRIMARY_MODEL = "logreg"
SPACES = ("sul_dfr", "amg", "fq")

# Consistency anchors from results/rescue_law_generalization_v2 (read-only).
ANCHOR_OK_CELLS = 69
ANCHOR_GATE_CELLS = 49
ANCHOR_CREDIBLE_FLIPS = 6

# Descriptive bins. Fixed before looking at bucket rates; the 0.60 presence edge
# is the round value that separates the observed flips, and is reported as a
# post-hoc descriptive cut, never as a criterion.
PRESENCE_BINS = ((0.0, 0.40, "<0.40"), (0.40, 0.60, "0.40-0.60"),
                 (0.60, 0.80, "0.60-0.80"), (0.80, 1.01, ">=0.80"))
NVEC_BINS = ((2, 3, "2"), (3, 6, "3-5"), (6, 10, "6-9"),
             (10, 20, "10-19"), (20, 10 ** 9, "20+"))
NTEST_BINS = ((0, 50, "<50"), (50, 100, "50-99"), (100, 300, "100-299"),
              (300, 1000, "300-999"), (1000, 10 ** 9, ">=1000"))
PRESENCE_CUT = 0.60
EMBEDDING_CUT = 0.60

DRUG_CLASS = {
    "ampicillin": "penicillin",
    "piperacillin/tazobactam": "penicillin+inhibitor",
    "cefotaxime": "cephalosporin_3g",
    "ceftazidime": "cephalosporin_3g",
    "ceftriaxone": "cephalosporin_3g",
    "aztreonam": "monobactam",
    "ertapenem": "carbapenem",
    "meropenem": "carbapenem",
    "gentamicin": "aminoglycoside",
    "amikacin": "aminoglycoside",
    "tobramycin": "aminoglycoside",
    "trimethoprim": "folate_pathway",
    "sulfamethoxazole": "folate_pathway",
    "trimethoprim/sulfamethoxazole": "folate_pathway",
    "ciprofloxacin": "fluoroquinolone",
    "levofloxacin": "fluoroquinolone",
    "moxifloxacin": "fluoroquinolone",
}


def die(msg: str) -> None:
    raise SystemExit("rescue-cell-portrait fail-closed: " + msg)


# ---------------------------------------------------------------------------
# Pure-logic helpers (self-check only; no artifact reads)
# ---------------------------------------------------------------------------

def wilson_ci(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n <= 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (max(0.0, (c - half) / d), min(1.0, (c + half) / d))


def bucket_of(value: float, bins) -> str:
    """Map a value into the first half-open [lo, hi) bucket; abort outside."""
    v = float(value)
    for lo, hi, label in bins:
        if lo <= v < hi:
            return label
    die("value " + repr(value) + " falls outside the declared bins")


def flip_status(credible: bool, delta_ci_lo: float, delta: float) -> str:
    """Outcome ladder, ordered from strongest to weakest."""
    if bool(credible):
        return "credible_flip"
    if float(delta_ci_lo) > 0:
        return "nominal_only"
    if float(delta) > 0:
        return "positive_direction"
    return "no_positive_gap"


def decompose_delta(presence: float, embedding: float) -> dict:
    """Split delta = (embedding - 0.5) + (0.5 - presence) exactly.

    ``driver`` names the larger of the two terms: a flip is presence-led when
    the presence baseline sits far below random, embedding-led when the
    embedding channel ranks far above random while presence is ordinary.
    """
    shortfall = 0.5 - float(presence)
    excess = float(embedding) - 0.5
    if abs(shortfall) > abs(excess):
        driver = "presence_led"
    elif abs(excess) > abs(shortfall):
        driver = "embedding_led"
    else:
        driver = "balanced"
    return dict(presence_shortfall=shortfall, embedding_excess=excess,
                delta_rebuilt=shortfall + excess, driver=driver)


def dominant_lineage(counts: dict) -> str:
    """Coarse lineage label from allele-call counts (bla side only)."""
    total = sum(v for v in counts.values() if v > 0)
    if total <= 0:
        return "unclassified"
    top = max(counts, key=lambda k: (counts[k], k))
    if counts[top] / total >= 0.5:
        if top == "broad_spectrum":
            return "broad_spectrum"
        return str(top)
    return "mixed"


def _rankdata(values: np.ndarray) -> np.ndarray:
    """Average ranks, ties shared (Spearman without a scipy dependency)."""
    x = np.asarray(values, dtype=float)
    n = len(x)
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(n, dtype=float)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and x[order[j + 1]] == x[order[i]]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return ranks


def _pearson(a: np.ndarray, b: np.ndarray) -> float:
    a = a - a.mean()
    b = b - b.mean()
    den = math.sqrt(float((a * a).sum()) * float((b * b).sum()))
    if den == 0:
        return float("nan")
    return float((a * b).sum() / den)


def spearman_descriptive(x, y, rng, n_boot: int = 2000) -> dict:
    """Spearman rho with a percentile bootstrap interval.

    Descriptive only: no p-value is used as evidence and nothing is gated on
    it. Draws whose resampled axis is constant score rho=0 (declared), which
    keeps heavily tied variables (n_vec_cell) from biasing the interval.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    keep = ~(np.isnan(x) | np.isnan(y))
    x, y = x[keep], y[keep]
    n = int(len(x))
    if n < 4 or np.unique(x).size < 2 or np.unique(y).size < 2:
        return dict(n=n, rho=None, ci_lo=None, ci_hi=None, n_boot=0,
                    method="not computed (n<4 or a constant axis)")
    rho = _pearson(_rankdata(x), _rankdata(y))
    idx = rng.integers(0, n, (n_boot, n))
    boots = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        draw = idx[b]
        boots[b] = _pearson(_rankdata(x[draw]), _rankdata(y[draw]))
    degenerate = int((~np.isfinite(boots)).sum())
    boots = np.where(np.isfinite(boots), boots, 0.0)
    return dict(n=n, rho=round(rho, 4),
                ci_lo=round(float(np.percentile(boots, 2.5)), 4),
                ci_hi=round(float(np.percentile(boots, 97.5)), 4),
                n_boot=int(n_boot), n_degenerate_draws=degenerate,
                degenerate_convention="constant-axis draw scored rho=0",
                method="Spearman rho; percentile bootstrap over resampled rows; "
                       "descriptive, no p-value used as a criterion")


def tvd_years(train_years, test_years) -> float:
    """Total-variation distance between two collection-year marginals."""
    a = pd.Series(train_years).dropna().astype(int).value_counts()
    b = pd.Series(test_years).dropna().astype(int).value_counts()
    if a.empty or b.empty:
        return float("nan")
    a = a / a.sum()
    b = b / b.sum()
    idx = a.index.union(b.index)
    return float(0.5 * np.abs(a.reindex(idx, fill_value=0)
                              - b.reindex(idx, fill_value=0)).sum())


def summarize_series(values) -> dict:
    s = pd.Series([float(v) for v in values if pd.notna(v)])
    if s.empty:
        return dict(n=0, median=None, q1=None, q3=None, min=None, max=None, mean=None)
    return dict(n=int(len(s)), median=round(float(s.median()), 4),
                q1=round(float(s.quantile(0.25)), 4),
                q3=round(float(s.quantile(0.75)), 4),
                min=round(float(s.min()), 4), max=round(float(s.max()), 4),
                mean=round(float(s.mean()), 4))


def bucket_table(cells: pd.DataFrame, dimension: str, column: str,
                 order=None) -> pd.DataFrame:
    """Flip-rate table over one partition of the cell set.

    Fails closed when the buckets do not cover every cell exactly once, so a
    silently dropped cell can never shrink a denominator.
    """
    if column not in cells.columns:
        die("bucket dimension " + dimension + " has no column " + column)
    if cells[column].isna().any():
        die("bucket dimension " + dimension + " has "
            + str(int(cells[column].isna().sum())) + " missing values")
    observed = list(cells[column].unique())
    if order is None:
        order = sorted(observed)
    else:
        extra = sorted(set(observed) - set(order))
        order = list(order) + extra
    rows = []
    for bucket in order:
        sub = cells[cells[column] == bucket]
        if sub.empty:
            continue
        k = int(sub["credible_flip"].sum())
        n = int(len(sub))
        lo, hi = wilson_ci(k, n)
        rows.append(dict(
            dimension=dimension, bucket=str(bucket), n_cells=n,
            n_delta_positive=int((sub["delta_auroc"] > 0).sum()),
            n_ci_positive=int((sub["delta_ci_lo"] > 0).sum()),
            n_credible_flips=k, flip_rate=round(k / n, 4),
            wilson_lo=round(lo, 4), wilson_hi=round(hi, 4),
            median_presence_auroc=round(float(sub["auroc_presence"].median()), 4),
            median_embedding_auroc=round(float(sub["auroc_embedding"].median()), 4),
            median_delta=round(float(sub["delta_auroc"].median()), 4),
            median_n_vec_cell=float(sub["n_vec_cell"].median()),
            median_n_test=float(sub["n_test"].median()),
            domain_mix="+".join(sorted(sub["domain"].unique())),
            descriptive=True))
    table = pd.DataFrame(rows)
    if table.empty or int(table["n_cells"].sum()) != len(cells):
        die("bucket dimension " + dimension + " covers "
            + str(int(table["n_cells"].sum()) if not table.empty else 0)
            + "/" + str(len(cells)) + " cells")
    return table


def md_table(headers: list[str], rows: list[list]) -> str:
    out = ["| " + " | ".join(headers) + " |",
           "|" + "|".join("---" for _ in headers) + "|"]
    for row in rows:
        out.append("| " + " | ".join(str(v) for v in row) + " |")
    return "\n".join(out)


def _fmt(x, digits: int = 3) -> str:
    if x is None:
        return "NA"
    if isinstance(x, (float, np.floating)):
        if math.isnan(float(x)):
            return "NA"
        return f"{float(x):.{digits}f}"
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    return str(x)


# ---------------------------------------------------------------------------
# Inputs and annotation
# ---------------------------------------------------------------------------

def load_lineage_parser():
    """The AMRFinder functional-class parse kernel from rescue_lineage_catalog."""
    spec = importlib.util.spec_from_file_location("rescue_lineage_catalog_portrait",
                                                  LINEAGE_PARSER)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.classify_functional


def model_wide(rep: pd.DataFrame) -> pd.DataFrame:
    sub = rep[rep["model"].isin(MODELS)][
        ["arm", "species", "drug", "model", "auroc_embedding", "delta_auroc",
         "delta_ci_lo", "flip", "credible_flip"]].copy()
    wide = sub.pivot_table(index=["arm", "species", "drug"], columns="model",
                           values=["auroc_embedding", "delta_auroc", "delta_ci_lo",
                                   "flip", "credible_flip"], aggfunc="first")
    wide.columns = [a + "_" + b for a, b in wide.columns]
    return wide.reset_index()


def flag_rows(rep: pd.DataFrame) -> pd.DataFrame:
    sub = rep[rep["model"] == PRIMARY_MODEL][
        ["arm", "species", "drug", "n_train", "n_test", "n_train_R", "n_test_R",
         "n_test_S", "reportable", "train_fragile", "flip",
         "credible_flip", "status"]].copy()
    sub["n_train_S"] = sub["n_train"] - sub["n_train_R"]
    return sub


def split_path(arm: str, version: str, args) -> Path:
    if version in ("v1", "v1-cited") and arm in BLA_SPLITS:
        return BLA_SPLITS[arm]
    if version == "v2":
        return args.v2_splits / (arm + ".csv")
    return args.v1_splits / (arm + ".csv")


def annotate_cells(args) -> tuple[pd.DataFrame, dict]:
    dose = pd.read_csv(args.dose_cells)
    dose["species"] = dose["species"].astype(str)
    dose["drug"] = dose["drug"].astype(str)
    if len(dose) != ANCHOR_OK_CELLS:
        die(f"dose table has {len(dose)} OK cells, anchor is {ANCHOR_OK_CELLS}")
    gate = dose[dose["n_vec_cell"] >= GATE_MIN_NVEC].copy()
    if len(gate) != ANCHOR_GATE_CELLS:
        die(f"gate set has {len(gate)} cells, anchor is {ANCHOR_GATE_CELLS}")
    if int(gate["credible_flip"].sum()) != ANCHOR_CREDIBLE_FLIPS:
        die(f"gate set has {int(gate['credible_flip'].sum())} credible flips, "
            f"anchor is {ANCHOR_CREDIBLE_FLIPS}")
    if (gate["auroc_embedding"] == 0.5).any():
        die("a gate cell has a constant embedding channel (AUROC exactly 0.5)")

    canon = pd.read_csv(args.canon_repl)
    v2rep = pd.read_csv(args.v2_repl)
    v2canon = pd.read_csv(args.v2_canonical_repl)
    for frame in (canon, v2rep, v2canon):
        frame["species"] = frame["species"].astype(str)
        frame["drug"] = frame["drug"].astype(str)

    v1_arms = set(canon["arm"].unique())
    v2_arms = set(v2rep.loc[v2rep["arm_provenance"] != "cited", "arm"].unique())
    overlap = v1_arms & v2_arms
    if overlap:
        die("v1 and v2 arm registries overlap: " + str(sorted(overlap)))

    # The canonical v2 replay carries rf/xgb for the extension arms; its logreg
    # rows cover only the citation arms, so logreg keeps coming from the v2 table.
    # Both must agree wherever they overlap (fail-closed on drift).
    c_log = v2canon[v2canon["model"] == PRIMARY_MODEL].set_index(
        ["arm", "species", "drug"]).sort_index()
    v_log = v2rep[v2rep["model"] == PRIMARY_MODEL].set_index(
        ["arm", "species", "drug"]).sort_index()
    shared = c_log.index.intersection(v_log.index)
    if len(shared) == 0:
        die("canonical v2 replay and the v2 table share no logreg row")
    for col in ("auroc_presence", "auroc_embedding", "delta_auroc", "delta_ci_lo",
                "delta_ci_hi"):
        drift = float((c_log.loc[shared, col] - v_log.loc[shared, col]).abs().max())
        if drift > 1e-9:
            die(f"canonical v2 logreg {col} differs from the v2 table (max {drift:.2e})")
    for col in ("flip", "credible_flip"):
        if bool((c_log.loc[shared, col] != v_log.loc[shared, col]).any()):
            die(f"canonical v2 logreg {col} disagrees with the v2 table")

    v2_sec = v2canon[(v2canon["model"] != PRIMARY_MODEL)
                     & (v2canon["arm"].isin(v2_arms))]
    sec_arms = set(v2_sec["arm"].unique())
    if sec_arms != v2_arms:
        die("canonical v2 secondary models do not cover the v2 arms: "
            + str(sorted(v2_arms - sec_arms)))
    for model in MODELS[1:]:
        got = set(v2_sec.loc[v2_sec["model"] == model, "arm"].unique())
        if got != v2_arms:
            die(f"canonical v2 {model} rows do not cover the v2 arms: "
                + str(sorted(v2_arms - got)))

    canon_models = model_wide(canon)
    v2_block = pd.concat(
        [v2rep[(v2rep["arm"].isin(v2_arms)) & (v2rep["model"] == PRIMARY_MODEL)],
         v2_sec], ignore_index=True)
    v2_models = model_wide(v2_block)
    models = pd.concat([canon_models, v2_models], ignore_index=True)
    dup = models.duplicated(["arm", "species", "drug"], keep=False)
    if dup.any():
        die("duplicate model rows after the v1/v2 concat: "
            + str(models.loc[dup, ["arm", "species", "drug"]].head(3).to_dict("records")))

    canon_flags = flag_rows(canon)
    v2_flags = flag_rows(v2rep[v2rep["arm"].isin(v2_arms)])
    flags = pd.concat([canon_flags, v2_flags], ignore_index=True)
    dup = flags.duplicated(["arm", "species", "drug"], keep=False)
    if dup.any():
        die("duplicate flag rows after the v1/v2 concat: "
            + str(flags.loc[dup, ["arm", "species", "drug"]].head(3).to_dict("records")))

    cells = gate.merge(flags, on=["arm", "species", "drug"], how="left",
                       validate="one_to_one", suffixes=("", "_rep"))
    if cells["n_test"].isna().any():
        die("gate cells without a replication row: "
            + str(cells.loc[cells["n_test"].isna(), ["arm", "species", "drug"]]
                  .to_dict("records")))
    cells = cells.merge(models, on=["arm", "species", "drug"], how="left",
                        validate="one_to_one")
    diff = (cells["auroc_embedding"] - cells["auroc_embedding_logreg"]).abs()
    if float(diff.max()) > 1e-9:
        die(f"logreg embedding AUROC differs from the dose table (max {diff.max():.2e})")
    for model in MODELS[1:]:
        missing = cells["auroc_embedding_" + model].isna()
        if missing.any():
            die(f"{int(missing.sum())} gate cells have no {model} readout: "
                + str(cells.loc[missing, ["arm", "species", "drug"]]
                      .head(3).to_dict("records")))
    if bool((cells["credible_flip"] != cells["credible_flip_rep"]).any()):
        die("credible_flip disagrees between the dose table and the replication table")
    if bool((cells["flip"] != cells["flip_rep"]).any()):
        die("nominal flip disagrees between the dose table and the replication table")
    cells = cells.drop(columns=[c for c in ("credible_flip_rep", "flip_rep",
                                            "status_rep") if c in cells.columns])
    if int(cells["credible_flip"].sum()) != ANCHOR_CREDIBLE_FLIPS:
        die("credible flip count changed after the merges")

    # --- era window and year TVD, uniformly from the frozen split tables -----
    era_rows = []
    era_check = []
    for _i, r in cells.iterrows():
        path = split_path(str(r["arm"]), str(r["version"]), args)
        if not path.is_file():
            die("missing split table for " + str(r["arm"]) + ": " + str(path))
        sp = pd.read_csv(path, dtype={"genome_id": str})
        train = sp.loc[sp["split"] == "train", "collection_year"]
        test = sp.loc[sp["split"] == "test", "collection_year"]
        era_rows.append(dict(
            arm=r["arm"],
            era_train_year_min=float(train.min()), era_train_year_max=float(train.max()),
            era_test_year_min=float(test.min()), era_test_year_max=float(test.max()),
            year_tvd=round(tvd_years(train, test), 6)))
        era_check.append(dict(arm=r["arm"], test_min=float(test.min()),
                              test_max=float(test.max()),
                              tvd=round(tvd_years(train, test), 6)))
    era = pd.DataFrame(era_rows).drop_duplicates("arm")
    cells = cells.merge(era, on="arm", how="left", validate="many_to_one")
    for tbl_path, label in ((args.v1_era, "v1"), (args.v2_era, "v2"),
                            (args.multi_era, "multi_family")):
        pub = pd.read_csv(tbl_path)
        for _i, r in pub.iterrows():
            hit = era_check
            match = [c for c in hit if c["arm"] == r["split"]]
            if not match:
                continue
            m = match[0]
            if abs(m["tvd"] - float(r["year_tvd"])) > 1e-5:
                die(f"{label} era table TVD for {r['split']} is {r['year_tvd']}, "
                    f"recomputed {m['tvd']}")
            if (int(m["test_min"]) != int(r["test_year_min"])
                    or int(m["test_max"]) != int(r["test_year_max"])):
                die(f"{label} era table year window for {r['split']} drifted")

    # --- lineage composition (bla side) -------------------------------------
    classify = load_lineage_parser()
    inv = pd.read_csv(args.bla_inventory, dtype={"genome_id": str},
                      usecols=["genome_id", "gene_symbol", "allele_name",
                               "call_kind", "feature_eligible"])
    inv = inv[(inv["call_kind"] == "bla_protein")
              & (inv["feature_eligible"] == True)]  # noqa: E712
    bla_labels = pd.read_csv(args.bla_labels, dtype={"genome_id": str})

    lineage = []
    for _i, r in cells.iterrows():
        if r["domain"] != "bla":
            lineage.append(dict(lineage_class="n_a_nonbla", lineage_esbl_share=np.nan,
                                lineage_broad_share=np.nan, lineage_irt_share=np.nan,
                                lineage_other_share=np.nan, n_alleles_cell=np.nan,
                                n_lineage_genomes=np.nan))
            continue
        sp = pd.read_csv(split_path(str(r["arm"]), str(r["version"]), args),
                         dtype={"genome_id": str})
        test_ids = set(sp.loc[sp["split"] == "test", "genome_id"])
        cell_ids = set(bla_labels.loc[
            (bla_labels["species"] == r["species"]) & (bla_labels["drug"] == r["drug"])
            & (bla_labels["genome_id"].isin(test_ids)), "genome_id"])
        sub = inv[inv["genome_id"].isin(cell_ids)
                  & inv["gene_symbol"].str.contains(str(r["holdout_family"]),
                                                    na=False, regex=False)]
        if sub.empty:
            die(f"bla cell {r['arm']} / {r['species']} / {r['drug']} has no "
                f"{r['holdout_family']} allele record in the inventory")
        classes = sub["allele_name"].map(classify).value_counts().to_dict()
        total = sum(classes.values())
        shares = {k: classes.get(k, 0) / total
                  for k in ("ESBL", "broad_spectrum", "IRT")}
        other = 1.0 - sum(shares.values())
        lineage.append(dict(
            lineage_class=dominant_lineage(classes),
            lineage_esbl_share=round(shares["ESBL"], 4),
            lineage_broad_share=round(shares["broad_spectrum"], 4),
            lineage_irt_share=round(shares["IRT"], 4),
            lineage_other_share=round(max(0.0, other), 4),
            n_alleles_cell=int(sub["allele_name"].nunique()),
            n_lineage_genomes=int(len(cell_ids))))
    cells = pd.concat([cells.reset_index(drop=True),
                       pd.DataFrame(lineage)], axis=1)

    # --- derived descriptive columns ----------------------------------------
    cells["drug_class"] = cells["drug"].map(DRUG_CLASS)
    if cells["drug_class"].isna().any():
        die("unmapped drug(s): "
            + str(sorted(cells.loc[cells["drug_class"].isna(), "drug"].unique())))
    cells["frac_S"] = cells["n_test_S"] / cells["n_test"]
    cells["presence_bucket"] = cells["auroc_presence"].map(lambda v: bucket_of(v, PRESENCE_BINS))
    cells["n_vec_bucket"] = cells["n_vec_cell"].map(lambda v: bucket_of(v, NVEC_BINS))
    cells["n_test_bucket"] = cells["n_test"].map(lambda v: bucket_of(v, NTEST_BINS))
    dec = cells.apply(lambda r: decompose_delta(r["auroc_presence"],
                                                r["auroc_embedding"]), axis=1)
    cells["presence_shortfall"] = [d["presence_shortfall"] for d in dec]
    cells["embedding_excess"] = [d["embedding_excess"] for d in dec]
    cells["delta_driver"] = [d["driver"] for d in dec]
    rebuilt = cells["presence_shortfall"] + cells["embedding_excess"]
    if float((rebuilt - cells["delta_auroc"]).abs().max()) > 1e-9:
        die("delta decomposition does not rebuild delta exactly")
    cells["flip_status"] = [
        flip_status(c, lo, d) for c, lo, d in
        zip(cells["credible_flip"], cells["delta_ci_lo"], cells["delta_auroc"])]
    cells["n_models_available"] = 1 + cells["auroc_embedding_rf"].notna().astype(int) \
        + cells["auroc_embedding_xgb"].notna().astype(int)
    cells["n_models_flip"] = (cells["credible_flip"].astype(int)
                              + cells["credible_flip_rf"].fillna(False)
                              .astype(bool).astype(int)
                              + cells["credible_flip_xgb"].fillna(False)
                              .astype(bool).astype(int))
    cells["all_models_flip"] = (cells["n_models_flip"] == cells["n_models_available"])
    cells["models_tested"] = np.where(cells["n_models_available"] == 3,
                                      "logreg+rf+xgb", "logreg")
    cells["cell_id"] = (cells["arm"] + "|" + cells["species"].str.replace(" ", "_")
                        + "|" + cells["drug"].str.replace("/", "_"))
    cells["descriptive"] = True

    cells = cells.sort_values(["domain", "arm", "species", "drug"]).reset_index(drop=True)
    return cells


# ---------------------------------------------------------------------------
# Descriptive statistics
# ---------------------------------------------------------------------------

RANK_PAIRS = (
    ("auroc_presence", "delta_auroc"),
    ("auroc_presence", "auroc_embedding"),
    ("auroc_embedding", "delta_auroc"),
    ("n_vec_cell", "delta_auroc"),
    ("n_vec_cell", "delta_ci_lo"),
    ("n_test", "delta_auroc"),
    ("n_test", "delta_ci_lo"),
    ("n_test_S", "delta_auroc"),
)


def build_stats(cells: pd.DataFrame, seed: int = 42) -> dict:
    rng = np.random.default_rng(seed)
    flips = cells[cells["credible_flip"]]
    nonflips = cells[~cells["credible_flip"]]
    stats = dict(interpretation="descriptive; no gate, no new inferential test",
                 seed=seed,
                 gate=dict(definition="cell status OK and n_vec_cell >= 2",
                           n_ok_cells=int(ANCHOR_OK_CELLS), n_gate_cells=int(len(cells)),
                           n_degenerate_excluded=int(ANCHOR_OK_CELLS - len(cells)),
                           n_credible_flips=int(len(flips)),
                           credible_rate=round(len(flips) / len(cells), 4),
                           credible_wilson_95=[round(v, 4) for v in
                                               wilson_ci(len(flips), len(cells))]))
    metrics = ("auroc_presence", "auroc_embedding", "delta_auroc", "delta_ci_lo",
               "delta_ci_hi", "n_vec_cell", "n_cell_test_genomes", "n_test",
               "n_test_R", "n_test_S", "frac_S", "n_alleles_cell")
    stats["profile_by_outcome"] = {
        "credible_flip": {m: summarize_series(flips[m]) for m in metrics},
        "no_credible_flip": {m: summarize_series(nonflips[m]) for m in metrics}}
    stats["separation"] = dict(
        max_presence_among_flips=round(float(flips["auroc_presence"].max()), 4),
        min_presence_among_nonflips=round(float(nonflips["auroc_presence"].min()), 4),
        nonflips_below_flip_max_presence=int(
            (nonflips["auroc_presence"] < float(flips["auroc_presence"].max())).sum()),
        n_nonflips=int(len(nonflips)),
        min_embedding_among_flips=round(float(flips["auroc_embedding"].min()), 4),
        max_embedding_among_nonflips=round(float(nonflips["auroc_embedding"].max()), 4),
        n_flips_with_embedding_below_presence=int(
            (flips["auroc_embedding"] < flips["auroc_presence"]).sum()),
        note="threshold-free view of the two channels: no flip exceeds the flip-side "
             "presence maximum, and a high embedding alone is neither present in "
             "every flip nor absent from non-flips")
    ladder = cells["flip_status"].value_counts().to_dict()
    nominal = cells[cells["flip_status"] == "nominal_only"]
    stats["outcome_ladder"] = dict(
        counts={k: int(ladder.get(k, 0)) for k in
                ("credible_flip", "nominal_only", "positive_direction", "no_positive_gap")},
        nominal_only_excluded_by=[
            dict(cell_id=str(r["cell_id"]), reportable=bool(r["reportable"]),
                 train_fragile=bool(r["train_fragile"]),
                 reason=("train_fragile" if bool(r["train_fragile"]) else "not_reportable"))
            for _i, r in nominal.iterrows()],
        statement="delta > 0 in " + str(int(ladder.get("credible_flip", 0)
                                           + ladder.get("nominal_only", 0)
                                           + ladder.get("positive_direction", 0)))
                  + "/" + str(len(cells)) + " cells, the CI clears zero in "
                  + str(int(ladder.get("credible_flip", 0)
                            + ladder.get("nominal_only", 0))) + "/" + str(len(cells))
                  + ", and the frozen reportability rules leave "
                  + str(int(ladder.get("credible_flip", 0))) + "/" + str(len(cells)))
    two = {}
    for pres_low in (True, False):
        for emb_high in (True, False):
            sel = cells[((cells["auroc_presence"] < PRESENCE_CUT) == pres_low)
                         & ((cells["auroc_embedding"] >= EMBEDDING_CUT) == emb_high)]
            k = int(sel["credible_flip"].sum())
            n = int(len(sel))
            two[("presence<" + str(PRESENCE_CUT) if pres_low
                 else "presence>=" + str(PRESENCE_CUT))
                + " & " + ("embedding>=" + str(EMBEDDING_CUT) if emb_high
                           else "embedding<" + str(EMBEDDING_CUT))] = dict(
                n_cells=n, n_credible_flips=k, flip_rate=round(k / n, 4) if n else None)
    stats["two_by_two"] = dict(
        presence_cut=PRESENCE_CUT, embedding_cut=EMBEDDING_CUT,
        cells=two,
        note="post-hoc round cuts chosen for display; not a criterion and not "
             "pre-registered")
    stats["rank_correlations"] = [
        dict(x=a, y=b, **spearman_descriptive(cells[a], cells[b], rng))
        for a, b in RANK_PAIRS]
    binary = spearman_descriptive(cells["n_vec_cell"],
                                  cells["credible_flip"].astype(float), rng)
    binary.update(x="n_vec_cell", y="credible_flip",
                  method="point-biserial Spearman rho (flip coded 0/1); "
                         "descriptive, no p-value used as a criterion")
    stats["rank_correlations"].append(binary)
    per_flip = []
    for _i, r in flips.iterrows():
        d = decompose_delta(r["auroc_presence"], r["auroc_embedding"])
        per_flip.append(dict(
            cell_id=str(r["cell_id"]), domain=str(r["domain"]),
            holdout_family=str(r["holdout_family"]), species=str(r["species"]),
            drug=str(r["drug"]), drug_class=str(r["drug_class"]),
            lineage_class=str(r["lineage_class"]),
            n_vec_cell=int(r["n_vec_cell"]), n_test=int(r["n_test"]),
            auroc_presence=round(float(r["auroc_presence"]), 4),
            auroc_embedding=round(float(r["auroc_embedding"]), 4),
            delta_auroc=round(float(r["delta_auroc"]), 4),
            delta_ci_lo=round(float(r["delta_ci_lo"]), 4),
            presence_shortfall=round(d["presence_shortfall"], 4),
            embedding_excess=round(d["embedding_excess"], 4),
            driver=d["driver"],
            n_models_available=int(r["n_models_available"]),
            n_models_flip=int(r["n_models_flip"]),
            all_models_flip=bool(r["all_models_flip"]),
            era_window=[int(r["era_test_year_min"]), int(r["era_test_year_max"])]))
    stats["flip_decomposition"] = dict(
        per_flip=per_flip,
        aggregate=dict(
            mean_presence_shortfall=round(float(np.mean(
                [p["presence_shortfall"] for p in per_flip])), 4),
            mean_embedding_excess=round(float(np.mean(
                [p["embedding_excess"] for p in per_flip])), 4),
            median_presence_shortfall=round(float(np.median(
                [p["presence_shortfall"] for p in per_flip])), 4),
            median_embedding_excess=round(float(np.median(
                [p["embedding_excess"] for p in per_flip])), 4),
            drivers={k: int(sum(1 for p in per_flip if p["driver"] == k))
                     for k in ("presence_led", "embedding_led", "balanced")}),
        statement="delta = (embedding - 0.5) + (0.5 - presence) exactly; the driver "
                  "label names the larger term per cell, so the counts and the means "
                  "can disagree (a single large presence collapse dominates the mean)")
    stats["model_robustness"] = dict(
        n_cells_three_models=int((cells["n_models_available"] == 3).sum()),
        n_cells_logreg_only=int((cells["n_models_available"] == 1).sum()),
        flips_by_model={
            m: int(cells["credible_flip_" + m].fillna(False).astype(bool).sum()
                   if m != "logreg" else cells["credible_flip"].astype(bool).sum())
            for m in MODELS},
        all_three_model_flips=[str(r["cell_id"]) for _i, r in
                               cells[cells["all_models_flip"]
                                     & (cells["n_models_available"] == 3)].iterrows()],
        logreg_only_flips=[str(r["cell_id"]) for _i, r in
                           cells[cells["credible_flip"]
                                 & (cells["n_models_flip"] == 1)].iterrows()],
        secondary_only_flips=[
            dict(cell_id=str(r["cell_id"]),
                 model="rf" if bool(r["credible_flip_rf"]) else "xgb")
            for _i, r in cells[(~cells["credible_flip"])
                               & (cells["n_models_flip"] > 0)].iterrows()],
        note="all gate cells carry logreg+rf+xgb: v1 arms from the v1 canonical "
             "win4070 table, v2 extension arms from the 2026-11-05 canonical v2 "
             "replay; no cell in this portrait was re-fitted")
    stats["era"] = dict(
        flip_windows=[dict(cell_id=p["cell_id"], window=p["era_window"]) for p in per_flip],
        all_flip_windows_overlap_nonflip_span=bool(
            flips["era_test_year_min"].min() >= nonflips["era_test_year_min"].min()
            and flips["era_test_year_max"].max() <= nonflips["era_test_year_max"].max()),
        year_tvd_range_flips=[round(float(flips["year_tvd"].min()), 4),
                              round(float(flips["year_tvd"].max()), 4)],
        year_tvd_range_nonflips=[round(float(nonflips["year_tvd"].min()), 4),
                                 round(float(nonflips["year_tvd"].max()), 4)])
    stats["counts"] = dict(
        by_domain=cells["domain"].value_counts().to_dict(),
        by_space=cells["space"].value_counts().to_dict(),
        by_species=cells["species"].value_counts().to_dict(),
        by_version=cells["version"].value_counts().to_dict(),
        by_lineage=cells["lineage_class"].value_counts().to_dict(),
        by_driver=cells["delta_driver"].value_counts().to_dict())
    stats["caveats"] = [
        "descriptive only: 6 flips in 49 cells, so every flip-side proportion has a "
        "wide Wilson interval (6/49 = 12.2%, 95% CI 5.7-24.2%)",
        "the 0.60 presence/embedding cuts and the bucket edges are post-hoc display "
        "choices, not pre-registered thresholds and not criteria",
        "no multiplicity correction and no new inferential test; rank correlations "
        "are reported with bootstrap intervals only",
        "all 49 gate cells carry three models (v1 arms: v1 canonical win4070; v2 arms: "
        "canonical v2 replay of 2026-11-05, whose two secondary models yield 0 "
        "credible flips on the 14 extension arms); no cell was re-fitted",
        "the cell universe is the frozen v2 dose-response table; cells whose status is "
        "not OK or whose n_vec_cell is 1 are outside this portrait by construction",
        "lineage composition is parsed from AMRFinder allele_name for bla cells only "
        "and is a call-count share, not a genome-weighted or fitness-weighted share",
    ]
    return stats


# ---------------------------------------------------------------------------
# Writing
# ---------------------------------------------------------------------------

def write_sha(path: Path) -> Path:
    side = path.with_suffix(path.suffix + ".sha256")
    side.write_text(f"{sha256_file(path)}  {path.name}\n")
    return side


def make_figure(cells: pd.DataFrame, buckets: pd.DataFrame, path: Path) -> bool:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return False
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.4))
    ax = axes[0]
    markers = {"credible_flip": ("*", 190, True), "nominal_only": ("o", 70, True),
               "positive_direction": ("^", 46, True),
               "no_positive_gap": ("x", 30, False)}
    colors = {"bla": "tab:red", "nonbla": "tab:blue"}
    for status, (mark, size, filled) in markers.items():
        for domain in ("bla", "nonbla"):
            sel = cells[(cells["flip_status"] == status) & (cells["domain"] == domain)]
            if sel.empty:
                continue
            ax.scatter(sel["auroc_presence"], sel["auroc_embedding"], marker=mark,
                       s=size, c=colors[domain], alpha=0.85,
                       edgecolor=("k" if filled else None),
                       linewidth=(0.5 if filled else 0),
                       label=status + " / " + domain)
    lim = [0, 1.02]
    ax.plot(lim, lim, ls=":", c="k", lw=1)
    ax.axhline(0.5, ls="--", c="grey", lw=0.8)
    ax.axvline(0.5, ls="--", c="grey", lw=0.8)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("presence AUROC")
    ax.set_ylabel("embedding AUROC")
    ax.set_title(str(len(cells)) + " gate cells: two channels (diagonal = tie)")
    ax.legend(fontsize=5.6, loc="upper left")

    for ax, dim, title in ((axes[1], "presence_bucket", "by presence baseline"),
                           (axes[2], "n_test_bucket", "by test-cell size")):
        sub = buckets[buckets["dimension"] == dim]
        x = np.arange(len(sub))
        rate = sub["flip_rate"].to_numpy()
        lo = np.maximum(rate - sub["wilson_lo"].to_numpy(), 0)
        hi = np.maximum(sub["wilson_hi"].to_numpy() - rate, 0)
        ax.bar(x, rate, color="tab:purple", alpha=0.75)
        ax.errorbar(x, rate, yerr=[lo, hi], fmt="none", ecolor="k", capsize=3, lw=1)
        for i, (r, n) in enumerate(zip(sub["n_cells"], sub["n_credible_flips"])):
            ax.text(i, r + 0.012, f"{int(n)}/{int(r)}", ha="center", fontsize=7)
        ax.set_xticks(x)
        ax.set_xticklabels(sub["bucket"], rotation=20, fontsize=7)
        ax.set_ylim(0, max(0.45, float(sub["wilson_hi"].max()) + 0.05))
        ax.set_ylabel("credible flip rate (Wilson 95%)")
        ax.set_title(title + " (descriptive)")
    fig.subplots_adjust(left=0.05, right=0.99, top=0.90, bottom=0.22, wspace=0.28)
    fig.savefig(path, dpi=160)
    plt.close(fig)
    return True


def build_report(cells: pd.DataFrame, buckets: pd.DataFrame, stats: dict,
                 inputs: dict) -> str:
    flips = cells[cells["credible_flip"]]
    nonflips = cells[~cells["credible_flip"]]
    g = stats["gate"]
    lines = []
    lines.append("# 救援格画像：V≥2 阈上 49 格，谁翻谁不翻")
    lines.append("")
    lines.append("> **定位（descriptive）**：本报告是对既有 `results/rescue_law_generalization_v2/` "
                 "产物的逐格描述性汇总。不训练新模型、不改任何判据、不做新推断检验、"
                 "不设 gate；所有比例、分桶与秩相关均为描述性数字，小样本（6 个翻盘格）"
                 "不支撑任何确定性结论。")
    lines.append("")
    lines.append("## 1. 数据与口径")
    lines.append("")
    lines.append(f"- 单元格全集：`dose_response_cells.csv` 的 {g['n_ok_cells']} 个 OK 格；"
                 f"按机制闸门 `n_vec_cell ≥ 2` 取 **{g['n_gate_cells']} 格**"
                 f"（排除 {g['n_degenerate_excluded']} 个退化格）。")
    lines.append(f"- 其中可信翻盘 **{g['n_credible_flips']} 格，{g['credible_rate']:.1%}**"
                 f"（Wilson 95% CI {g['credible_wilson_95'][0]:.1%}–"
                 f"{g['credible_wilson_95'][1]:.1%}），与 v2 报告锚点一致。")
    lines.append("- 逐格标注：家族、种×药、presence/embedding AUROC、Δ 及 CI、`n_vec_cell`、"
                 "测试侧基因组数、era 窗与 year TVD、bla 侧谱系类（AMRFinder `allele_name` 解析）、"
                 "以及 rf/xgb 次模型读数（v1 臂来自 v1 canonical，v2 新臂来自 canonical v2 回放）。")
    lines.append("- 翻盘判据沿用冻结规则：`credible_flip = flip ∧ reportable ∧ ¬train_fragile`，"
                 "本脚本不重算、不重调。")
    lines.append("")
    lines.append("## 2. 画像主发现")
    lines.append("")
    fp = stats["profile_by_outcome"]["credible_flip"]
    np_ = stats["profile_by_outcome"]["no_credible_flip"]
    sep = stats["separation"]
    ladder = stats["outcome_ladder"]["counts"]
    n_low_pres = int((cells["auroc_presence"] < PRESENCE_CUT).sum())
    k_low_pres = int(cells.loc[cells["auroc_presence"] < PRESENCE_CUT,
                              "credible_flip"].sum())
    n_high_pres = len(cells) - n_low_pres
    n_bla = int((cells["domain"] == "bla").sum())
    n_nonbla = len(cells) - n_bla
    k_bla = int(cells.loc[cells["domain"] == "bla", "credible_flip"].sum())
    k_nonbla = int(cells.loc[cells["domain"] == "nonbla", "credible_flip"].sum())
    bla_flips = cells[(cells["domain"] == "bla") & cells["credible_flip"]]
    n_ecoli_flips = int((bla_flips["species"] == "Escherichia coli").sum())
    n_kp_bla = int(((cells["domain"] == "bla")
                    & (cells["species"] == "Klebsiella pneumoniae")).sum())
    pip = cells[cells["drug"] == "piperacillin/tazobactam"]
    pip_k = int(pip["credible_flip"].sum())
    other_drugs = sorted(bla_flips.loc[bla_flips["drug"] != "piperacillin/tazobactam",
                                       "drug"].unique()) + sorted(
        cells.loc[(cells["domain"] == "nonbla") & cells["credible_flip"], "drug"].unique())
    broad_flips = int((bla_flips["lineage_class"] == "broad_spectrum").sum())
    broad_shares = bla_flips.loc[bla_flips["lineage_class"] == "broad_spectrum",
                                 "lineage_broad_share"]
    n_positive = ladder["credible_flip"] + ladder["nominal_only"] + ladder["positive_direction"]
    n_ci_positive = ladder["credible_flip"] + ladder["nominal_only"]
    n_nominal = len(stats["outcome_ladder"]["nominal_only_excluded_by"])
    n_tf = int(sum(1 for x in stats["outcome_ladder"]["nominal_only_excluded_by"]
                   if x["train_fragile"]))
    n_nr = n_nominal - n_tf
    lines.append(
        f"1. **翻盘格的 presence 基线系统地更低**：{len(flips)} 个翻盘格 presence AUROC "
        f"中位 {fp['auroc_presence']['median']:.3f}"
        f"（范围 {fp['auroc_presence']['min']:.3f}–{fp['auroc_presence']['max']:.3f}），"
        f"{len(nonflips)} 个不翻格中位 {np_['auroc_presence']['median']:.3f}"
        f"（范围 {np_['auroc_presence']['min']:.3f}–{np_['auroc_presence']['max']:.3f}）。"
        f"**{len(flips)}/{len(flips)} 翻盘格的 presence 都不超过 "
        f"{sep['max_presence_among_flips']:.3f}（翻盘侧最大值）**，"
        f"presence ≥ {PRESENCE_CUT:.2f} 的 {n_high_pres} 格中翻盘数为 0。")
    lines.append(
        f"2. **但 presence 低远不充分**：presence < {PRESENCE_CUT:.2f} 的 {n_low_pres} 格中"
        f"仍只有 {k_low_pres} 格翻（{k_low_pres / n_low_pres:.1%}），另 "
        f"{n_low_pres - k_low_pres} 格同样 presence 低却不翻。presence 低是翻盘格的"
        f"共性，不是区分它们的充分条件。")
    lines.append(
        f"3. **嵌入侧不是越高越好、也非普遍强**：翻盘格 embedding AUROC 中位 "
        f"{fp['auroc_embedding']['median']:.3f}（{fp['auroc_embedding']['min']:.3f}–"
        f"{fp['auroc_embedding']['max']:.3f}），其中 1 格仅 {fp['auroc_embedding']['min']:.3f}；"
        f"不翻格 embedding 最高 {sep['max_embedding_among_nonflips']:.3f}。因此区分翻/不翻的"
        f"不是任一通道的绝对水平，而是**两通道的相对排序**（Δ = embedding − presence）。")
    lines.append(
        f"4. **翻盘集中但不由单一药物/家族决定**：非 bla 仅 {k_nonbla}/{n_nonbla} 格翻，"
        f"bla {k_bla}/{n_bla} 格翻；{n_ecoli_flips} 个 bla 翻盘全部落在 E. coli，"
        f"K. pneumoniae 的 bla 格（{n_kp_bla} 个）0 翻。药物侧 pip-tazo "
        f"{len(pip)} 格中 {pip_k} 翻（唯一 >1 翻的药物），"
        f"其余翻盘分散在 {' / '.join(sorted(set(other_drugs)))} 各 1 格。")
    lines.append(
        f"5. **谱系构成给出一个弱信号**：bla 侧 {k_bla} 个翻盘格中 {broad_flips} 个的测试侧"
        f"等位以 broad-spectrum（SHV-1/TEM-1 型近 WT）为主"
        f"（share {broad_shares.min():.2f}–{broad_shares.max():.2f}），其余是纯 ESBL "
        f"CTX-M 臂。即翻盘更像发生在“家族已留出、但测试侧等位接近 WT”的格——与 B4b.2 "
        f"“近 WT 但功能已变”的谱系观察同向，但 K. pneumoniae 的 SHV broad 格并不翻，"
        f"故谱系单独不区分。")
    lines.append(
        f"6. **可辨识性（样本量）是第二道闸**：Δ>0 有 {n_positive}/{len(cells)} 格，"
        f"CI 过零只剩 {n_ci_positive}/{len(cells)}，"
        f"再过冻结的 reportable/train_fragile 规则剩 {ladder['credible_flip']}/{len(cells)}。"
        f"翻盘格测试侧中位 n={fp['n_test']['median']:.0f}，不翻格 "
        f"{np_['n_test']['median']:.0f}；{n_nominal} 个 CI 过零但未计入可信翻盘的格中 "
        f"{n_tf} 个 train_fragile、{n_nr} 个 not_reportable。")
    lines.append(
        f"7. **`n_vec_cell` 在阈上不区分翻/不翻**：翻盘格中位 {fp['n_vec_cell']['median']:.1f}"
        f"（范围 {fp['n_vec_cell']['min']:.0f}–{fp['n_vec_cell']['max']:.0f}），"
        f"不翻格中位 {np_['n_vec_cell']['median']:.1f}"
        f"（{np_['n_vec_cell']['min']:.0f}–{np_['n_vec_cell']['max']:.0f}）；"
        f"与 v2 的 ρ≈0.02 一致，画像不再重复该结论。")
    lines.append("")
    lines.append(f"## 3. {len(flips)} 个翻盘格逐格")
    lines.append("")
    lines.append("(descriptive；`Δ` 与 CI 为 logreg 主模型)")
    rows = []
    for _i, r in flips.iterrows():
        rows.append([
            str(r["holdout_family"]), str(r["lineage_class"]),
            str(r["species"]), str(r["drug"]), int(r["n_vec_cell"]), int(r["n_test"]),
            _fmt(r["auroc_presence"], 3), _fmt(r["auroc_embedding"], 3),
            _fmt(r["delta_auroc"], 3),
            f"[{_fmt(r['delta_ci_lo'], 3)}, {_fmt(r['delta_ci_hi'], 3)}]",
            str(r["delta_driver"]), int(r["n_models_flip"]),
            f"{int(r['era_test_year_min'])}–{int(r['era_test_year_max'])}"])
    lines.append(md_table(["家族", "谱系", "种", "药", "V", "n_test", "presence",
                           "embedding", "Δ", "ΔCI", "驱动", "翻盘模型数", "era 窗"], rows))
    lines.append("")
    lines.append("### 3.1 两通道分解：Δ 是 presence 塌方还是嵌入抬升？")
    lines.append("")
    lines.append("恒等式 `Δ = (embedding − 0.5) + (0.5 − presence)`。两项谁大记为驱动侧"
                 "（descriptive，不是因果归因）。")
    lines.append("")
    rows = []
    for p in stats["flip_decomposition"]["per_flip"]:
        rows.append([p["holdout_family"], p["drug"], f"{p['auroc_presence']:.3f}",
                     f"{p['auroc_embedding']:.3f}", f"{p['presence_shortfall']:+.3f}",
                     f"{p['embedding_excess']:+.3f}", p["driver"]])
    lines.append(md_table(["家族", "药", "presence", "embedding", "presence 短板",
                           "embedding 超出", "驱动"], rows))
    agg = stats["flip_decomposition"]["aggregate"]
    lines.append("")
    lines.append(f"- {len(flips)} 个翻盘格平均：presence 短板 "
                 f"**{agg['mean_presence_shortfall']:+.3f}**、"
                 f"embedding 超出 **{agg['mean_embedding_excess']:+.3f}**"
                 f"（中位 {agg['median_presence_shortfall']:+.3f} / "
                 f"{agg['median_embedding_excess']:+.3f}）；"
                 f"**{agg['drivers'].get('presence_led', 0)}/{len(flips)} 为 presence 主导**，"
                 f"{agg['drivers'].get('embedding_led', 0)}/{len(flips)} 为 embedding 主导。"
                 f"均值受单个 presence 大塌方格（pip-tazo/CTX-M，短板 +0.413）拉动，"
                 f"故均值上 embedding 项更大而逐格计数上 presence 主导更多。")
    lines.append("- SHV × E. coli 的 cefotaxime/ceftazidime 两格是 embedding 主导：presence 本身"
                 "接近随机（0.554/0.595），是嵌入通道把 AUROC 抬到 0.83/0.92。其余 4 格"
                 "主要是 presence 塌方（presence 0.087–0.438）。")
    lines.append("")
    lines.append("## 4. 阈上 49 格的分层（descriptive；翻盘格也在分层内）")
    lines.append("")
    lines.append("### 4.1 按 presence 基线强度")
    sub = buckets[buckets["dimension"] == "presence_bucket"]
    rows = [[r["bucket"], int(r["n_cells"]), int(r["n_delta_positive"]),
             int(r["n_ci_positive"]), int(r["n_credible_flips"]),
             f"{r['flip_rate']:.1%}",
             f"{r['wilson_lo']:.1%}–{r['wilson_hi']:.1%}",
             _fmt(r["median_embedding_auroc"], 3)] for _i, r in sub.iterrows()]
    lines.append(md_table(["presence 桶", "格数", "Δ>0", "CI>0", "可信翻", "翻盘率",
                           "Wilson 95%", "embedding 中位"], rows))
    lines.append("")
    lines.append("### 4.2 按域 / 药物类别 / 家族")
    for dim, title in (("domain", "域"), ("drug_class", "药物类别"),
                       ("holdout_family", "家族")):
        sub = buckets[buckets["dimension"] == dim].sort_values(
            ["n_credible_flips", "n_cells"], ascending=[False, False])
        rows = [[r["bucket"], int(r["n_cells"]), int(r["n_credible_flips"]),
                 f"{r['flip_rate']:.1%}", _fmt(r["median_presence_auroc"], 3),
                 _fmt(r["median_delta"], 3)] for _i, r in sub.iterrows()]
        lines.append(f"**{title}**")
        lines.append("")
        lines.append(md_table([title, "格数", "可信翻", "翻盘率", "presence 中位",
                               "Δ 中位"], rows))
        lines.append("")
    lines.append("### 4.3 按多样性与样本量")
    for dim, title in (("n_vec_bucket", "n_vec_cell 桶"), ("n_test_bucket", "n_test 桶")):
        sub = buckets[buckets["dimension"] == dim]
        rows = [[r["bucket"], int(r["n_cells"]), int(r["n_credible_flips"]),
                 f"{r['flip_rate']:.1%}", _fmt(r["median_presence_auroc"], 3),
                 _fmt(r["median_delta"], 3)] for _i, r in sub.iterrows()]
        lines.append(f"**{title}**")
        lines.append("")
        lines.append(md_table([title, "格数", "可信翻", "翻盘率", "presence 中位",
                               "Δ 中位"], rows))
        lines.append("")
    lines.append("### 4.4 presence × embedding 四象限")
    lines.append("")
    two = stats["two_by_two"]
    rows = [[k, v["n_cells"], v["n_credible_flips"],
             "NA" if v["flip_rate"] is None else f"{v['flip_rate']:.1%}"]
            for k, v in two["cells"].items()]
    lines.append(md_table(["象限", "格数", "可信翻", "翻盘率"], rows))
    lines.append("")
    lines.append(f"切点 presence {two['presence_cut']} / embedding {two['embedding_cut']} "
                 "是事后显示用整数（descriptive），不是预注册阈值。")
    lines.append("")
    lines.append("## 5. 秩相关（descriptive，B=2000 bootstrap 区间，不作检验）")
    lines.append("")
    rows = []
    for r in stats["rank_correlations"]:
        rows.append([r["x"], r["y"], _fmt(r.get("rho"), 3),
                     f"[{_fmt(r.get('ci_lo'), 3)}, {_fmt(r.get('ci_hi'), 3)}]",
                     r.get("n", "")])
    lines.append(md_table(["x", "y", "ρ", "95% 区间", "n"], rows))
    lines.append("")
    lines.append("注：`presence ↔ Δ` 的负相关部分由恒等式 `Δ = embedding − presence` 带来，"
                 "信息量有限；更可读的是 `presence ↔ embedding`（≈0）与 "
                 "`embedding ↔ Δ`（正）：presence 高时 Δ 被压成负，embedding 越能排序 Δ 越大。")
    lines.append("")
    mr = stats["model_robustness"]
    lines.append(f"## 6. 模型稳健性（{mr['n_cells_three_models']}/{len(cells)} 格三模型俱全）")
    lines.append("")
    lines.append(f"- 三模型格 {mr['n_cells_three_models']} 个，logreg-only 格 "
                 f"{mr['n_cells_logreg_only']} 个。v1 臂的 rf/xgb 取自 v1 canonical "
                 f"win4070 表；v2 新臂取自 2026-11-05 的 "
                 f"`rescue_law_generalization_v2_canonical` 回放（该回放的两门均 PASS，"
                 f"14 个 v2 新臂 rf/xgb 全为 not_replicated）。")
    lines.append(f"- 可信翻盘数：logreg {mr['flips_by_model']['logreg']} / "
                 f"rf {mr['flips_by_model']['rf']} / xgb {mr['flips_by_model']['xgb']}；"
                 f"三模型同时翻的格 **{len(mr['all_three_model_flips'])}** 个"
                 f"（{', '.join(mr['all_three_model_flips']) or '无'}）。")
    lines.append(f"- logreg 独有翻盘：{', '.join(mr['logreg_only_flips']) or '无'}——唯一非 bla "
                 f"救援（tobramycin/aac(3)-IIe）在此列，与 v2 报告“换模型后非 bla 可信翻盘"
                 f"可能为 0”一致。")
    sec = mr["secondary_only_flips"]
    lines.append(f"- 次模型独有翻盘（logreg 不翻）："
                 f"{', '.join(s['cell_id'] + ' (' + s['model'] + ')' for s in sec) or '无'}。")
    lines.append("")
    lines.append("## 7. 定律精细化（供讨论章）")
    lines.append("")
    lines.append("v2 已确立：`V ≥ 2` 是机制级必要、阈上可信翻盘率 12.2% 的低平台、阈值区间 (1,2]。"
                 "本画像给出阈上“兑现 vs 不兑现”的描述性分层，可写成三联（**全部为事后描述，"
                 f"{len(flips)} 个正例，不得当预注册条件**）：")
    lines.append("")
    lines.append("1. **机制闸**：`V ≥ 2`（已有确定性证明，本画像只作为入选条件）。")
    lines.append(f"2. **presence 侧闸**：本样本 {len(flips)}/{len(flips)} 翻盘格的 presence AUROC "
                 f"≤ {sep['max_presence_among_flips']:.2f}；presence ≥ "
                 f"{PRESENCE_CUT:.2f} 的 {n_high_pres} 格 0 翻。"
                 f"presence 不塌方时，嵌入再强也只能把 Δ 推到 0 附近，凑不出 CI_lo>0。"
                 f"但该闸远不充分（同层 {n_low_pres - k_low_pres}/{n_low_pres} 不翻）。")
    lines.append(f"3. **可辨识性闸**：Δ>0 的 {n_positive} 格中仅 {n_ci_positive} 格 CI 过零、"
                 f"{ladder['credible_flip']} 格过 reportable/train_fragile；翻盘格集中在"
                 f"测试侧较大的格（中位 n_test {fp['n_test']['median']:.0f} vs "
                 f"{np_['n_test']['median']:.0f}）。"
                 "因此“翻不翻”同时取决于效应与样本量，而不是第三个生物学变量。")
    lines.append("")
    n_straddle = n_positive - n_ci_positive
    lines.append("换言之，**阈上平台不是“随机 12%”**：不翻格里有相当一部分是"
                 f"“presence 基线仍然太强”（{n_high_pres} 格 presence ≥ {PRESENCE_CUT:.2f}，"
                 f"0 翻）或“方向对但 CI 未过零”（{n_straddle} 格 Δ>0 但 CI 含 0）。"
                 "真正与翻盘格最接近的对照是 presence 低、Δ>0 但样本不足的格。")
    lines.append("")
    lines.append("与既有观察的接口：")
    lines.append("- pip-tazo 是本画像唯一 >1 翻的药物（2/4），其 CTX-M 格 presence 仅 0.087、"
                 "Δ=0.544，是“presence 塌方型”救援的极端样本。注意这与 A4.1 路由表里的"
                 "“pip-tazo/logreg 0.724 未回升”不是同一指标（那是路由臂 AUROC），不可直接对照。")
    lines.append("- 唯一非 bla 翻盘（tobramycin/aac(3)-IIe）是 presence 主导、embedding 仅 0.506、"
                 "n_vec=2 的最小格，且为 logreg 独有——它是“闸门刚打开”的边界样本，"
                 "不宜当作非 bla 域可复制的证据。")
    lines.append("- bla 侧 K. pneumoniae 0 翻、E. coli 5 翻：与“种内 presence 词表强度/共携带”"
                 "有关，但本画像无因果分解，仅作描述。")
    lines.append("")
    lines.append("## 8. 限制")
    lines.append("")
    for c in stats["caveats"]:
        lines.append("- " + c)
    lines.append("- 逐格谱系类来自 AMRFinder 注释字符串的粗分类，`other/unclassified` 未单列"
                 "（见 `lineage_other_share`）；非 bla 格无 bla 谱系概念。")
    lines.append("- era 窗为臂级（不是格级独立匹配）；year TVD 由冻结 split 表按同一 TVD 定义重算，"
                 "并与已发布 era 质量表逐臂核对一致。")
    lines.append("")
    lines.append("## 9. 产物")
    lines.append("")
    lines.append("| 文件 | 内容 |")
    lines.append("|---|---|")
    lines.append("| `cells_annotated.csv` | 49 个阈上格全列标注（outcome、两通道、家族、"
                 "谱系、era、样本量、次模型） |")
    lines.append("| `bucket_stats.csv` | 13 个分区的翻盘率/威尔逊区间/中位数（descriptive） |")
    lines.append("| `portrait_stats.json` | 全部分布、阶梯、四象限、秩相关、分解、稳健性 |")
    lines.append("| `fig_rescue_cell_portrait.png` | 两通道散点 + presence/样本量分桶翻盘率 |")
    lines.append("| `provenance.json` | 输入/输出 sha256、锚点核对、运行参数 |")
    lines.append("")
    lines.append("每个产物均带 `.sha256` sidecar；本脚本不写任何既有 results 目录。")
    lines.append("")
    lines.append("---")
    lines.append("")
    lines.append(f"生成：`experiments/rescue_cell_portrait.py`，"
                 f"{datetime.now(timezone.utc).isoformat(timespec='seconds')}；"
                 f"输入 dose 表 sha256 `{inputs['dose_sha'][:16]}…`。")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="descriptive portrait of the 49 above-gate rescue cells")
    ap.add_argument("--dose-cells", type=Path, default=DOSE_CELLS)
    ap.add_argument("--canon-repl", type=Path, default=CANON_REPL)
    ap.add_argument("--v2-repl", type=Path, default=V2_REPL)
    ap.add_argument("--v2-canonical-repl", type=Path, default=V2_CANONICAL_REPL)
    ap.add_argument("--v1-era", type=Path, default=V1_ERA)
    ap.add_argument("--v2-era", type=Path, default=V2_ERA)
    ap.add_argument("--multi-era", type=Path, default=MULTI_ERA)
    ap.add_argument("--v1-splits", type=Path, default=V1_SPLITS)
    ap.add_argument("--v2-splits", type=Path, default=V2_SPLITS)
    ap.add_argument("--bla-labels", type=Path, default=BLA_LABELS)
    ap.add_argument("--bla-inventory", type=Path, default=BLA_INVENTORY)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--self-check", action="store_true",
                    help="pure-logic checks on synthetic data; reads no artifact")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()
    if args.out_dir.resolve() != OUT_DIR.resolve():
        die("refusing to write outside results/rescue_cell_portrait: " + str(args.out_dir))
    for p in (args.dose_cells, args.canon_repl, args.v2_repl, args.v2_canonical_repl,
              args.v1_era, args.v2_era, args.multi_era, args.bla_labels,
              args.bla_inventory, LINEAGE_PARSER):
        if not Path(p).is_file():
            die("missing input: " + str(p))

    cells = annotate_cells(args)
    stats = build_stats(cells, seed=args.seed)

    dimensions = [
        ("domain", "domain", ["bla", "nonbla"]),
        ("space", "space", ["bla", "sul_dfr", "amg", "fq"]),
        ("holdout_family", "holdout_family", None),
        ("lineage_class", "lineage_class", ["ESBL", "broad_spectrum", "mixed",
                                            "n_a_nonbla"]),
        ("drug_class", "drug_class", None),
        ("drug", "drug", None),
        ("presence_bucket", "presence_bucket",
         [b[2] for b in PRESENCE_BINS]),
        ("n_vec_bucket", "n_vec_bucket", [b[2] for b in NVEC_BINS]),
        ("n_test_bucket", "n_test_bucket", [b[2] for b in NTEST_BINS]),
        ("version", "version", ["v1-cited", "v1", "v2"]),
        ("models_tested", "models_tested", ["logreg", "logreg+rf+xgb"]),
        ("outcome_ladder", "flip_status",
         ["credible_flip", "nominal_only", "positive_direction", "no_positive_gap"]),
    ]
    tabs = [bucket_table(cells, dim, col, order) for dim, col, order in dimensions]
    cells_tmp = cells.copy()
    cells_tmp["presence_x_embedding"] = np.where(
        cells_tmp["auroc_presence"] < PRESENCE_CUT,
        np.where(cells_tmp["auroc_embedding"] >= EMBEDDING_CUT,
                 "pres<0.60 & emb>=0.60", "pres<0.60 & emb<0.60"),
        np.where(cells_tmp["auroc_embedding"] >= EMBEDDING_CUT,
                 "pres>=0.60 & emb>=0.60", "pres>=0.60 & emb<0.60"))
    tabs.append(bucket_table(cells_tmp, "presence_x_embedding", "presence_x_embedding",
                             ["pres<0.60 & emb>=0.60", "pres<0.60 & emb<0.60",
                              "pres>=0.60 & emb>=0.60", "pres>=0.60 & emb<0.60"]))
    buckets = pd.concat(tabs, ignore_index=True)

    # The bucket table is a descriptive product; every partition must cover the
    # 49 gate cells exactly once (bucket_table already enforces this per block).
    for dim in buckets["dimension"].unique():
        if int(buckets.loc[buckets["dimension"] == dim, "n_cells"].sum()) != len(cells):
            die("dimension " + dim + " does not partition the gate cells")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    cells.drop(columns=["descriptive"]).round({
        "auroc_presence": 6, "auroc_embedding": 6, "delta_auroc": 6,
        "delta_ci_lo": 6, "delta_ci_hi": 6, "auroc_embedding_logreg": 6,
        "delta_auroc_logreg": 6, "delta_ci_lo_logreg": 6,
        "auroc_embedding_rf": 6, "delta_auroc_rf": 6, "delta_ci_lo_rf": 6,
        "auroc_embedding_xgb": 6, "delta_auroc_xgb": 6, "delta_ci_lo_xgb": 6,
        "presence_shortfall": 6, "embedding_excess": 6, "frac_S": 6,
        "lineage_esbl_share": 6, "lineage_broad_share": 6,
        "lineage_irt_share": 6, "lineage_other_share": 6,
        "year_tvd": 6}).to_csv(OUT_CELLS, index=False)
    buckets.to_csv(OUT_BUCKETS, index=False)
    figure_made = make_figure(cells, buckets, OUT_FIG)

    dose_sha = sha256_file(args.dose_cells)
    stats["meta"] = dict(
        generated_at=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        generated_by="experiments/rescue_cell_portrait.py",
        produced_on="m4air (local)",
        figure_written=bool(figure_made),
        inputs={str(p.resolve().relative_to(REPO)): sha256_file(Path(p)) for p in (
            args.dose_cells, args.canon_repl, args.v2_repl, args.v2_canonical_repl,
            args.v1_era, args.v2_era, args.multi_era, args.bla_labels,
            args.bla_inventory, LINEAGE_PARSER)})
    OUT_STATS.write_text(json.dumps(stats, indent=2, ensure_ascii=False) + "\n")

    inputs_view = dict(dose_sha=dose_sha)
    OUT_REPORT.write_text(build_report(cells, buckets, stats, inputs_view),
                          encoding="utf-8")

    products = [OUT_CELLS, OUT_BUCKETS, OUT_STATS, OUT_REPORT]
    if figure_made:
        products.append(OUT_FIG)
    payload = dict(
        generated_by="experiments/rescue_cell_portrait.py",
        generated_at=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        script_sha256=sha256_file(Path(__file__)),
        interpretation="descriptive; no gate, no new inferential test",
        anchors=dict(ok_cells=ANCHOR_OK_CELLS, gate_cells=ANCHOR_GATE_CELLS,
                     credible_flips=ANCHOR_CREDIBLE_FLIPS,
                     checked=True, n_gate_cells_written=int(len(cells)),
                     n_credible_flips_written=int(cells["credible_flip"].sum())),
        inputs=stats["meta"]["inputs"],
        outputs={p.name: sha256_file(p) for p in products},
        partitions={d: int(buckets.loc[buckets["dimension"] == d, "n_cells"].sum())
                    for d in buckets["dimension"].unique()},
        caveats=stats["caveats"],
        red_lines=dict(existing_products="read-only",
                       writes=str(args.out_dir),
                       git_commit_push="not performed",
                       experiments_log_md="one inserted entry, descriptive"))
    OUT_PROV.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n")
    for p in products + [OUT_PROV]:
        write_sha(p)
    print("[portrait] gate cells=" + str(len(cells)) + " credible flips="
          + str(int(cells["credible_flip"].sum())) + " -> " + str(args.out_dir))
    for p in products + [OUT_PROV]:
        print("  " + p.name + "  " + sha256_file(p)[:16] + "…")
    return 0


# ---------------------------------------------------------------------------
# Self-check
# ---------------------------------------------------------------------------

def self_check() -> int:
    import tempfile

    lo, hi = wilson_ci(6, 49)
    assert 0.056 < lo < 0.058 and 0.242 < hi < 0.243, (lo, hi)
    assert wilson_ci(0, 21)[0] == 0.0
    assert bucket_of(0.0, PRESENCE_BINS) == "<0.40"
    assert bucket_of(0.4, PRESENCE_BINS) == "0.40-0.60"
    assert bucket_of(0.6, PRESENCE_BINS) == "0.60-0.80"
    assert bucket_of(0.8, PRESENCE_BINS) == ">=0.80"
    assert bucket_of(2, NVEC_BINS) == "2"
    assert bucket_of(48, NVEC_BINS) == "20+"
    assert bucket_of(1980, NTEST_BINS) == ">=1000"
    try:
        bucket_of(1.5, PRESENCE_BINS)
    except SystemExit:
        pass
    else:
        raise AssertionError("bucket_of accepted a value outside the bins")

    assert flip_status(True, 0.02, 0.1) == "credible_flip"
    assert flip_status(False, 0.02, 0.1) == "nominal_only"
    assert flip_status(False, -0.1, 0.1) == "positive_direction"
    assert flip_status(False, -0.1, -0.1) == "no_positive_gap"
    d = decompose_delta(0.3, 0.6)
    assert abs(d["presence_shortfall"] - 0.2) < 1e-12
    assert abs(d["embedding_excess"] - 0.1) < 1e-12
    assert abs(d["delta_rebuilt"] - 0.3) < 1e-12
    assert d["driver"] == "presence_led"
    assert decompose_delta(0.55, 0.95)["driver"] == "embedding_led"
    assert dominant_lineage({"ESBL": 7, "broad_spectrum": 3}) == "ESBL"
    assert dominant_lineage({"ESBL": 4, "broad_spectrum": 5}) == "broad_spectrum"
    assert dominant_lineage({"ESBL": 3, "broad_spectrum": 4, "IRT": 2}) == "mixed"
    assert dominant_lineage({"broad_spectrum": 9, "other": 1}) == "broad_spectrum"
    assert dominant_lineage({}) == "unclassified"

    assert abs(tvd_years([2000, 2000, 2001], [2000, 2000, 2001])) < 1e-12
    assert abs(tvd_years([2000, 2000], [2001, 2001]) - 1.0) < 1e-12

    rng = np.random.default_rng(42)
    r = spearman_descriptive([1, 2, 3, 4, 5], [2, 4, 6, 8, 10], rng)
    assert r["rho"] == 1.0 and r["n"] == 5
    r_ties = spearman_descriptive([1, 1, 2, 2, 3], [1, 2, 3, 4, 5], rng)
    assert r_ties["rho"] is not None and -1 <= r_ties["rho"] <= 1
    assert spearman_descriptive([1, 2, 3], [1, 2, 3], rng)["rho"] is None

    synth = pd.DataFrame({
        "cell_id": ["a", "b", "c", "d", "e", "f"],
        "domain": ["bla"] * 3 + ["nonbla"] * 3,
        "presence_bucket": ["<0.40", "<0.40", "0.40-0.60",
                            "0.40-0.60", "0.60-0.80", ">=0.80"],
        "auroc_presence": [0.2, 0.3, 0.5, 0.55, 0.7, 0.9],
        "auroc_embedding": [0.7, 0.5, 0.55, 0.52, 0.5, 0.4],
        "delta_auroc": [0.5, 0.2, 0.05, -0.03, -0.2, -0.5],
        "delta_ci_lo": [0.1, 0.01, -0.05, -0.2, -0.4, -0.7],
        "credible_flip": [True, False, False, False, False, False],
        "n_vec_cell": [2, 3, 4, 5, 6, 7],
        "n_test": [100, 60, 30, 20, 15, 10],
    })
    tbl = bucket_table(synth, "domain", "domain", ["bla", "nonbla"])
    assert int(tbl["n_cells"].sum()) == 6
    assert int(tbl.loc[tbl["bucket"] == "bla", "n_credible_flips"].iloc[0]) == 1
    bad = synth.copy()
    bad.loc[0, "presence_bucket"] = np.nan
    try:
        bucket_table(bad, "presence_bucket", "presence_bucket")
    except SystemExit:
        pass
    else:
        raise AssertionError("bucket_table accepted a non-partitioning column")

    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "x.csv"
        out.write_text("a\n1\n")
        side = write_sha(out)
        assert side.is_file() and side.read_text().endswith("  x.csv\n")
    print("SELF-CHECK OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())