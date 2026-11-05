#!/usr/bin/env python3
"""Knee x V>=2 cross-check: are the C-line knee cells the B-line rescue flips?

Two independent lines already exist in ``results/`` and have never been put on
the same page:

  C (deployment replay view)  ``results/risk_coverage/`` -- an operating-point
      menu over 18 routable model-cells of the early_warning replay; the
      recommended conservative knee is rank 7 (7/18 cells, 45.7% of labelled
      rows, 7/7 cells CI-positive, 0 regressions, median delta +0.270).
  B (portrait view)           ``results/rescue_cell_portrait/`` -- 49 gate
      cells (n_vec_cell >= 2) of the v2 dose-response table, of which 6 are
      credible flips; all 6 sit at presence <= 0.595 and the flip-side median
      embedding AUROC is 0.589.

The standing hypothesis is that the two lines point at the same cells: C's
knee set should be the B flip set, and the knee's ordering signal should be
B's "weak presence + large delta".  This script tests that by table lookup
only -- no model is run, no artifact is re-fit, no criterion is changed.

Units are *not* directly comparable, and that is the first result:

  C cell = (species, drug, model) with the family axis collapsed, on the
           early_warning time split (Escherichia coli, 392 test genomes).
  B cell = (family, species, drug) on the family_era_matched / amg / sul_dfr
           era-matched splits.  No model axis, but a family axis that C does
           not have.

So the comparison is done on the one shared projection -- (species, drug) --
and the family axis is reported as structurally unmatchable rather than
imputed.

Verdict rule (descriptive three-way split hard-coded here, *not* a
pre-registered criterion):

  linked        drug-level Jaccard >= 0.60 AND both B features transfer with a
                bootstrap CI excluding 0 in the hypothesised direction
  not linked    drug-level Jaccard <= 0.20 AND both transferred CIs contain 0
                with |rho| < 0.20
  partial       everything else

Products (all in ``results/knee_v2_crosscheck/``, each with a .sha256
sidecar): ``report.md``, ``cell_overlap.csv``, ``rank_correlation.csv``,
``knee_v2_crosscheck_stats.json`` (column dictionary + verdict),
``provenance.json`` (inputs/outputs sha256, run parameters).

CLI
    --self-check   pure-logic checks on synthetic cells, prints SELF-CHECK OK
    --dry-run      synthetic end-to-end run into a temp dir, reads no artifact
    --out DIR      output dir; refused unless it is the default or a temp dir
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
DEFAULT_OUT = "results/knee_v2_crosscheck"
ALLOWED_OUT = REPO / DEFAULT_OUT

OP_FILE = "results/risk_coverage/operating_points.csv"
REPLAY_FILE = "results/router_deployment/paired_delta_replay.csv"
PORTRAIT_FILE = "results/rescue_cell_portrait/cells_annotated.csv"

BOOT_N = 2000
BOOT_SEED = 42


# --------------------------------------------------------------------------
# io helpers
# --------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_sha_sidecar(path: Path) -> None:
    path.with_suffix(path.suffix + ".sha256").write_text(
        f"{sha256_file(path)}  {path.name}\n", encoding="utf-8"
    )


def write_json(path: Path, payload) -> None:
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def write_csv(path: Path, columns, rows) -> None:
    pd.DataFrame(rows, columns=columns).to_csv(path, index=False, encoding="utf-8")


def _guard_out_dir(out_dir: Path) -> Path:
    """Refuse any output directory that is neither the default nor a temp dir.

    Keeps the "zero overwrite of existing results" red line mechanical: the
    script can only ever write its own directory.
    """
    resolved = out_dir.resolve()
    tmp = Path(tempfile.gettempdir()).resolve()
    if resolved == ALLOWED_OUT.resolve() or tmp in resolved.parents or resolved == tmp:
        return resolved
    raise SystemExit(
        f"refusing --out {resolved}: only {ALLOWED_OUT.resolve()} or a temp dir is allowed"
    )


# --------------------------------------------------------------------------
# small statistics (stdlib/numpy only; deterministic given the seed)
# --------------------------------------------------------------------------
def rank_average(values) -> np.ndarray:
    v = np.asarray(values, dtype=float)
    order = np.argsort(v, kind="mergesort")
    ranks = np.empty(len(v), dtype=float)
    ranks[order] = np.arange(1, len(v) + 1, dtype=float)
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
            j += 1
        if j > i:
            ranks[order[i : j + 1]] = (i + j + 2) / 2.0
        i = j + 1
    return ranks


def spearman(x, y) -> float:
    rx = rank_average(x)
    ry = rank_average(y)
    rx = rx - rx.mean()
    ry = ry - ry.mean()
    den = float(np.sqrt(float((rx**2).sum()) * float((ry**2).sum())))
    return float((rx * ry).sum() / den) if den > 0 else float("nan")


def bootstrap_ci(x, y, n_boot=BOOT_N, seed=BOOT_SEED, alpha=0.05):
    """Percentile bootstrap over rows; degenerate resamples are dropped."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = len(x)
    if n < 3:
        return float("nan"), float("nan"), 0
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        xs, ys = x[idx], y[idx]
        if len(np.unique(xs)) < 2 or len(np.unique(ys)) < 2:
            continue
        vals.append(spearman(xs, ys))
    if not vals:
        return float("nan"), float("nan"), 0
    lo = float(np.percentile(vals, 100 * alpha / 2))
    hi = float(np.percentile(vals, 100 * (1 - alpha / 2)))
    return lo, hi, len(vals)


def jaccard(a, b) -> float:
    a, b = set(a), set(b)
    union = a | b
    return len(a & b) / len(union) if union else float("nan")


# --------------------------------------------------------------------------
# load
# --------------------------------------------------------------------------
def load_inputs(op_path: Path, replay_path: Path, portrait_path: Path):
    op = pd.read_csv(op_path)
    replay = pd.read_csv(replay_path)
    portrait = pd.read_csv(portrait_path)
    return op, replay, portrait


def knee_cells_from_op(op: pd.DataFrame) -> list[str]:
    knee = op[op["role"] == "knee"]
    if len(knee) != 1:
        raise SystemExit(f"expected exactly one knee row, got {len(knee)}")
    row = knee.iloc[0]
    cells = [c.strip() for c in str(row["cells_on"]).split(";") if c.strip()]
    if len(cells) != int(row["n_cells_on"]):
        raise SystemExit("knee cells_on does not match n_cells_on")
    return cells


def routable_cells(replay: pd.DataFrame) -> pd.DataFrame:
    out = replay[replay["status"].isin(["OK", "DEFAULT_NO_OOF"])].copy()
    out = out[out["delta_route_vs_presence_point"].notna()]
    out["cell"] = out["drug"].astype(str) + "|" + out["model"].astype(str)
    out["c_delta_route"] = out["delta_route_vs_presence_point"].astype(float)
    out["c_delta_embedding"] = out["delta_embedding_vs_presence_point"].astype(float)
    # rank over all routable cells; knee membership is applied separately
    out["knee_rank"] = out["c_delta_route"].rank(ascending=False, method="first").astype(int)
    return out


# --------------------------------------------------------------------------
# core tables
# --------------------------------------------------------------------------
def b_stratum(portrait: pd.DataFrame, species: str, drug: str) -> dict:
    g = portrait[(portrait["species"] == species) & (portrait["drug"] == drug)]
    if g.empty:
        return {}
    return {
        "b_families_n": int(len(g)),
        "b_flips_n": int(g["credible_flip"].sum()),
        "b_presence_min": float(g["auroc_presence"].min()),
        "b_presence_med": float(g["auroc_presence"].median()),
        "b_delta_min": float(g["delta_auroc"].min()),
        "b_delta_med": float(g["delta_auroc"].median()),
        "b_delta_max": float(g["delta_auroc"].max()),
        "b_pos_frac": float((g["delta_auroc"] > 0).mean()),
    }


EMPTY_STRATUM = {
    "b_families_n": np.nan,
    "b_flips_n": np.nan,
    "b_presence_min": np.nan,
    "b_presence_med": np.nan,
    "b_delta_min": np.nan,
    "b_delta_med": np.nan,
    "b_delta_max": np.nan,
    "b_pos_frac": np.nan,
}


def build_cell_overlap(cells: pd.DataFrame, portrait: pd.DataFrame, knee: set[str],
                       flips: pd.DataFrame, species_names: list[str]):
    rows = []
    # --- knee model-cells -------------------------------------------------
    cells = cells.copy()
    for _, r in cells.sort_values("knee_rank").iterrows():
        st = b_stratum(portrait, r["species"], r["drug"]) or dict(EMPTY_STRATUM)
        in_knee = r["cell"] in knee
        if in_knee:
            same = portrait[(portrait["species"] == r["species"])
                            & (portrait["drug"] == r["drug"])]
            if len(same) and int(same["credible_flip"].sum()) > 0:
                code = "same_drug_credible_flip"
                note = "knee cell's drug carries >=1 credible B flip in the same species"
            elif len(same):
                code = "same_drug_no_flip"
                note = "B has same-species cells for this drug, none credible"
            else:
                code = "drug_absent_in_b"
                note = "no same-species B cell for this drug"
            rows.append({
                "record_type": "knee_cell", "unit_id": r["cell"], "species": r["species"],
                "drug": r["drug"], "model": r["model"], "aggregation": "per_model_cell",
                "knee_rank": int(r["knee_rank"]), "in_knee": 1,
                "in_flip": int(code == "same_drug_credible_flip"),
                "c_status": r["status"], "c_n_test": int(r["n_test"]),
                "c_n_test_R": int(r["n_test_R"]), "c_n_test_S": int(r["n_test_S"]),
                "c_presence": float(r["auroc_presence"]),
                "c_embedding": float(r["auroc_embedding"]),
                "c_delta_embedding": float(r["c_delta_embedding"]),
                "c_delta_route": float(r["c_delta_route"]),
                **st, "b_family": np.nan, "b_n_vec_cell": np.nan, "b_n_test": np.nan,
                "b_n_test_R": np.nan, "b_n_test_S": np.nan, "b_presence": np.nan,
                "b_delta": np.nan, "b_delta_ci_lo": np.nan, "b_delta_ci_hi": np.nan,
                "knee_cells_same_drug": np.nan, "match_code": code, "note": note,
            })
    # --- B credible flip cells -------------------------------------------
    for _, r in flips.iterrows():
        same = cells[cells["drug"] == r["drug"]]
        same_knee = [c for c in same["cell"] if c in knee]
        if r["species"] not in species_names:
            code = "species_out_of_c_scope"
            note = "C replay has no cell for this species"
        elif same_knee:
            code = "drug_in_knee"
            note = ">=1 knee model-cell shares this drug"
        elif len(same):
            code = "drug_not_in_knee"
            note = "C has same-drug model-cells, none in the knee"
        else:
            code = "drug_absent_in_c"
            note = "C replay has no this-drug cell"
        cmed = same["c_delta_route"].median() if len(same) else np.nan
        cpres = same["auroc_presence"].median() if len(same) else np.nan
        rows.append({
            "record_type": "b_flip_cell", "unit_id": r["cell_id"], "species": r["species"],
            "drug": r["drug"], "model": np.nan, "aggregation": "per_family_cell",
            "knee_rank": np.nan, "in_knee": int(bool(same_knee)),
            "in_flip": 1, "c_status": np.nan, "c_n_test": np.nan, "c_n_test_R": np.nan,
            "c_n_test_S": np.nan, "c_presence": cpres, "c_embedding": np.nan,
            "c_delta_embedding": np.nan, "c_delta_route": cmed, **EMPTY_STRATUM,
            "b_family": r["holdout_family"], "b_n_vec_cell": int(r["n_vec_cell"]),
            "b_n_test": int(r["n_test"]), "b_n_test_R": int(r["n_test_R"]),
            "b_n_test_S": int(r["n_test_S"]), "b_presence": float(r["auroc_presence"]),
            "b_delta": float(r["delta_auroc"]), "b_delta_ci_lo": float(r["delta_ci_lo"]),
            "b_delta_ci_hi": float(r["delta_ci_hi"]),
            "knee_cells_same_drug": ";".join(same_knee) if same_knee else "",
            "match_code": code, "note": note,
        })
    # --- drug axis (restricted to the C drug universe = the projection) ---
    drugs = sorted(set(cells["drug"]))
    for drug in drugs:
        sub = cells[cells["drug"] == drug]
        st = b_stratum(portrait, species_names[0], drug) if species_names else {}
        if not sub.empty and not st:
            st = dict(EMPTY_STRATUM)
        in_k = int(drug in {c.split("|")[0] for c in knee})
        in_f = int(drug in set(flips["drug"]))
        code = "both" if in_k and in_f else (
            "knee_only" if in_k else ("flip_only" if in_f else "neither"))
        rows.append({
            "record_type": "drug_axis", "unit_id": drug, "species": species_names[0]
            if species_names else "",
            "drug": drug, "model": np.nan, "aggregation": "drug_median",
            "knee_rank": np.nan, "in_knee": in_k, "in_flip": in_f,
            "c_status": np.nan, "c_n_test": np.nan, "c_n_test_R": np.nan,
            "c_n_test_S": np.nan,
            "c_presence": float(sub["auroc_presence"].median()) if len(sub) else np.nan,
            "c_embedding": float(sub["auroc_embedding"].median()) if len(sub) else np.nan,
            "c_delta_embedding": float(sub["c_delta_embedding"].median()) if len(sub) else np.nan,
            "c_delta_route": float(sub["c_delta_route"].median()) if len(sub) else np.nan,
            **(st or dict(EMPTY_STRATUM)),
            "b_family": np.nan, "b_n_vec_cell": np.nan, "b_n_test": np.nan,
            "b_n_test_R": np.nan, "b_n_test_S": np.nan, "b_presence": np.nan,
            "b_delta": np.nan, "b_delta_ci_lo": np.nan, "b_delta_ci_hi": np.nan,
            "knee_cells_same_drug": ";".join(c for c in sub["cell"] if c in knee),
            "match_code": code,
            "note": "drug-level aggregate: C medians over models, B medians over families",
        })
    return rows


OVERLAP_COLUMNS = [
    "record_type", "unit_id", "species", "drug", "model", "aggregation", "knee_rank",
    "in_knee", "in_flip", "c_status", "c_n_test", "c_n_test_R", "c_n_test_S",
    "c_presence", "c_embedding", "c_delta_embedding", "c_delta_route",
    "b_families_n", "b_flips_n", "b_presence_min", "b_presence_med",
    "b_delta_min", "b_delta_med", "b_delta_max", "b_pos_frac",
    "b_family", "b_n_vec_cell", "b_n_test", "b_n_test_R", "b_n_test_S",
    "b_presence", "b_delta", "b_delta_ci_lo", "b_delta_ci_hi",
    "knee_cells_same_drug", "match_code", "note",
]


def merge_b_features(cells: pd.DataFrame, portrait: pd.DataFrame) -> pd.DataFrame:
    out = cells.copy()
    feats = []
    for _, r in out.iterrows():
        st = b_stratum(portrait, r["species"], r["drug"]) or dict(EMPTY_STRATUM)
        feats.append(st)
    feat_df = pd.DataFrame(feats, index=out.index)
    for col in feat_df.columns:
        out[col] = feat_df[col]
    return out


def drug_aggregate(cells: pd.DataFrame) -> pd.DataFrame:
    agg = cells.groupby("drug").agg(
        c_delta_route_med=("c_delta_route", "median"),
        c_presence_med=("auroc_presence", "median"),
        c_delta_embedding_med=("c_delta_embedding", "median"),
        c_pos_frac=("c_delta_embedding", lambda s: float((s > 0).mean())),
        c_n_models=("model", "size"),
    )
    feat = pd.DataFrame([
        b_stratum(cells.attrs["portrait"], cells.attrs["species"][0], drug) or dict(EMPTY_STRATUM)
        for drug in agg.index
    ], index=agg.index)
    return agg.join(feat)


CORR_COLUMNS = [
    "scope", "x", "y", "n", "n_distinct_x", "n_distinct_y", "rho", "ci_lo", "ci_hi",
    "n_boot", "hypothesis_direction", "consistent", "reads_as",
]


def _corr_row(scope, x_name, y_name, x, y, direction, reads_as):
    rho = spearman(x, y)
    lo, hi, nb = bootstrap_ci(x, y)
    if np.isnan(rho):
        consistent = "na"
    elif direction == "negative":
        consistent = "yes" if rho < 0 else "no"
    else:
        consistent = "yes" if rho > 0 else "no"
    return {
        "scope": scope, "x": x_name, "y": y_name, "n": int(len(x)),
        "n_distinct_x": int(len(np.unique(np.asarray(x, dtype=float)))),
        "n_distinct_y": int(len(np.unique(np.asarray(y, dtype=float)))),
        "rho": rho, "ci_lo": lo, "ci_hi": hi, "n_boot": int(nb),
        "hypothesis_direction": direction, "consistent": consistent,
        "reads_as": reads_as,
    }


def build_rank_correlation(cells: pd.DataFrame, agg: pd.DataFrame):
    rows = []
    y = cells["c_delta_route"]
    rows.append(_corr_row(
        "c18_model_cell", "c_presence", "c_delta_route", cells["auroc_presence"], y,
        "negative", "inside C: weaker presence -> higher knee score"))
    rows.append(_corr_row(
        "c18_model_cell", "c_delta_embedding", "c_delta_route", cells["c_delta_embedding"], y,
        "positive", "inside C: larger embedding delta -> higher knee score"))
    rows.append(_corr_row(
        "c18_model_cell", "c_presence", "c_delta_embedding", cells["auroc_presence"],
        cells["c_delta_embedding"], "negative",
        "inside C: the two channels that define delta"))
    rows.append(_corr_row(
        "c18_model_cell", "b_presence_med", "c_delta_route", cells["b_presence_med"], y,
        "negative", "B presence transferred to C cells (drug-level, 3x repeated)"))
    rows.append(_corr_row(
        "c18_model_cell", "b_presence_min", "c_delta_route", cells["b_presence_min"], y,
        "negative", "B weakest-family presence (drug-level, 3x repeated)"))
    rows.append(_corr_row(
        "c18_model_cell", "b_delta_med", "c_delta_route", cells["b_delta_med"], y,
        "positive", "B median family delta (drug-level, 3x repeated)"))
    rows.append(_corr_row(
        "c18_model_cell", "b_delta_max", "c_delta_route", cells["b_delta_max"], y,
        "positive", "B best-family delta (drug-level, 3x repeated)"))
    rows.append(_corr_row(
        "c18_model_cell", "b_flips_n", "c_delta_route", cells["b_flips_n"], y,
        "positive", "B credible-flip count of the drug stratum"))
    rows.append(_corr_row(
        "c6_drug", "b_presence_med", "c_delta_route_med", agg["b_presence_med"],
        agg["c_delta_route_med"], "negative", "drug level: B presence vs C knee score"))
    rows.append(_corr_row(
        "c6_drug", "b_delta_min", "c_delta_route_med", agg["b_delta_min"],
        agg["c_delta_route_med"], "positive",
        "drug level: B worst-family delta (consistency of the gain)"))
    rows.append(_corr_row(
        "c6_drug", "b_delta_med", "c_delta_route_med", agg["b_delta_med"],
        agg["c_delta_route_med"], "positive", "drug level: B median family delta"))
    rows.append(_corr_row(
        "c6_drug", "b_delta_max", "c_delta_route_med", agg["b_delta_max"],
        agg["c_delta_route_med"], "positive", "drug level: B best-family delta"))
    rows.append(_corr_row(
        "c6_drug", "b_flips_n", "c_delta_route_med", agg["b_flips_n"],
        agg["c_delta_route_med"], "positive", "drug level: B flip count"))
    rows.append(_corr_row(
        "c6_drug", "c_presence_med", "b_presence_med", agg["c_presence_med"],
        agg["b_presence_med"], "positive",
        "same-name axis agreement: does presence mean the same on both sides"))
    rows.append(_corr_row(
        "c6_drug", "c_pos_frac", "b_pos_frac", agg["c_pos_frac"], agg["b_pos_frac"],
        "positive", "sign agreement: model-positive share vs family-positive share"))
    rows.append(_corr_row(
        "c6_drug", "c_delta_embedding_med", "c_delta_route_med",
        agg["c_delta_embedding_med"], agg["c_delta_route_med"], "positive",
        "inside C at drug level: embedding delta vs routed delta"))
    return rows


def summarize(cells, portrait, knee, flips, agg, corr_rows):
    knee_drugs = sorted({c.split("|")[0] for c in knee})
    flip_drugs = sorted(set(flips["drug"]))
    in_scope = flips[flips["species"].isin(cells["species"].unique())]
    in_scope_flip_drugs = sorted(set(in_scope["drug"]))
    knee_cells = cells[cells["cell"].isin(knee)]
    hit = [c for c in knee_cells["cell"] if c.split("|")[0] in set(flip_drugs)]
    flips_in_knee = in_scope[in_scope["drug"].isin(knee_drugs)]
    jac_drug = jaccard(knee_drugs, in_scope_flip_drugs)
    b_rule_drugs = set(flip_drugs)
    b_rule_cells = [c for c in cells["cell"] if c.split("|")[0] in b_rule_drugs]
    sel_inter = sorted(set(b_rule_cells) & knee)
    sel_only_knee = sorted(knee - set(b_rule_cells))
    by = {rho_key(r): r for r in corr_rows}
    return {
        "knee_n": len(knee),
        "knee_drugs": knee_drugs,
        "knee_drugs_n": len(knee_drugs),
        "knee_pip_tazo_n": sum(1 for c in knee if c.startswith("piperacillin/tazobactam")),
        "flip_n": int(len(flips)),
        "flip_drugs": flip_drugs,
        "flip_drugs_n": len(flip_drugs),
        "flip_drugs_inscope_n": len(set(in_scope["drug"])),
        "flip_in_scope_n": int(len(in_scope)),
        "flip_out_of_scope_n": int(len(flips) - len(in_scope)),
        "flip_species": sorted(set(flips["species"])),
        "c_species": sorted(set(cells["species"])),
        "drug_inter": sorted(set(knee_drugs) & set(in_scope_flip_drugs)),
        "drug_union_n": len(set(knee_drugs) | set(in_scope_flip_drugs)),
        "jaccard_drug": jac_drug,
        "knee_cells_on_flip_drug": len(hit),
        "knee_cells_off_flip_drug": len(knee) - len(hit),
        "flips_under_knee_drug": int(len(flips_in_knee)),
        "n_routable": int(len(cells)),
        "n_gate_cells": int(len(portrait)),
        "b_rule_cells": len(b_rule_cells),
        "selector_inter": len(sel_inter),
        "selector_precision": len(sel_inter) / len(b_rule_cells) if b_rule_cells else float("nan"),
        "selector_recall": len(sel_inter) / len(knee) if knee else float("nan"),
        "selector_jaccard": jaccard(b_rule_cells, knee),
        "selector_only_knee": sel_only_knee,
        "knee_minority_le1": int(((knee_cells["n_test_R"] <= 1)
                                  | (knee_cells["n_test_S"] <= 1)).sum()),
        "knee_default_no_oof": int((knee_cells["status"] == "DEFAULT_NO_OOF").sum()),
        "knee_no_oof_cells": sorted(knee_cells.loc[
            knee_cells["status"] == "DEFAULT_NO_OOF", "cell"].tolist()),
        "knee_presence_med": float(knee_cells["auroc_presence"].median()),
        "nonknee_presence_med": float(cells.loc[~cells["cell"].isin(knee),
                                                "auroc_presence"].median()),
        "knee_delta_med": float(knee_cells["c_delta_route"].median()),
        "flips_family_conditional": int(sum(
            1 for _, r in in_scope.iterrows()
            if r["drug"] in agg.index
            and int(agg.loc[r["drug"], "b_families_n"]) > int(agg.loc[r["drug"], "b_flips_n"]))),
        "rho": by,
    }


def classify_linkage(jac: float, rho_pres: float, pres_lo: float, pres_hi: float,
                     rho_delta: float, delta_lo: float, delta_hi: float) -> str:
    def excl_zero(lo, hi, want_negative):
        if np.isnan(lo) or np.isnan(hi):
            return False
        return (hi < 0) if want_negative else (lo > 0)

    pres_ok = excl_zero(pres_lo, pres_hi, True) and rho_pres < 0
    delta_ok = excl_zero(delta_lo, delta_hi, False) and rho_delta > 0
    if jac >= 0.60 and pres_ok and delta_ok:
        return "linked"
    if jac <= 0.20 and not pres_ok and not delta_ok and abs(rho_pres) < 0.20 \
            and abs(rho_delta) < 0.20:
        return "not_linked"
    return "partial"


VERDICT_TEXT = {
    "linked": "扣合成立：knee 格与翻盘格高重合，且 B 的 presence/Δ 在 C 的排序上有同向排序力",
    "partial": "部分扣合：drug 轴重合有限，B 的排序特征只在同向性上部分传递，两条线不是同一批格",
    "not_linked": "不扣合：两条线指向不同的格集，排序信号也不同源",
}


# --------------------------------------------------------------------------
# report
# --------------------------------------------------------------------------
def rho_key(row) -> str:
    return f"{row['x']}|{row['y']}|{row['scope']}"


def key(x: str, y: str, scope: str) -> str:
    return f"{x}|{y}|{scope}"


def _f(x, nd=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "N/A"
    return f"{x:.{nd}f}"


def _pct(x):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "N/A"
    return f"{100.0 * x:.1f}%"


def build_report(ctx) -> str:
    s, corr, cells, agg = ctx["summary"], ctx["corr"], ctx["cells"], ctx["agg"]
    flips = ctx["flips"]
    rho = s["rho"]
    pres18 = rho[key("b_presence_med", "c_delta_route", "c18_model_cell")]
    dmed18 = rho[key("b_delta_med", "c_delta_route", "c18_model_cell")]
    dmax18 = rho[key("b_delta_max", "c_delta_route", "c18_model_cell")]
    flips18 = rho[key("b_flips_n", "c_delta_route", "c18_model_cell")]
    pres6 = rho[key("b_presence_med", "c_delta_route_med", "c6_drug")]
    dmin6 = rho[key("b_delta_min", "c_delta_route_med", "c6_drug")]
    dmax6 = rho[key("b_delta_max", "c_delta_route_med", "c6_drug")]
    pres_c = rho[key("c_presence", "c_delta_route", "c18_model_cell")]
    delta_c = rho[key("c_delta_embedding", "c_delta_route", "c18_model_cell")]
    axes = rho[key("c_presence_med", "b_presence_med", "c6_drug")]
    posfrac = rho[key("c_pos_frac", "b_pos_frac", "c6_drug")]
    v = ctx["verdict"]
    pres_gap = (agg["c_presence_med"] - agg["b_presence_med"]).abs()
    gap_drug = pres_gap.idxmax()
    gap_val = float(pres_gap.max())

    L = []
    add = L.append
    add("# knee × V≥2 交叉验证：C 线 operating knee 与 B 线救援翻盘格是不是同一批格")
    add("")
    add("> **定位（descriptive）**：纯 CSV 对表，不跑模型、不重训、不改任何判据、不设 gate。"
        "把 `results/risk_coverage/` 的 7 格 knee 与 `results/rescue_cell_portrait/` 的 6 个"
        "可信翻盘格放到同一张表上，算重合与秩相关。所有比例、秩相关与 bootstrap 区间都是"
        "描述性的；6 个正例、6 个药物、18 个模型格都不支撑确定性结论。")
    add("")
    add("## 0. 一句话判定")
    add("")
    add(f"**{VERDICT_TEXT[v]}（`{v}`）**。三条数字：")
    add("")
    add(f"1. **drug 轴重合只有 {len(s['drug_inter'])}/{s['knee_drugs_n']}**：knee 的 "
        f"{s['knee_drugs_n']} 个药物（{', '.join(s['knee_drugs'])}）与 B 的 "
        f"{s['flip_drugs_n']} 个翻盘药物（物种内 {s['flip_drugs_inscope_n']} 个）"
        f"交集只有 {', '.join(s['drug_inter'])}，Jaccard **{_f(s['jaccard_drug'])}**"
        f"（并集 {s['drug_union_n']}）。{s['knee_n']} 个 knee 格中 "
        f"{s['knee_cells_on_flip_drug']}/{s['knee_n']} 落在有翻盘药物的格上；"
        f"{s['flip_n']} 个翻盘格中 {s['flips_under_knee_drug']}/{s['flip_n']} 落在 knee 药物下、"
        f"{s['flip_out_of_scope_n']}/{s['flip_n']} 连物种都对不上。")
    add(f"2. **C 内部的排序逻辑确实就是「presence 弱 + Δ 大」**：knee 分数 vs 自身 presence "
        f"ρ = **{_f(pres_c['rho'])}** [{_f(pres_c['ci_lo'])}, {_f(pres_c['ci_hi'])}]，"
        f"vs 自身 embedding Δ ρ = **{_f(delta_c['rho'])}** "
        f"[{_f(delta_c['ci_lo'])}, {_f(delta_c['ci_hi'])}]。所以问题不在 knee 的排序口径，"
        "在**换到 B 的同一批特征上还剩下多少**。")
    add(f"3. **B 的同类特征只部分传递**：18 格上 B 的药物级 presence vs C 的 knee 分数 "
        f"ρ = {_f(pres18['rho'])} [{_f(pres18['ci_lo'])}, {_f(pres18['ci_hi'])}]（方向对、区间含 0）；"
        f"B 的 Δ 中位 ρ = {_f(dmed18['rho'])} [{_f(dmed18['ci_lo'])}, {_f(dmed18['ci_hi'])}]；"
        f"「该药有无翻盘」计数 ρ = {_f(flips18['rho'])}。**方向一致、量级不够**。")
    add("")
    add(f"机制上不重合的原因是可指认的（§5）：B 的 {s['flip_in_scope_n']} 个同种翻盘中有 "
        f"{s['flips_family_conditional']} 个是 **家族条件**的（同药还有别的家族不翻），"
        f"而 C 的 cell 把家族轴折叠掉了；两边连「同一个药」的 presence 水平都对不上"
        f"（最大差 {_f(gap_val)}，{gap_drug}）；B 的可信翻盘还多一道 V≥2 + reportable 闸，"
        "C 的回放没有对应闸。")
    add("")
    add("## 1. 单位不可直接对齐（先划界，再对表）")
    add("")
    add("| 维度 | C 线（risk_coverage） | B 线（rescue_cell_portrait） |")
    add("|---|---|---|")
    add("| 单位 | (species, drug, model) | (family, species, drug) |")
    add(f"| 物种 | {', '.join(s['c_species'])} | {', '.join(s['flip_species'])} |")
    add("| 切分 | early_warning 时间外推（test 392 基因组） | family_era_matched / amg / sul_dfr 家族留出 + era 匹配 |")
    add("| 行集 | 每格 44–295 条有真值行，合计 4,146 | 每格 n_test 9–1,980（跨 5 个 space） |")
    add(f"| 规模 | {s['n_routable']} 个可路由模型格（6 药 × 3 模型） | {s['n_gate_cells']} 个 V≥2 阈上格 → {s['flip_n']} 个可信翻盘 |")
    add("| 家族轴 | **无**（一个 drug cell 混合全部家族） | 有（B 的核心区分维度） |")
    add("| 模型轴 | 有（logreg/rf/xgb 各一格） | 只作稳健性次读数（`credible_flip_*`） |")
    add("")
    add("因此唯一可对齐的投影是 **(species, drug)**。家族轴不插补、不推断——它是 B 的信息来源，"
        "也是 C 结构性缺失的那一维。**任何「重合度」在本文里都只是 drug 轴上的重合度。**")
    add("")
    add("## 2. 两份精确名单")
    add("")
    add("**C：knee 7 格**（`operating_points.csv`，`role=knee`，rank 7 / 7 of 18 / 覆盖 45.7% 行 / 中位 Δ "
        f"{_f(s['knee_delta_med'])}）")
    add("")
    add("| knee rank | cell | 状态 | n_test | R/S | presence | embedding | Δ_emb | Δ_route | 同药有 B 翻盘 |")
    add("|---|---|---|---|---|---|---|---|---|---|")
    kc = cells[cells["cell"].isin(ctx["knee"])].sort_values("knee_rank")
    flip_drugs = set(s["flip_drugs"])
    for _, r in kc.iterrows():
        add(f"| {int(r['knee_rank'])} | `{r['cell']}` | {r['status']} | {int(r['n_test'])} | "
            f"{int(r['n_test_R'])}/{int(r['n_test_S'])} | {_f(r['auroc_presence'])} | "
            f"{_f(r['auroc_embedding'])} | {_f(r['c_delta_embedding'])} | "
            f"{_f(r['c_delta_route'])} | {'是' if r['drug'] in flip_drugs else '否'} |")
    add("")
    add("**B：6 个可信翻盘格**（`cells_annotated.csv`，`credible_flip=1`）")
    add("")
    add("| 家族 | species | drug | V | n_test | R/S | presence | embedding | Δ | ΔCI | 同药在 knee |")
    add("|---|---|---|---|---|---|---|---|---|---|---|")
    for _, r in ctx["flips"].iterrows():
        add(f"| {r['holdout_family']} | {r['species']} | `{r['drug']}` | {int(r['n_vec_cell'])} | "
            f"{int(r['n_test'])} | {int(r['n_test_R'])}/{int(r['n_test_S'])} | "
            f"{_f(r['auroc_presence'])} | {_f(r['auroc_embedding'])} | {_f(r['delta_auroc'])} | "
            f"[{_f(r['delta_ci_lo'])}, {_f(r['delta_ci_hi'])}] | "
            f"{'是' if r['drug'] in set(s['knee_drugs']) else '否'} |")
    add("")
    add("## 3. 重合：drug 轴 Jaccard " + _f(s["jaccard_drug"]))
    add("")
    add("| 口径 | 交集 | 并集 | Jaccard | 读法 |")
    add("|---|---|---|---|---|")
    add(f"| drug 轴（species 内） | {len(s['drug_inter'])} | {s['drug_union_n']} | "
        f"{_f(s['jaccard_drug'])} | 一半重合，一半各自独占 |")
    add(f"| knee 模型格 → 有翻盘药物 | {s['knee_cells_on_flip_drug']}/7 | 7 | — | "
        f"knee 有 {s['knee_cells_off_flip_drug']} 格落在 B 零翻盘的药上 |")
    add(f"| B 翻盘 → 在 knee 药物下 | {s['flips_under_knee_drug']}/6 | 6 | — | "
        f"{s['flip_out_of_scope_n']}/6 连物种都不在 C 的范围内 |")
    add("| family × drug 精确格 | 0/6 | — | — | C 没有家族轴，精确格**不可定义** |")
    add("")
    knee_only = [c for c in s["selector_only_knee"]]
    parts = []
    for c in knee_only:
        row = cells[cells["cell"] == c].iloc[0]
        parts.append(f"`{c}`（presence {_f(row['auroc_presence'])}，"
                     f"{int(row['n_test_R'])}R/{int(row['n_test_S'])}S，{row['status']}）")
    add(f"- **knee 独有 {len(knee_only)} 格**：" + "；".join(parts)
        + "。B 在这些药上有同种细胞但 0 可信翻盘：它们不是被 B 否证，而是**B 没有对应的"
          "可翻证据**（一条是 presence 塌方型、一条是结构缺口格）。")
    only_flips = flips[~flips["drug"].isin(s["knee_drugs"])]
    parts = []
    for _, r in only_flips.iterrows():
        if r["drug"] in agg.index:
            c_med = f"，同药 C 的 Δ_route 中位 {_f(agg.loc[r['drug'], 'c_delta_route_med'])}"
        else:
            c_med = "，C 无同种细胞"
        parts.append(f"{r['holdout_family']}×{r['drug']}（Δ {_f(r['delta_auroc'])}，"
                     f"{r['species']}{c_med}）")
    add(f"- **B 独有 {len(only_flips)} 格**：" + "；".join(parts)
        + "。这些格与 knee 的差异正是 §5.1 的家族条件性——单家族翻盘在 C 的跨家族平均里"
          "被稀释，或被物种边界挡在外面。")
    add("")
    add("**反事实选格（B 规则套到 C 上）**：" + f"若按「该药存在 B 可信翻盘」选格，会选中 "
        f"{s['b_rule_cells']}/18 格；与 knee 的交集 {s['selector_inter']}/"
        f"{s['b_rule_cells']}（precision {_pct(s['selector_precision'])}、"
        f"recall {_pct(s['selector_recall'])}、Jaccard {_f(s['selector_jaccard'])}）。"
        f"即 B 规则是**过度选取**：它点名的 {s['flip_drugs_inscope_n']} 个药里，"
        f"C 只在 {len(s['drug_inter'])} 个上真的吃到收益。")
    add("")
    add("## 4. 排序信号：C 内部成立，跨线只部分成立")
    add("")
    add(f"秩相关全部为 Spearman，bootstrap B={BOOT_N:,}（seed {BOOT_SEED}）。"
        "`n_distinct_x` 是关键："
        "18 格行上 B 特征按药物继承，实际只有 6 个不同取值，所以同时给 6 个药物级行。")
    add("")
    add("| 层 | x | y | n | 不同 x 值 | ρ | 95% 区间 | 与假设同向 |")
    add("|---|---|---|---|---|---|---|---|")
    for r in corr:
        add(f"| {r['scope']} | {r['x']} | {r['y']} | {r['n']} | {r['n_distinct_x']} | "
            f"{_f(r['rho'])} | [{_f(r['ci_lo'])}, {_f(r['ci_hi'])}] | {r['consistent']} |")
    add("")
    add("读法，按可核查顺序：")
    add("")
    add(f"1. **knee 排序 = presence 弱 + Δ 大（在 C 自己的行集上）**：ρ(presence, Δ_route) = "
        f"{_f(pres_c['rho'])}、ρ(Δ_emb, Δ_route) = {_f(delta_c['rho'])}。knee 组的 presence 中位 "
        f"{_f(s['knee_presence_med'])}、非 knee 组 {_f(s['nonknee_presence_med'])}；"
        f"Δ_route 中位 {_f(s['knee_delta_med'])} vs "
        f"{_f(cells.loc[~cells['cell'].isin(ctx['knee']), 'c_delta_route'].median())}。"
        "这一条是 C 线自己的构造，**不构成跨线证据**。")
    add(f"2. **B 的 presence 有一半的同向排序力**：18 格 ρ = {_f(pres18['rho'])} "
        f"[{_f(pres18['ci_lo'])}, {_f(pres18['ci_hi'])}]，方向对（B 说 presence 越弱越好），"
        "但区间刚跨 0；6 药 ρ = "
        f"{_f(pres6['rho'])} [{_f(pres6['ci_lo'])}, {_f(pres6['ci_hi'])}]，n=6 完全无判别力。")
    add(f"3. **B 的 Δ 传递更弱**：18 格 ρ(Δ_med) = {_f(dmed18['rho'])}、ρ(Δ_max) = "
        f"{_f(dmax18['rho'])}；6 药上 ρ(Δ_min) = {_f(dmin6['rho'])} "
        f"[{_f(dmin6['ci_lo'])}, {_f(dmin6['ci_hi'])}] 是唯一的较高读数，但它是**事后挑出来的"
        "聚合方式**（」最差家族也有增益」），换 Δ_max 只有 "
        f"{_f(dmax6['rho'])}。聚合方式的敏感性本身就是「信号不牢」的证据。")
    add(f"4. **同名轴的水平都对不上**：6 药上 C 的 presence 中位 vs B 的 presence 中位 "
        f"ρ = {_f(axes['rho'])} [{_f(axes['ci_lo'])}, {_f(axes['ci_hi'])}]，而**水平差**最大到 "
        f"{_f(gap_val)}（{gap_drug}：C {_f(agg.loc[gap_drug, 'c_presence_med'])} vs "
        f"B {_f(agg.loc[gap_drug, 'b_presence_med'])}）。"
        f"符号一致度 ρ(C 模型正号比例, B 家族正号比例) = {_f(posfrac['rho'])}。"
        "两线测的是**不同行集上的同名量**，不是同一个量的两次测量。")
    add("")
    add("## 5. 为什么不重合（三条可指认的机制）")
    add("")
    add("**5.1 家族轴被折叠**——同一药物在不同家族上符号相反，C 的 drug cell 把它们平均掉：")
    add("")
    add("| drug | B 家族数 | B 家族 Δ（逐家族） | B Δ>0 家族占比 | B 翻盘 | C 模型 Δ_route（逐模型） | C 正号模型占比（Δ_emb） | 在 knee |")
    add("|---|---|---|---|---|---|---|---|")
    flip_drugs = [d for d in agg.index if d in set(s["flip_drugs"])]
    for drug in flip_drugs:
        g = ctx["portrait"][(ctx["portrait"]["species"] == s["c_species"][0])
                            & (ctx["portrait"]["drug"] == drug)]
        sub = cells[cells["drug"] == drug]
        b_parts = [f"{r['holdout_family']} {_f(r['delta_auroc'])}"
                   for _, r in g.sort_values("holdout_family").iterrows()]
        c_parts = [f"{r['model']} {_f(r['c_delta_route'])}"
                   for _, r in sub.sort_values("model").iterrows()]
        add(f"| `{drug}` | {len(g)} | " + "; ".join(b_parts)
            + f" | {_pct(agg.loc[drug, 'b_pos_frac'])} | {int(agg.loc[drug, 'b_flips_n'])} | "
            + "; ".join(c_parts) + f" | {_pct(agg.loc[drug, 'c_pos_frac'])} | "
            f"{'是' if drug in set(s['knee_drugs']) else '否'} |")
    add("")
    excl = agg.loc[[d for d in flip_drugs if d not in set(s["knee_drugs"])]]
    kept = agg.loc[[d for d in flip_drugs if d in set(s["knee_drugs"])]]
    add(f"- B 的 {s['flip_in_scope_n']} 个同种翻盘中有 {s['flips_family_conditional']} 个是"
        "**家族条件**的（同药还有别的家族不翻）；C 侧只有一个 Δ，等于把家族轴做了加权平均。"
        f"被 knee 排除的翻盘药（{', '.join(excl.index) if len(excl) else '无'}）的模型正号占比 "
        f"{'、'.join(_pct(v) for v in excl['c_pos_frac']) if len(excl) else 'N/A'}——单家族翻盘"
        "在跨家族平均里被抵消，于是整格不进 knee。")
    full_pos = kept[kept["b_pos_frac"] >= 1.0].index.tolist() if len(kept) else []
    add(f"- 被 knee 保留的翻盘药（{', '.join(kept.index) if len(kept) else '无'}）的模型正号占比 "
        f"{'、'.join(_pct(v) for v in kept['c_pos_frac']) if len(kept) else 'N/A'}"
        + (f"；其中 {', '.join(full_pos)} 是家族全正-模型全正的极端一致格，独占 knee 的 "
           f"{s['knee_pip_tazo_n']}/{s['knee_n']} 个格位。" if full_pos else "。")
        + "**「进不进 knee」取决于这个药上家族翻盘的比例，而不是某个家族翻没翻。**")
    add(f"- 家族正号占比与模型正号占比的一致性只有 ρ = {_f(posfrac['rho'])} "
        f"[{_f(posfrac['ci_lo'])}, {_f(posfrac['ci_hi'])}]：家族构成没有线性传递到模型格。")
    add("")
    multi_fam = agg["b_families_n"].idxmax() if agg["b_families_n"].notna().any() else None
    if multi_fam is not None:
        b_sizes = ctx["portrait"][(ctx["portrait"]["species"] == s["c_species"][0])
                                  & (ctx["portrait"]["drug"] == multi_fam)]["n_test"].tolist()
        c_sizes = cells.loc[cells["drug"] == multi_fam, "n_test"].tolist()
        add(f"**5.2 行集不同**。C 是 time split（≤2017 → 2018–2023，392 基因组），"
            f"B 是 family 留出 + era 匹配。同一个药两边的 presence 水平差到 {_f(gap_val)}"
            f"（{gap_drug}），测试规模也不同（{multi_fam}：C {sorted(set(int(v) for v in c_sizes))} 行 "
            f"vs B 按家族 {sorted(int(v) for v in b_sizes)}）。所以即便「药名相同」，也不是同一批行。")
    add("")
    knee_cells = cells[cells["cell"].isin(ctx["knee"])]
    flip_minority = flips[["n_test_R", "n_test_S"]].min(axis=1)
    b_thin = int((flip_minority <= 3).sum())
    thin = knee_cells[(knee_cells["n_test_R"] <= 1) | (knee_cells["n_test_S"] <= 1)]
    thin_txt = "、".join(f"`{r['cell']}` {int(r['n_test_R'])}R/{int(r['n_test_S'])}S"
                         for _, r in thin.iterrows())
    add(f"**5.3 可信度闸不同**。C 的回放对每格只要求 status ∈ {{OK, DEFAULT_NO_OOF}}；"
        f"knee 的 {len(knee_cells)} 格里 {len(thin)} 格的少数类 ≤1 行（{thin_txt}），"
        f"其中 {s['knee_default_no_oof']} 格是 `DEFAULT_NO_OOF`"
        f"（{', '.join(s['knee_no_oof_cells']) or '无'}）。"
        "B 侧则先过 V≥2 机械闸、再走冻结的 reportable/train_fragile 规则；"
        f"但 B 也不干净：{s['flip_n']} 个翻盘里 {b_thin} 个少数类 ≤3 行，"
        "机制闸管的是可辨识性，不是类平衡。"
        "**两条线都不是「强力证据集」，但薄弱点不在同一个维度**——C 薄在类平衡，"
        "B 薄在家族样本量与机制闸。")
    add("")
    add("## 6. 判定")
    add("")
    add("脚本内置的三分法（descriptive，非预注册判据）：`linked` 需 drug 轴 Jaccard ≥ 0.60 "
        "且 B 的 presence/Δ 传递的 bootstrap 区间都排除 0 且方向正确；`not_linked` 需 Jaccard ≤ 0.20 "
        "且两条传递区间含 0、|ρ| < 0.20；其余为 `partial`。")
    add("")
    add(f"实测：Jaccard **{_f(s['jaccard_drug'])}**、presence 传递 ρ {_f(pres18['rho'])} "
        f"[{_f(pres18['ci_lo'])}, {_f(pres18['ci_hi'])}]、Δ 传递 ρ {_f(dmed18['rho'])} "
        f"[{_f(dmed18['ci_lo'])}, {_f(dmed18['ci_hi'])}] → **`{v}`（{VERDICT_TEXT[v].split('：')[0]}）**。")
    add("")
    add("支撑这一判定的四条：")
    add("")
    add(f"- 重合不是「高」：drug 轴 2/4、Jaccard {_f(s['jaccard_drug'])}；knee 有 "
        f"{s['knee_cells_off_flip_drug']}/7 格、B 有 {s['flip_out_of_scope_n'] + 2}/6 格各自独占；"
        "family 精确格 0/6 可定义。")
    add("- 排序信号**同方向但不同源**：C 侧排序逻辑就是「presence 弱 + Δ 大」（ρ " 
        f"{_f(pres_c['rho'])} / {_f(delta_c['rho'])}），B 侧同类特征传过来只剩 "
        f"{_f(pres18['rho'])} / {_f(dmed18['rho'])}，且区间含 0。")
    add("- 差异来源可指认：家族轴折叠（§5.1）+ 行集不同（§5.2），不是「噪声」。")
    add(f"- 反事实选格显示 B 规则会过度选取（{s['b_rule_cells']}/{s['n_routable']} 格，precision "
        f"{_pct(s['selector_precision'])}），说明**两线的排序信号确实不同源**："
        "B 只回答「这个家族×药要不要开」，C 回答「这个药×模型在混合家族行集上开不开」。")
    add("")
    add("## 7. 讨论章可直接引用的划界句")
    add("")
    add(f"1. > 「部署回放的保守 knee（{s['knee_n']} 格、45.7% 覆盖、7/7 格 CI 全正）与救援画像的 "
        f"{s['flip_n']} 个可信翻盘格只在药物轴上重合 {len(s['drug_inter'])}/{s['knee_drugs_n']}"
        f"（Jaccard {_f(s['jaccard_drug'])}）；前者 {s['knee_n']} 格中 {s['knee_cells_on_flip_drug']} "
        "格落在有翻盘的药上，"
        f"后者 6 格中 {s['flips_under_knee_drug']} 格落在 knee 药下、{s['flip_out_of_scope_n']} 格连物种"
        "都不在回放范围内。两条线指向的是同一批**药**的两半，不是同一批**格**。」")
    add("2. > 「两条线的排序依据名义上是同一个（presence 弱、Δ 大），实际同源程度有限：该规则在 C 的"
        f"行集上几乎完全决定排序（ρ(presence) = {_f(pres_c['rho'])}、ρ(Δ) = {_f(delta_c['rho'])}），"
        "把 B 的同名特征搬到 C 的格上只剩 "
        f"ρ = {_f(pres18['rho'])}（presence）与 {_f(dmed18['rho'])}（Δ 中位），区间均含 0。"
        f"原因不是任何一个信号错了，而是 C 把 B 的核心维度（家族）折叠掉了：B 的 "
        f"{s['flip_in_scope_n']} 个同种翻盘中有 {s['flips_family_conditional']} 个是"
        "家族条件的（同药还有别的家族不翻），单家族翻盘在跨家族平均里会被稀释。」")
    add("3. > 「因此本交叉验证的结论是**部分扣合**：证据链在『presence 弱 + Δ 大 → 值得开嵌入臂』"
        "这一层可以互相引用，但不能把 knee 的 7 格当作『已经过 B 画像验证的 7 格』，"
        "也不能把 B 的 6 个翻盘格当作『部署回放可复现的 6 格』。引用任一侧的具体格名单时必须带上"
        "单位口径（drug×model vs family×species×drug）。」")
    add("")
    add("## 8. 诚实边界")
    add("")
    add("1. **样本量**：6 个翻盘格、6 个药物、18 个模型格。所有 6 药秩相关 n=6，"
        "bootstrap 区间宽度接近 [−1, 1]（见 `rank_correlation.csv`），**不能当检验用**。")
    add("2. **18 格行不是 18 个独立点**：B 特征按药物继承，`n_distinct_x` = 6；"
        "18 格上的 ρ 实质是 6 个药物点按 3 模型重复加权。已在表里逐行标注。")
    add("3. **B 特征只对 E. coli 同种细胞做聚合**：K. pneumoniae 的 tobramycin 翻盘无法投影；"
        "聚合方式（min/median/max）是事后枚举的，报告里同时给出全部三种取值，"
        "并明确标注哪一种读数是事后挑出来的。")
    add("4. **C 侧 5/7 knee 格少数类 ≤1 行**：这些格的 per-cell AUROC 实质是「单行 vs 其余」的比较，"
        "方差极大；本脚本不重算 AUROC，只照抄回放。这不是本文能修的问题，是 knee 本身的薄弱点。")
    add("5. **跨机漂移照旧**：C 侧全部数字是 m4 本地代跑，rf 对 win4070 canonical 有 5.97e-3 量级漂移"
        "（`pending_canonical_win4070`）；B 侧 logreg 为 v2 表原行、rf/xgb 为 win4070 canonical。"
        "本文不掩盖、也不改写任何一侧。")
    add("6. **不设 gate**：本文不产生 PASS/FAIL，不进 G0'–G5，不修改 A4.1 的 7/10（fail-closed）/"
        "10/10（CI 口径）/ random 0 / time 0，也不修改 B 线的 6/49 = 12.2% 平台。")
    add("")
    add("## 9. 复现与产物")
    add("")
    add("```bash")
    add(".venv/bin/python experiments/knee_v2_crosscheck.py             # 真跑，写本目录")
    add(".venv/bin/python experiments/knee_v2_crosscheck.py --self-check")
    add(".venv/bin/python experiments/knee_v2_crosscheck.py --dry-run   # 合成数据，不读仓库产物")
    add(".venv-ci/bin/pytest -q tests/test_knee_v2_crosscheck.py")
    add("```")
    add("")
    add("| 文件 | 内容 |")
    add("|---|---|")
    add("| `report.md` | 本报告 |")
    add("| `cell_overlap.csv` | 19 行：7 个 knee 模型格 + 6 个翻盘格 + 6 个 drug 轴行，"
        "两侧全字段并列 |")
    add("| `rank_correlation.csv` | 16 条秩相关（18 格层 / 6 药层），含 bootstrap 区间与方向一致性 |")
    add("| `knee_v2_crosscheck_stats.json` | 锚点、重合统计、判定、两张 CSV 的全列字典 |")
    add("| `provenance.json` | 输入/输出 sha256、运行参数（B、seed）、脚本 sha256 |")
    add("")
    add("每个产物均带 `.sha256` sidecar；本脚本只写本目录（`--out` 越界即拒）。")
    add("")
    sha = ctx["inputs_sha"]
    add(f"生成：`experiments/knee_v2_crosscheck.py`，{ctx['generated_at']}；"
        f"输入 knee 表 sha256 `{str(sha.get(OP_FILE, ''))[:16]}…`、"
        f"回放表 `{str(sha.get(REPLAY_FILE, ''))[:16]}…`、"
        f"画像表 `{str(sha.get(PORTRAIT_FILE, ''))[:16]}…`。")
    add("")
    return "\n".join(L)


# --------------------------------------------------------------------------
# column dictionary (the "sidecar" full-column contract)
# --------------------------------------------------------------------------
def column_dictionary(op_knee_cells: int, flip_n: int, drug_n: int) -> dict:
    return {
        "cell_overlap.csv": {
            "row_count": {"knee_cell": op_knee_cells, "b_flip_cell": flip_n,
                          "drug_axis": drug_n, "total": op_knee_cells + flip_n + drug_n},
            "grain": "one row per compared unit: knee model-cell, B credible-flip cell, "
                     "or drug axis",
            "columns": {
                "record_type": "knee_cell | b_flip_cell | drug_axis",
                "unit_id": "knee: '<drug>|<model>'; flip: B cell_id; drug_axis: drug",
                "species": "species of the row's own unit",
                "drug": "drug label as spelled in each source table (joined verbatim)",
                "model": "logreg|rf|xgb for knee rows; empty otherwise",
                "aggregation": "per_model_cell | per_family_cell | drug_median",
                "knee_rank": "C-side rank by delta_route_vs_presence (1 = best), knee rows only",
                "in_knee": "1 if the row's unit is in the knee set (drug rows: drug in knee)",
                "in_flip": "1 if the row's unit is a credible B flip (drug rows: drug has a flip)",
                "c_status": "replay status of the model-cell (OK | DEFAULT_NO_OOF)",
                "c_n_test": "C test rows with AST truth in the cell",
                "c_n_test_R": "C test rows labelled R",
                "c_n_test_S": "C test rows labelled S",
                "c_presence": "C presence-arm AUROC (flip rows / drug rows: median over matches)",
                "c_embedding": "C embedding-arm AUROC (flip rows: empty; drug rows: median)",
                "c_delta_embedding": "C delta(embedding - presence)",
                "c_delta_route": "C delta(route - presence) = the knee score (drug rows: median)",
                "b_families_n": "B same-species cells for this drug (the drug stratum size)",
                "b_flips_n": "credible flips inside that stratum",
                "b_presence_min": "min presence AUROC over the stratum's families",
                "b_presence_med": "median presence AUROC over the stratum's families",
                "b_delta_min": "min delta(embedding - presence) over the stratum's families",
                "b_delta_med": "median delta over the stratum's families",
                "b_delta_max": "max delta over the stratum's families",
                "b_pos_frac": "share of the stratum's families with delta > 0",
                "b_family": "holdout family of the B flip cell",
                "b_n_vec_cell": "V = distinct test-side genome vectors (mechanism gate)",
                "b_n_test": "B test genomes in the flip cell",
                "b_n_test_R": "B test genomes labelled R",
                "b_n_test_S": "B test genomes labelled S",
                "b_presence": "B presence AUROC of the flip cell",
                "b_delta": "B delta(embedding - presence) of the flip cell",
                "b_delta_ci_lo": "B paired-bootstrap 95% CI lower bound of delta",
                "b_delta_ci_hi": "B paired-bootstrap 95% CI upper bound of delta",
                "knee_cells_same_drug": "knee model-cells sharing the drug (semicolon list)",
                "match_code": "same_drug_credible_flip | same_drug_no_flip | drug_absent_in_b | "
                              "drug_in_knee | drug_not_in_knee | drug_absent_in_c | "
                              "species_out_of_c_scope | both | knee_only | flip_only | neither",
                "note": "one-line human note for the row",
            },
        },
        "rank_correlation.csv": {
            "row_count": 16,
            "grain": "one row per (scope, x, y) Spearman correlation",
            "columns": {
                "scope": "c18_model_cell (18 routable C cells) | c6_drug (drug-level medians)",
                "x": "left-hand feature",
                "y": "right-hand feature",
                "n": "rows used",
                "n_distinct_x": "distinct values in x (B features repeat across 3 models)",
                "n_distinct_y": "distinct values in y",
                "rho": "Spearman rho with average ranks for ties",
                "ci_lo": "percentile bootstrap 2.5% (B=2000, seed 42, rows resampled)",
                "ci_hi": "percentile bootstrap 97.5%",
                "n_boot": "non-degenerate resamples kept",
                "hypothesis_direction": "negative | positive, per the standing H",
                "consistent": "yes | no | na -- sign matches the hypothesised direction",
                "reads_as": "one-line reading of the pair",
            },
        },
    }


# --------------------------------------------------------------------------
# assemble
# --------------------------------------------------------------------------
def assemble(op, replay, portrait, out_dir: Path, dry_run: bool,
             inputs=None, generated_at: str | None = None):
    knee = knee_cells_from_op(op)
    cells = routable_cells(replay)
    flips = portrait[portrait["credible_flip"]].copy()
    species_names = sorted(cells["species"].dropna().unique())

    # --- fail-closed anchors (drifted inputs abort, never soften) ---------
    knee_row = op[op["role"] == "knee"].iloc[0]
    if not dry_run:
        if int(knee_row["rank"]) != 7 or len(knee) != 7:
            raise SystemExit(f"knee anchor drifted: rank={knee_row['rank']} cells={len(knee)}")
        if len(cells) != 18:
            raise SystemExit(f"expected 18 routable C cells, got {len(cells)}")
        if len(portrait) != 49:
            raise SystemExit(f"expected 49 V>=2 gate cells, got {len(portrait)}")
        if len(flips) != 6:
            raise SystemExit(f"expected 6 credible flips, got {len(flips)}")
    if not set(knee).issubset(set(cells["cell"])):
        raise SystemExit("knee cell missing from the replay table")

    cells = merge_b_features(cells, portrait)
    cells.attrs["portrait"] = portrait
    cells.attrs["species"] = species_names
    agg = drug_aggregate(cells)
    overlap_rows = build_cell_overlap(cells, portrait, set(knee), flips, species_names)
    corr_rows = build_rank_correlation(cells, agg)
    s = summarize(cells, portrait, set(knee), flips, agg, corr_rows)
    s["rho"] = {rho_key(r): r for r in corr_rows}
    pres18 = s["rho"][key("b_presence_med", "c_delta_route", "c18_model_cell")]
    d18 = s["rho"][key("b_delta_med", "c_delta_route", "c18_model_cell")]
    verdict = classify_linkage(
        s["jaccard_drug"], pres18["rho"], pres18["ci_lo"], pres18["ci_hi"],
        d18["rho"], d18["ci_lo"], d18["ci_hi"],
    )

    generated_at = generated_at or datetime.now(timezone.utc).isoformat(timespec="seconds")
    ctx = {
        "summary": s, "corr": corr_rows, "cells": cells, "agg": agg, "flips": flips,
        "portrait": portrait,
        "knee": set(knee), "verdict": verdict, "generated_at": generated_at,
        "inputs_sha": inputs or {},
    }

    out_dir.mkdir(parents=True, exist_ok=True)
    write_csv(out_dir / "cell_overlap.csv", OVERLAP_COLUMNS, overlap_rows)
    write_csv(out_dir / "rank_correlation.csv", CORR_COLUMNS, corr_rows)
    (out_dir / "report.md").write_text(build_report(ctx), encoding="utf-8")

    stats = {
        "schema_version": 1,
        "generated_by": "experiments/knee_v2_crosscheck.py",
        "generated_at": generated_at,
        "mode": "synthetic dry-run" if dry_run else "frozen tables, read-only cross-check",
        "anchors": {
            "knee_rank": int(knee_row["rank"]),
            "knee_n_cells": len(knee),
            "knee_cells": knee,
            "n_routable_c_cells": int(len(cells)),
            "n_v2_gate_cells": int(len(portrait)),
            "n_credible_flips": int(len(flips)),
            "c_species": species_names,
        },
        "overlap": {
            "drug_jaccard": s["jaccard_drug"],
            "drug_intersection": s["drug_inter"],
            "drug_union_n": s["drug_union_n"],
            "knee_cells_on_flip_drug": s["knee_cells_on_flip_drug"],
            "knee_cells_off_flip_drug": s["knee_cells_off_flip_drug"],
            "flips_under_knee_drug": s["flips_under_knee_drug"],
            "flips_out_of_species_scope": s["flip_out_of_scope_n"],
            "family_exact_cells": 0,
            "family_axis_note": "C carries no family axis; exact family x drug overlap is "
                                "undefined, not zero-information",
            "counterfactual_b_rule": {
                "cells_selected": s["b_rule_cells"],
                "intersection_with_knee": s["selector_inter"],
                "precision": s["selector_precision"],
                "recall": s["selector_recall"],
                "jaccard": s["selector_jaccard"],
                "selected_by_b_only": sorted(
                    c for c in cells["cell"] if c.split("|")[0] in set(s["flip_drugs"])
                    and c not in set(knee)),
            },
        },
        "rank_correlation_summary": {
            "c18_presence_vs_knee_score": {
                "rho": s["rho"][key("c_presence", "c_delta_route",
                                    "c18_model_cell")]["rho"],
                "ci": [s["rho"][key("c_presence", "c_delta_route",
                                    "c18_model_cell")]["ci_lo"],
                       s["rho"][key("c_presence", "c_delta_route",
                                    "c18_model_cell")]["ci_hi"]],
            },
            "c18_embedding_delta_vs_knee_score": {
                "rho": s["rho"][key("c_delta_embedding", "c_delta_route",
                                    "c18_model_cell")]["rho"],
                "ci": [s["rho"][key("c_delta_embedding", "c_delta_route",
                                    "c18_model_cell")]["ci_lo"],
                       s["rho"][key("c_delta_embedding", "c_delta_route",
                                    "c18_model_cell")]["ci_hi"]],
            },
            "transferred_b_presence_vs_knee_score": {
                "rho": pres18["rho"], "ci": [pres18["ci_lo"], pres18["ci_hi"]]},
            "transferred_b_delta_med_vs_knee_score": {
                "rho": d18["rho"], "ci": [d18["ci_lo"], d18["ci_hi"]]},
            "levels_note": "same-drug presence differs by up to 0.218 between the two lines",
        },
        "robustness_flags": {
            "knee_cells_with_minority_class_le_1": s["knee_minority_le1"],
            "knee_default_no_oof_cells": s["knee_no_oof_cells"],
            "knee_pip_tazo_cells": s["knee_pip_tazo_n"],
            "knee_presence_median": s["knee_presence_med"],
            "nonknee_presence_median": s["nonknee_presence_med"],
        },
        "verdict": {
            "code": verdict,
            "text": VERDICT_TEXT[verdict],
            "rule": "linked: jaccard>=0.60 and both transferred CIs exclude 0 in the "
                    "hypothesised direction; not_linked: jaccard<=0.20 and both CIs contain 0 "
                    "with |rho|<0.20; else partial (descriptive, not pre-registered)",
            "inputs_to_rule": {
                "drug_jaccard": s["jaccard_drug"],
                "rho_b_presence": pres18["rho"],
                "ci_b_presence": [pres18["ci_lo"], pres18["ci_hi"]],
                "rho_b_delta_med": d18["rho"],
                "ci_b_delta_med": [d18["ci_lo"], d18["ci_hi"]],
            },
        },
        "run_parameters": {"bootstrap_B": BOOT_N, "bootstrap_seed": BOOT_SEED,
                           "bootstrap_alpha": 0.05, "dry_run": dry_run},
    }
    stats["column_dictionary"] = column_dictionary(
        len(knee), len(flips), int((agg.shape[0])))
    write_json(out_dir / "knee_v2_crosscheck_stats.json", stats)

    products = [out_dir / n for n in (
        "report.md", "cell_overlap.csv", "rank_correlation.csv",
        "knee_v2_crosscheck_stats.json")]
    for p in products:
        write_sha_sidecar(p)

    provenance = {
        "schema_version": 1,
        "generated_by": "experiments/knee_v2_crosscheck.py",
        "generated_at": generated_at,
        "run_host": platform.node(),
        "platform": platform.platform(),
        "dry_run": dry_run,
        "mode": "read-only table cross-check; no model run, no re-fit, no criterion change",
        "inputs": (inputs or {}),
        "outputs": {p.name: sha256_file(p) for p in products},
        "script": {"path": "experiments/knee_v2_crosscheck.py",
                   "sha256": sha256_file(Path(__file__).resolve())},
        "python": sys.version.split()[0],
        "packages": {"numpy": np.__version__, "pandas": pd.__version__},
        "run_parameters": {"bootstrap_B": BOOT_N, "bootstrap_seed": BOOT_SEED},
    }
    write_json(out_dir / "provenance.json", provenance)
    write_sha_sidecar(out_dir / "provenance.json")
    return out_dir, verdict


# --------------------------------------------------------------------------
# synthetic data (self-check / dry-run; never reads a repo artifact)
# --------------------------------------------------------------------------
def synthetic_tables():
    op = pd.DataFrame([
        {"tier": "T2", "selection": "hindsight", "score_name": "route_delta_replay",
         "role": "knee", "rank": 7, "n_cells_on": 3,
         "cells_on": "ampicillin|logreg;ceftazidime|rf;piperacillin/tazobactam|logreg"},
        {"tier": "T4", "selection": "hindsight", "score_name": "route_delta_replay",
         "role": "ceiling", "rank": 4, "n_cells_on": 4, "cells_on": "all"},
    ])
    rows = [
        ("Escherichia coli", "ampicillin", "logreg", 100, 60, 40, 0.20, 0.60, 0.40, 0.45),
        ("Escherichia coli", "ampicillin", "rf", 100, 60, 40, 0.45, 0.40, -0.05, -0.04),
        ("Escherichia coli", "ceftazidime", "logreg", 100, 50, 50, 0.70, 0.50, -0.20, -0.25),
        ("Escherichia coli", "ceftazidime", "rf", 100, 50, 50, 0.40, 0.75, 0.35, 0.30),
        ("Escherichia coli", "meropenem", "logreg", 100, 5, 95, 0.55, 0.55, 0.00, 0.02),
        ("Escherichia coli", "piperacillin/tazobactam", "logreg", 100, 5, 95, 0.35, 0.65, 0.30, 0.28),
    ]
    replay = pd.DataFrame(rows, columns=[
        "species", "drug", "model", "n_test", "n_test_R", "n_test_S", "auroc_presence",
        "auroc_embedding", "delta_embedding_vs_presence_point",
        "delta_route_vs_presence_point"])
    replay["split"] = "early_warning"
    replay["status"] = "OK"
    portrait = pd.DataFrame([
        {"cell_id": "fam_a|Escherichia_coli|ceftazidime", "species": "Escherichia coli",
         "drug": "ceftazidime", "holdout_family": "FAM-A", "n_vec_cell": 3, "n_test": 100,
         "n_test_R": 20, "n_test_S": 80, "auroc_presence": 0.55, "auroc_embedding": 0.80,
         "delta_auroc": 0.25, "delta_ci_lo": 0.05, "delta_ci_hi": 0.45, "credible_flip": True},
        {"cell_id": "fam_a|Escherichia_coli|ampicillin", "species": "Escherichia coli",
         "drug": "ampicillin", "holdout_family": "FAM-A", "n_vec_cell": 5, "n_test": 100,
         "n_test_R": 20, "n_test_S": 80, "auroc_presence": 0.45, "auroc_embedding": 0.40,
         "delta_auroc": -0.05, "delta_ci_lo": -0.25, "delta_ci_hi": 0.15,
         "credible_flip": False},
        {"cell_id": "amg|Klebsiella_pneumoniae|tobramycin", "species": "Klebsiella pneumoniae",
         "drug": "tobramycin", "holdout_family": "aac", "n_vec_cell": 2, "n_test": 50,
         "n_test_R": 10, "n_test_S": 40, "auroc_presence": 0.30, "auroc_embedding": 0.50,
         "delta_auroc": 0.20, "delta_ci_lo": 0.01, "delta_ci_hi": 0.39, "credible_flip": True},
    ])
    return op, replay, portrait


def self_check() -> str:
    # rank / spearman on hand-checkable vectors
    assert rank_average([3, 1, 2]).tolist() == [3.0, 1.0, 2.0]
    assert rank_average([2, 2, 1]).tolist() == [2.5, 2.5, 1.0]
    assert abs(spearman([1, 2, 3, 4], [1, 2, 3, 4]) - 1.0) < 1e-12
    assert abs(spearman([1, 2, 3, 4], [4, 3, 2, 1]) + 1.0) < 1e-12
    assert np.isnan(spearman([1, 1, 1], [1, 2, 3]))
    lo, hi, nb = bootstrap_ci([1, 2, 3, 4, 5, 6], [1, 2, 3, 4, 5, 6], n_boot=200, seed=7)
    assert nb > 0 and lo <= 1.0 and hi >= 0.5
    assert abs(jaccard({1, 2}, {2, 3}) - 1 / 3) < 1e-12
    assert np.isnan(jaccard(set(), set()))

    # verdict branches
    assert classify_linkage(0.75, -0.8, -0.9, -0.6, 0.7, 0.5, 0.9) == "linked"
    assert classify_linkage(0.10, -0.05, -0.4, 0.3, 0.10, -0.3, 0.4) == "not_linked"
    assert classify_linkage(0.33, -0.47, -0.81, 0.05, 0.20, -0.32, 0.69) == "partial"

    # synthetic end-to-end
    op, replay, portrait = synthetic_tables()
    knee = knee_cells_from_op(op)
    assert len(knee) == 3
    cells = routable_cells(replay)
    assert len(cells) == 6
    cells = merge_b_features(cells, portrait)
    assert cells.loc[cells["drug"] == "ceftazidime", "b_flips_n"].iloc[0] == 1
    assert np.isnan(cells.loc[cells["drug"] == "meropenem", "b_presence_med"].iloc[0])
    cells.attrs["portrait"] = portrait
    cells.attrs["species"] = ["Escherichia coli"]
    agg = drug_aggregate(cells)
    assert agg.loc["ceftazidime", "c_n_models"] == 2
    rows = build_cell_overlap(cells, portrait, set(knee), portrait[portrait["credible_flip"]],
                             ["Escherichia coli"])
    types = [r["record_type"] for r in rows]
    assert types.count("knee_cell") == len(knee)
    assert types.count("b_flip_cell") == 2
    axis_n = len(set(replay["drug"]))
    assert types.count("drug_axis") == axis_n
    codes = {r["unit_id"]: r["match_code"] for r in rows}
    assert codes["amg|Klebsiella_pneumoniae|tobramycin"] == "species_out_of_c_scope"
    assert codes["fam_a|Escherichia_coli|ceftazidime"] == "drug_in_knee"
    corr = build_rank_correlation(cells, agg)
    assert len(corr) == 16
    assert all("rho" in r for r in corr)
    s = summarize(cells, portrait, set(knee), portrait[portrait["credible_flip"]], agg, corr)
    assert s["knee_cells_on_flip_drug"] + s["knee_cells_off_flip_drug"] == len(knee)
    assert 0.0 <= s["jaccard_drug"] <= 1.0
    s["rho"] = {rho_key(r): r for r in corr}
    # report builder must run and quote the verdict
    ctx = {"summary": s, "corr": corr, "cells": cells, "agg": agg, "portrait": portrait,
           "flips": portrait[portrait["credible_flip"]], "knee": set(knee),
           "verdict": "partial", "generated_at": "1970-01-01T00:00:00+00:00",
           "inputs_sha": {}}
    text = build_report(ctx)
    assert "部分扣合" in text and "## 9." in text
    assert "-0.816" not in text  # synthetic numbers, not the frozen ones
    return "SELF-CHECK OK"


# --------------------------------------------------------------------------
# cli
# --------------------------------------------------------------------------
def _input_files() -> dict[str, Path]:
    return {name: REPO / name for name in (OP_FILE, REPLAY_FILE, PORTRAIT_FILE)}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="knee x V>=2 cross-check")
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--self-check", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)

    if args.self_check:
        print(self_check())
        return 0

    generated_at = datetime.now(timezone.utc).isoformat(timespec="seconds")
    if args.dry_run:
        op, replay, portrait = synthetic_tables()
        if args.out is not None:
            out_dir = _guard_out_dir(args.out)
        else:
            tmp = Path(tempfile.mkdtemp(prefix="knee_v2_crosscheck_dryrun_"))
            out_dir = _guard_out_dir(tmp / "out")
        out_dir, verdict = assemble(op, replay, portrait, out_dir, dry_run=True,
                                    inputs={k: "" for k in (OP_FILE, REPLAY_FILE,
                                                            PORTRAIT_FILE)},
                                    generated_at="1970-01-01T00:00:00+00:00")
        print(f"DRY-RUN OK out={out_dir} verdict={verdict}")
        return 0

    paths = _input_files()
    for name, path in paths.items():
        if not path.is_file():
            raise SystemExit(f"missing input {name}; regenerate the upstream product first")
    op = pd.read_csv(paths[OP_FILE])
    replay = pd.read_csv(paths[REPLAY_FILE])
    portrait = pd.read_csv(paths[PORTRAIT_FILE])
    inputs_sha = {name: sha256_file(path) for name, path in paths.items()}
    out_dir, verdict = assemble(op, replay, portrait, _guard_out_dir(args.out or ALLOWED_OUT),
                               dry_run=False, inputs=inputs_sha, generated_at=generated_at)
    print(f"WROTE {out_dir} verdict={verdict}")
    return 0


if __name__ == "__main__":
    sys.exit(main())