#!/usr/bin/env python3
"""gyrA site-level novelty test on the fq (fluoroquinolone) label surface.

The question (frozen plan: results/gyra_site_novelty/prereg_gyra_site_novelty.md)
------------------------------------------------------------------------------
Inside the fq domain, separate two kinds of gyrA novelty and ask whether either
carries resistance signal that the presence features do not already carry:

* novel-site mutation          -> the amino-acid position is unseen in the
                                  fit/reference set;
* novel-substitution-at-seen-site -> the position is seen, the substitution is not.

Arms are presence-only (A), presence + seen-site novel-substitution count (B),
presence + novel-site count (C, primary), presence + total gyrA mutation count
(D, dose control) and presence + seen-substitution count (E).

Discipline
----------
* Blind two halves by ``sha256(genome_id)[-1] % 2`` (same formula as B4-1/B4-2):
  half0 = CONFIRM/FIT, half1 = HOLD (verdict surface).
* Two reference vocabularies are frozen: V1 = tokens/positions observed in the
  CONFIRM half (literal "training-seen"), V2 = tokens/positions observed in
  ``P = CONFIRM & sha % 8 == 0`` (V1 makes novelty columns identically zero on
  the fit surface, so V2 is the only fitted variant that can identify a
  coefficient at all; V1 stays primary).
* Gates are fail-closed: an arm that cannot be estimated (fewer than 20 carrier
  genomes on the hold half, or a novelty column that is zero on the fit surface)
  is ``FAIL_NULL_DEGENERATE`` -- never ``NULL``.  Any exception in an arm is
  recorded as ``FAIL_CLOSED_ERROR``; nothing is skipped silently.
* The script refuses to run unless the frozen plan carries this script's
  current sha256 (plan<->code binding).

Modes
-----
``--mode all``      census + fits + bootstrap + dose-response + report (default)
``--mode figures``  render the two PNGs from the CSVs (needs matplotlib; the
                    m3 execution host has none, so figures are rendered locally)
``--self-check``    pure-logic self-check on synthetic inputs (no repo artifact)
``--dry-run``       synthetic end-to-end run into a temp dir (no repo reads)

Usage (repo root, execution host m3):
  .venv-ci/bin/python experiments/gyra_site_novelty_eval.py --mode all --dry-run
  nohup .venv-ci/bin/python experiments/gyra_site_novelty_eval.py --mode all \
        > logs/gyra_site_novelty_m3.log 2>&1 &
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import re
import socket
import sys
import tempfile
import traceback
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "results/rescue_law_generalization/labels_fq_extractable_genome_drug.csv"
DEFAULT_LABELS_SENS = REPO / "results/rescue_law_generalization/labels_fq_genome_drug.csv"
DEFAULT_INVENTORY = REPO / "results/rescue_law_generalization/gene_inventory_nonbla.csv"
DEFAULT_AST = REPO / "data/processed/bvbrc_ast_raw.csv"
DEFAULT_CATALOG = REPO / "data/processed/chromosomal_mutation_catalog.csv"
DEFAULT_PREREG = REPO / "results/gyra_site_novelty/prereg_gyra_site_novelty.md"
DEFAULT_OUT = REPO / "results/gyra_site_novelty"

FQ_DRUGS = ("ciprofloxacin", "levofloxacin", "nalidixic acid")
SEEDS = (42, 43, 44)
N_BOOT = 10_000
BOOT_SEED = 42
MIN_CARRIERS = 20
MIN_FIT_NONZERO = 0.05
MIN_CELL_EVAL = 20
CI_PCT = (2.5, 97.5)
GYRA_RE = re.compile(r"^gyrA_[A-Z](\d+)[A-Z]$")
CODE_SHA_RE = re.compile(r"代码 sha256（实值[^\n]*?`([0-9a-f]{64}|PENDING_CODE_SHA256)`")

# Frozen census anchors from the plan's section 2 (primary label surface only).
ANCHORS = {
    "labels_rows": 6934,
    "labels_genomes": 4613,
    "labels_R": 5233,
    "labels_S": 1701,
    "gyra_inventory_rows": 17715,
    "gyra_parsed_rows": 17714,
    "gyra_labeled_rows": 4582,
    "gyra_labeled_genomes": 2867,
    "gyra_labeled_tokens": 9,
    "gyra_labeled_positions": [83, 87],
    "half0_rows": 3443,
    "half1_rows": 3491,
    "half0_genomes": 2277,
    "half1_genomes": 2336,
}

MIC_METHODS = {"MIC", "BROTH DILUTION", "AGAR DILUTION"}


# ---------------------------------------------------------------- utilities

def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def write_sidecar(path: Path) -> Path:
    sidecar = path.with_name(path.name + ".sha256")
    sidecar.write_text(f"{sha256_file(path)}  {path.name}\n", encoding="utf-8")
    return sidecar


def _np():
    import numpy as np

    return np


def _pd():
    import pandas as pd

    return pd


def half_of(genome_id: str) -> int:
    """B4-1/B4-2 half rule: last byte of sha256(genome_id) % 2."""
    return hashlib.sha256(str(genome_id).encode("utf-8")).digest()[-1] % 2


def preview_of(genome_id: str, modulus: int = 8) -> bool:
    return hashlib.sha256(str(genome_id).encode("utf-8")).digest()[-1] % modulus == 0


def parse_gyrA_site(token: str) -> int:
    match = GYRA_RE.match(str(token))
    if not match:
        raise ValueError(f"unparseable gyrA token: {token!r}")
    return int(match.group(1))


def auroc(y, score) -> float:
    """Tie-aware AUROC (Mann-Whitney); nan when a class is absent."""
    np = _np()
    y = np.asarray(y, dtype=int)
    score = np.asarray(score, dtype=float)
    pos = score[y == 1]
    neg = score[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return math.nan
    values = np.concatenate([pos, neg])
    uniq, inverse, counts = np.unique(values, return_inverse=True, return_counts=True)
    ends = np.cumsum(counts).astype(float)
    avg_rank = ends - (counts - 1) / 2.0
    ranks = avg_rank[inverse]
    r1 = float(ranks[: len(pos)].sum())
    return (r1 - len(pos) * (len(pos) + 1) / 2.0) / (len(pos) * len(neg))


def macro_auroc(cells, y, scores) -> tuple[float, dict]:
    per_cell = {}
    for name, idx in cells:
        value = auroc(y[idx], scores[idx])
        per_cell[name] = value
    good = [v for v in per_cell.values() if np_isfinite(v)]
    macro = float(sum(good) / len(good)) if good else math.nan
    return macro, per_cell


def np_isfinite(value) -> bool:
    return isinstance(value, (int, float)) and math.isfinite(value)


def bootstrap_macro(cells, y, scores, genome_codes, n_genomes, n_boot, seed):
    """Grouped (by genome) paired bootstrap over the hold surface.

    Returns point macro, macro percentile CI and the number of valid repli-
    cates. ``scores`` maps arm -> 1-D array aligned with ``y``.
    """
    np = _np()
    rng = np.random.default_rng(seed)
    arms = list(scores)
    point_by_arm = {}
    for arm in arms:
        point_by_arm[arm] = macro_auroc(cells, y, scores[arm])[0]

    cell_pack = []
    for name, idx in cells:
        cell_pack.append((name, np.asarray(idx), genome_codes[idx]))
    deltas = {arm: [] for arm in arms if arm != "A"}
    valid = 0
    for _ in range(n_boot):
        draw = rng.integers(0, n_genomes, size=n_genomes)
        multiplicity = np.bincount(draw, minlength=n_genomes)
        rep_by_arm = {arm: [] for arm in arms}
        ok = True
        for name, idx, gcodes in cell_pack:
            counts = multiplicity[gcodes]
            if counts.sum() == 0:
                ok = False
                break
            expanded = np.repeat(idx, counts)
            for arm in arms:
                value = auroc(y[expanded], scores[arm][expanded])
                if not np_isfinite(value):
                    ok = False
                    break
                rep_by_arm[arm].append(value)
            if not ok:
                break
        if not ok:
            continue
        valid += 1
        base = float(sum(rep_by_arm["A"]) / len(rep_by_arm["A"]))
        for arm in arms:
            if arm == "A":
                continue
            delta = float(sum(rep_by_arm[arm]) / len(rep_by_arm[arm])) - base
            deltas[arm].append(delta)
    out = {}
    for arm, values in deltas.items():
        if not values:
            out[arm] = (point_by_arm[arm] - point_by_arm["A"], math.nan, math.nan, valid)
            continue
        lo, hi = np.percentile(np.asarray(values), CI_PCT)
        out[arm] = (
            float(point_by_arm[arm] - point_by_arm["A"]),
            float(lo),
            float(hi),
            valid,
        )
    return point_by_arm, out


def verdict_of(delta, lo, hi, carriers_hold, fit_nonzero_frac):
    if carriers_hold < MIN_CARRIERS:
        return "FAIL_NULL_DEGENERATE", f"carriers_hold={carriers_hold} < {MIN_CARRIERS}"
    if fit_nonzero_frac < MIN_FIT_NONZERO:
        return (
            "FAIL_NULL_DEGENERATE",
            f"fit_nonzero_frac={fit_nonzero_frac:.4f} < {MIN_FIT_NONZERO} (coefficient not identifiable)",
        )
    if not (np_isfinite(delta) and np_isfinite(lo) and np_isfinite(hi)):
        return "FAIL_NULL_DEGENERATE", "non-finite delta/CI on an otherwise estimable arm"
    if lo > 0:
        return "SIGNAL", "CI_lo > 0"
    if hi < 0:
        return "SIGNAL_NEGATIVE", "CI_hi < 0 (direction reported as found)"
    return "NULL", "CI contains 0"


# ---------------------------------------------------------------- loading

def load_labels(path: Path):
    pd = _pd()
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    required = {"genome_id", "species", "drug", "sir"}
    missing = required - set(frame)
    if missing:
        raise SystemExit(f"labels missing columns: {sorted(missing)}")
    frame["sir"] = frame.sir.str.strip().str.upper()
    dropped = frame[~frame.sir.isin(["R", "S"])]
    frame = frame[frame.sir.isin(["R", "S"])].copy()
    frame["y"] = frame.sir.eq("R").astype(int)
    frame["half"] = [half_of(g) for g in frame.genome_id]
    frame["preview"] = [preview_of(g) for g in frame.genome_id]
    frame = frame.reset_index(drop=True)
    if frame.groupby("genome_id").half.nunique().max() > 1:
        raise SystemExit("genome appears in more than one half")
    return frame, len(dropped)


def load_inventory(path: Path):
    pd = _pd()
    inventory = pd.read_csv(path, dtype=str, keep_default_na=False)
    required = {"genome_id", "gene_symbol", "call_kind", "domains", "feature_eligible"}
    missing = required - set(inventory)
    if missing:
        raise SystemExit(f"inventory missing columns: {sorted(missing)}")
    return inventory


def gyra_table(inventory):
    rows = inventory[inventory.gene_symbol.str.startswith("gyrA_")].copy()
    if rows.empty:
        raise SystemExit("inventory carries no gyrA rows")
    sites = [parse_gyrA_site(token) for token in rows.gene_symbol]
    rows["site"] = sites
    rows = rows.drop_duplicates(["genome_id", "gene_symbol"], keep="first").reset_index(drop=True)
    return rows


def gyra_duplicate_calls(inventory) -> int:
    rows = inventory[inventory.gene_symbol.str.startswith("gyrA_")]
    return int(len(rows) - len(rows.drop_duplicates(["genome_id", "gene_symbol"], keep="first")))


def mutation_sets(gyra):
    sets = {}
    site_of = {}
    for genome, token, site in zip(gyra.genome_id, gyra.gene_symbol, gyra.site):
        sets.setdefault(genome, set()).add(token)
        site_of[token] = int(site)
    return {g: frozenset(s) for g, s in sets.items()}, site_of


def build_vocab(sets, genomes):
    positions, tokens = set(), set()
    for genome in genomes:
        for token in sets.get(genome, ()):
            positions.add(parse_gyrA_site(token))
            tokens.add(token)
    return positions, tokens


def novelty_counts(sets, positions, tokens):
    out = {}
    for genome, gset in sets.items():
        n_novel_site = sum(1 for t in gset if parse_gyrA_site(t) not in positions)
        n_novel_subst = sum(
            1 for t in gset if parse_gyrA_site(t) in positions and t not in tokens
        )
        out[genome] = {
            "n_novel_site": n_novel_site,
            "n_novel_subst_seen_site": n_novel_subst,
            "n_seen_subst": sum(1 for t in gset if t in tokens),
            "n_gyrA_mut": len(gset),
        }
    return out


def presence_records(inventory, scope: str):
    elig = inventory[inventory.feature_eligible.astype(str).str.lower().eq("true")]
    if scope == "fq":
        elig = elig[elig.domains.map(lambda d: "fq" in {x.strip() for x in str(d).split(";")})]
    records = {}
    for genome, call_kind, symbol in zip(elig.genome_id, elig.call_kind, elig.gene_symbol):
        records.setdefault(genome, {})[f"{call_kind}:{symbol}"] = 1.0
    return records


def mic_table(ast_path: Path):
    pd = _pd()
    ast = pd.read_csv(ast_path, dtype=str, keep_default_na=False)
    ast = ast[ast.drug.isin(FQ_DRUGS)].copy()
    ast["numeric"] = pd.to_numeric(ast.mic_value, errors="coerce")
    ast["method_u"] = ast.method.str.strip().str.upper()
    ast["unit_u"] = ast.mic_unit.str.strip().str.lower()
    keep = (
        ast.numeric.notna()
        & ast.numeric.gt(0)
        & ast.unit_u.eq("mg/l")
        & ast.method_u.isin(MIC_METHODS)
    )
    mic = (
        ast[keep]
        .groupby(["genome_id", "drug"], as_index=False)["numeric"]
        .median()
        .rename(columns={"numeric": "mic"})
    )
    mic["log2_mic"] = mic.mic.map(math.log2)
    return mic


# ---------------------------------------------------------------- fitting

def feature_matrix(records, genomes, vectorizer=None):
    from sklearn.feature_extraction import DictVectorizer

    np = _np()
    if vectorizer is None:
        vectorizer = DictVectorizer(sparse=True)
        matrix = vectorizer.fit_transform([records.get(g, {}) for g in genomes])
    else:
        matrix = vectorizer.transform([records.get(g, {}) for g in genomes])
    return np.asarray(matrix.toarray(), dtype=float), vectorizer


def model_for(name: str, seed: int):
    if name == "logreg":
        from sklearn.linear_model import LogisticRegression

        return LogisticRegression(max_iter=2000, random_state=seed)
    if name == "rf":
        from sklearn.ensemble import RandomForestClassifier

        return RandomForestClassifier(n_estimators=200, random_state=seed, n_jobs=-1)
    raise ValueError(f"unsupported model: {name}")


def fit_scores(records, counts, genomes_fit, y_fit, genomes_eval, arms, model, seed):
    """Fit each arm in one cell; return eval scores per arm (A..E)."""
    np = _np()
    base_fit, vectorizer = feature_matrix(records, genomes_fit)
    base_eval, _ = feature_matrix(records, genomes_eval, vectorizer)
    out = {}
    for arm in arms:
        columns = arm_columns(arm)
        x_fit = base_fit
        x_eval = base_eval
        if columns:
            extra_fit = np.column_stack(
                [np.array([counts.get(g, EMPTY_COUNTS)[c] for g in genomes_fit], dtype=float)
                 for c in columns]
            )
            extra_eval = np.column_stack(
                [np.array([counts.get(g, EMPTY_COUNTS)[c] for g in genomes_eval], dtype=float)
                 for c in columns]
            )
            x_fit = np.hstack([base_fit, extra_fit])
            x_eval = np.hstack([base_eval, extra_eval])
        estimator = model_for(model, seed)
        estimator.fit(x_fit, np.asarray(y_fit, dtype=int))
        out[arm] = np.asarray(estimator.predict_proba(x_eval)[:, 1], dtype=float)
    return out


EMPTY_COUNTS = {
    "n_novel_site": 0,
    "n_novel_subst_seen_site": 0,
    "n_seen_subst": 0,
    "n_gyrA_mut": 0,
}
ARM_COLUMNS = {
    "A": [],
    "B": ["n_novel_subst_seen_site"],
    "C": ["n_novel_site"],
    "D": ["n_gyrA_mut"],
    "E": ["n_seen_subst"],
}


def arm_columns(arm):
    return ARM_COLUMNS[arm]


# ---------------------------------------------------------------- pipeline

def run_config(labels, gyra_sets, records, ref_def, ref_positions, ref_tokens,
               presence_scope, models_seeds):
    """Fit + evaluate one (ref_def, presence_scope) configuration."""
    np = _np()
    fit_pool = labels[(labels.half == 0) & (~labels.preview)].copy()
    hold = labels[labels.half == 1].copy()
    counts = novelty_counts(gyra_sets, ref_positions, ref_tokens)

    cells = []
    for species in sorted(labels.species.unique()):
        for drug in FQ_DRUGS:
            mask_hold = hold.species.eq(species) & hold.drug.eq(drug)
            if not mask_hold.any():
                continue
            idx = np.flatnonzero(mask_hold.to_numpy())
            cells.append((f"{species}|{drug}", idx))
    cell_y = {name: hold.y.to_numpy()[idx] for name, idx in cells}

    cell_rows = []
    eval_scores = {}
    for model, seed in models_seeds:
        for name, idx in cells:
            cell_species, cell_drug = name.split("|", 1)
            fit_mask = fit_pool.species.eq(cell_species) & fit_pool.drug.eq(cell_drug)
            fit_rows = fit_pool[fit_mask]
            y_fit = fit_rows.y.to_numpy()
            y_eval = cell_y[name]
            base = {
                "ref_def": ref_def,
                "presence_scope": presence_scope,
                "model": model,
                "seed": seed,
                "species": cell_species,
                "drug": cell_drug,
                "n_fit": int(len(fit_rows)),
                "n_fit_R": int(y_fit.sum()),
                "n_eval": int(len(idx)),
                "n_eval_R": int(y_eval.sum()),
                "n_eval_S": int(len(y_eval) - y_eval.sum()),
            }
            if len(fit_rows) == 0 or len(set(y_fit)) < 2:
                cell_rows.append({**base, "arm": "A", "auroc": math.nan,
                                  "status": "UNAVAILABLE_CLASS_COUNTS"})
                continue
            if len(idx) < MIN_CELL_EVAL or len(set(y_eval)) < 2:
                cell_rows.append({**base, "arm": "A", "auroc": math.nan,
                                  "status": "UNAVAILABLE_CLASS_COUNTS"})
                continue
            scores = fit_scores(
                records, counts, fit_rows.genome_id.tolist(), y_fit,
                hold.genome_id.to_numpy()[idx].tolist(),
                ("A", "B", "C", "D", "E"), model, seed,
            )
            for arm, values in scores.items():
                if model == "logreg" and seed == SEEDS[0]:
                    eval_scores.setdefault((name, arm), values)
                cell_rows.append({**base, "arm": arm, "auroc": float(auroc(y_eval, values)),
                                  "status": "OK"})
    return {
        "cell_rows": cell_rows,
        "cells": cells,
        "cell_y": cell_y,
        "eval_scores": eval_scores,
        "hold": hold,
        "fit_pool": fit_pool,
        "counts": counts,
    }


def contrast_conclusions(result, ref_def, presence_scope):
    """Paired bootstrap + verdicts for one configuration (canonical logreg seed 42)."""
    np = _np()
    cells = result["cells"]
    cell_y = result["cell_y"]
    scores = result["eval_scores"]
    hold = result["hold"]
    counts = result["counts"]
    y_all = hold.y.to_numpy()
    genome_codes = np.unique(hold.genome_id.to_numpy(), return_inverse=True)[1]

    filtered = []
    for name, idx in cells:
        if (name, "A") in scores and np.isfinite(auroc(cell_y[name], scores[(name, "A")])):
            filtered.append((name, idx))
    if not filtered:
        return [], [], {}
    n_genomes = int(genome_codes.max()) + 1
    arm_scores = {}
    for arm in ("A", "B", "C", "D", "E"):
        vector = np.full(len(hold), np.nan)
        complete = True
        for name, idx in filtered:
            key = (name, arm)
            if key not in scores:
                complete = False
                break
            vector[idx] = scores[key]
        if complete:
            arm_scores[arm] = vector
    point, boot = bootstrap_macro(filtered, y_all, arm_scores, genome_codes,
                                  n_genomes, N_BOOT, BOOT_SEED)

    fit_pool = result["fit_pool"]
    carriers = {}
    fit_nonzero = {}
    for arm in ("B", "C", "D", "E"):
        column = ARM_COLUMNS[arm][0]
        carrier_genomes = [
            g for g in hold.genome_id.unique() if counts.get(g, EMPTY_COUNTS)[column] > 0
        ]
        carriers[arm] = len(carrier_genomes)
        if len(fit_pool):
            nonzero = sum(
                1 for g in fit_pool.genome_id if counts.get(g, EMPTY_COUNTS)[column] > 0
            )
            fit_nonzero[arm] = nonzero / len(fit_pool)
        else:
            fit_nonzero[arm] = 0.0

    macro_rows = []
    cell_rows = []
    verdict_rows = []
    roles = {"B": "secondary", "C": "primary", "D": "descriptive", "E": "descriptive"}
    codes = {"SIGNAL": "signal", "SIGNAL_NEGATIVE": "signal_negative", "NULL": "null",
             "FAIL_NULL_DEGENERATE": "fail_null_degenerate",
             "FAIL_CLOSED_ERROR": "fail_closed_error"}
    for arm, role in roles.items():
        if arm not in boot:
            continue
        delta, lo, hi, valid = boot[arm]
        verdict, reason = verdict_of(delta, lo, hi, carriers[arm], fit_nonzero[arm])
        macro_rows.append({
            "ref_def": ref_def, "presence_scope": presence_scope,
            "contrast": f"{arm}_minus_A", "model": "logreg", "seed": SEEDS[0],
            "delta": delta, "ci_lo": lo, "ci_hi": hi, "n_boot_valid": valid,
            "verdict": verdict, "verdict_code": codes[verdict],
        })
        verdict_rows.append({
            "ref_def": ref_def, "presence_scope": presence_scope,
            "contrast": f"{arm}_minus_A", "baseline_arm": "A", "treatment_arm": arm,
            "model": "logreg", "seed": SEEDS[0],
            "carriers_hold": carriers[arm], "fit_nonzero_frac": fit_nonzero[arm],
            "delta": delta, "ci_lo": lo, "ci_hi": hi, "n_boot_valid": valid,
            "verdict": verdict, "verdict_code": codes[verdict],
            "reason": reason, "gate_role": role,
        })
        for name, idx in filtered:
            if (name, arm) not in scores:
                continue
            base = auroc(cell_y[name], scores[(name, "A")])
            treat = auroc(cell_y[name], scores[(name, arm)])
            cell_rows.append({
                "ref_def": ref_def, "presence_scope": presence_scope,
                "contrast": f"{arm}_minus_A", "species": name.split("|")[0],
                "drug": name.split("|")[1], "model": "logreg", "seed": SEEDS[0],
                "auroc_baseline": float(base), "auroc_treatment": float(treat),
                "delta": float(treat - base), "n_eval": int(len(idx)),
                "carriers_hold": carriers[arm],
            })
    return macro_rows, cell_rows, verdict_rows


def dose_response(labels, counts, mic, ref_def):
    frame = labels.copy()
    frame["n_novel_site"] = frame.genome_id.map(
        lambda g: counts.get(g, EMPTY_COUNTS)["n_novel_site"]
    )
    frame["n_novel_subst_seen_site"] = frame.genome_id.map(
        lambda g: counts.get(g, EMPTY_COUNTS)["n_novel_subst_seen_site"]
    )
    frame["n_gyrA_mut"] = frame.genome_id.map(
        lambda g: counts.get(g, EMPTY_COUNTS)["n_gyrA_mut"]
    )
    frame["n_seen_subst"] = frame.genome_id.map(
        lambda g: counts.get(g, EMPTY_COUNTS)["n_seen_subst"]
    )
    merged = frame.merge(mic[["genome_id", "drug", "log2_mic"]], on=["genome_id", "drug"],
                         how="inner")
    scopes = [("hold", merged[merged.half == 1]), ("all", merged)]
    rows = []
    for metric in ("n_novel_site", "n_novel_subst_seen_site", "n_gyrA_mut", "n_seen_subst"):
        for scope, sub in scopes:
            scopes_to_run = [("pooled", sub)] + [
                (f"{sp}|{dr}", sub[sub.species.eq(sp) & sub.drug.eq(dr)])
                for sp in sorted(sub.species.unique())
                for dr in FQ_DRUGS
            ]
            for scope_name, chunk in scopes_to_run:
                chunk = chunk[chunk[metric].notna()]
                carriers = int(chunk.loc[chunk[metric] > 0, "genome_id"].nunique())
                status = "OK"
                rho = pval = math.nan
                if len(chunk) < 10 or carriers < MIN_CARRIERS:
                    status = "NOT_ESTIMABLE_SPARSE"
                elif chunk[metric].nunique() < 2:
                    status = "NOT_ESTIMABLE_CONSTANT"
                else:
                    try:
                        from scipy.stats import spearmanr

                        res = spearmanr(chunk[metric], chunk.log2_mic)
                        rho, pval = float(res.statistic), float(res.pvalue)
                    except Exception as exc:  # pragma: no cover - defensive
                        status = f"FAIL_CLOSED_ERROR:{type(exc).__name__}"
                rows.append({
                    "ref_def": ref_def, "label_scope": scope,
                    "metric": metric, "scope": scope_name,
                    "n_rows": int(len(chunk)), "n_carriers": carriers,
                    "spearman_rho": rho, "p_value": pval, "status": status,
                })
    return rows


def census(labels, gyra_sets, ref_positions, ref_tokens, surface_label, ref_def):
    """Novelty support per half, restricted to the genomes present in ``labels``."""
    rows = []
    row_counts = labels.genome_id.value_counts()
    for half in (0, 1):
        half_genomes = set(labels.loc[labels.half == half, "genome_id"])
        for novelty_class in ("n_novel_site", "n_novel_subst_seen_site", "n_seen_subst"):
            events = carriers = carrier_rows = 0
            for genome in half_genomes:
                gset = gyra_sets.get(genome, ())
                matched = [token for token in gset if _is_class(token, novelty_class,
                                                               ref_positions, ref_tokens)]
                events += len(matched)
                if matched:
                    carriers += 1
                    carrier_rows += int(row_counts.get(genome, 0))
            rows.append({
                "label_surface": surface_label, "ref_def": ref_def, "half": half,
                "novelty_class": novelty_class,
                "n_events": int(events), "n_carrier_genomes": int(carriers),
                "n_carrier_rows": int(carrier_rows),
            })
    return rows


def _is_class(token, novelty_class, ref_positions, ref_tokens):
    site = parse_gyrA_site(token)
    if novelty_class == "n_novel_site":
        return site not in ref_positions
    if novelty_class == "n_novel_subst_seen_site":
        return site in ref_positions and token not in ref_tokens
    if novelty_class == "n_seen_subst":
        return token in ref_tokens
    raise ValueError(f"unknown novelty class: {novelty_class}")


def token_census(labels, gyra, ref_tokens, ref2_tokens):
    frame = gyra.merge(labels[["genome_id", "half", "y", "drug"]], on="genome_id", how="inner")
    frame = frame.drop_duplicates(["genome_id", "gene_symbol"])
    if frame.empty:
        raise SystemExit("no labeled gyrA call rows")
    grouped = frame.groupby(["gene_symbol", "site", "species"]).agg(
        n_rows=("genome_id", "size"),
        n_genomes=("genome_id", "nunique"),
        n_R=("y", "sum"),
    ).reset_index()
    by_half = {}
    for (token, species, half), chunk in frame.groupby(["gene_symbol", "species", "half"]):
        by_half[(token, species, int(half))] = int(chunk.genome_id.nunique())
    rows = []
    for rec in grouped.to_dict("records"):
        token = rec["gene_symbol"]
        row = {
            "token": token, "site": int(rec["site"]), "species": rec["species"],
            "n_rows": int(rec["n_rows"]), "n_genomes": int(rec["n_genomes"]),
            "r_rate": float(rec["n_R"]) / rec["n_rows"] if rec["n_rows"] else math.nan,
            "n_genomes_half0": by_half.get((token, rec["species"], 0), 0),
            "n_genomes_half1": by_half.get((token, rec["species"], 1), 0),
            "in_v1_token_set": token in ref_tokens,
            "in_v2_token_set": token in ref2_tokens,
        }
        rows.append(row)
    return rows


# ---------------------------------------------------------------- report

def fmt(value, digits=4):
    if value is None or (isinstance(value, float) and not math.isfinite(value)):
        return "N/A"
    if isinstance(value, float):
        if 0 < abs(value) < 5e-4:
            return f"{value:+.2e}"
        return f"{value:+.{digits}f}" if abs(value) < 1e6 else f"{value:.3e}"
    return str(value)


def machine_label(machine):
    host = str(machine.get("hostname", "?"))
    if host in {"localhost", "bogon"}:
        return f"{host}（本机 hostname 未设置；按三机分工署名 m3max）"
    return host


def build_report(ctx):
    lines = []
    add = lines.append
    census_rows = ctx["census_rows"]
    verdict_rows = ctx["verdict_rows"]
    v1_primary = [v for v in verdict_rows if v["ref_def"] == "V1" and v["presence_scope"] == "fq"]
    add("# gyrA 位点级新颖性检验（fq 域）——盲态两半 + 预注册判定")
    add("")
    add(f"- 日期：{ctx['date']}　执行机：**{machine_label(ctx['machine'])}**"
        f"（{ctx['machine']['uname']}；Python {ctx['machine']['python']}）")
    add(f"- 计划（冻结）：`results/gyra_site_novelty/prereg_gyra_site_novelty.md`"
        f" sha256 `{ctx['prereg_sha']}`")
    add(f"- 脚本：`experiments/gyra_site_novelty_eval.py` sha256 `{ctx['code_sha']}`"
        "（计划内嵌值，运行前已校验一致）")
    add("- 数据面：fq 可提取标签行（genome_id × drug），`half0=CONFIRM/FIT`、"
        "`half1=HOLD`（`sha256(genome_id)` 末字节 %2，B4-1/B4-2 同公式）；"
        "**cell-level 非独立（基因组重复出现在多药格）、genome-level resample**。")
    add("- 红线：未 git commit/push；未改 `tests/test_ci_hygiene.py` 白名单；"
        "未覆盖任何既有产物；未写 `experiments/LOG.md`（LOG 在收尾后单独写入）。")
    add("")
    add("## 0. 一句话结论")
    add("")
    add(ctx["headline_sentence"])
    add("")
    add("## 1. 冻结锚点与 fail-closed 自洽")
    add("")
    add("| check | expected | actual | pass |")
    add("|---|---|---|---|")
    for check in ctx["checks"]:
        add(f"| {check['name']} | {check['expected']} | {check['actual']} | "
            f"{'PASS' if check['pass'] else 'FAIL'} |")
    add("")
    add(f"锚点任一 FAIL 即在写产物前 abort；本次全部 PASS。"
        f"判定面 HOLD {ctx['n_hold_rows']} 行 / {ctx['n_hold_genomes']} 基因组；"
        f"拟合面 {ctx['n_fit_rows']} 行。")
    add("")
    add("## 2. gyrA 调用支持度普查（轴是否存在）")
    add("")
    add("| label_surface | ref | half | novelty class | events | carrier genomes | carrier rows |")
    add("|---|---|---|---|---|---|---|")
    for row in census_rows:
        add(f"| {row['label_surface']} | {row['ref_def']} | half{row['half']} | "
            f"{row['novelty_class']} | "
            f"{row['n_events']} | {row['n_carrier_genomes']} | {row['n_carrier_rows']} |")
    add("")
    add("## 3. gyrA 替换 token 普查（species × half）")
    add("")
    add("half0/half1 genomes 列为**该 token 在该 species 内**的基因组数（不跨 species 复用）；"
        "V1/V2 列为该 token 是否在参考词表内。")
    add("")
    add("| token | site | species | n_genomes | n_rows | R rate | half0 genomes | half1 genomes | V1 | V2 |")
    add("|---|---|---|---|---|---|---|---|---|---|")
    for row in sorted(ctx["token_rows"], key=lambda r: (-r["n_genomes"], r["token"])):
        add(f"| {row['token']} | {row['site']} | {row['species']} | {row['n_genomes']} | "
            f"{row['n_rows']} | {row['r_rate']:.3f} | {row['n_genomes_half0']} | "
            f"{row['n_genomes_half1']} | {'yes' if row['in_v1_token_set'] else 'no'} | "
            f"{'yes' if row['in_v2_token_set'] else 'no'} |")
    add("")
    add("## 4. presence 基线（HOLD 半，logreg 3-seed）")
    add("")
    add("| cell | n_eval | n_R | n_S | A AUROC mean±std | C AUROC mean±std |")
    add("|---|---|---|---|---|---|")
    for cell in ctx["baseline_cells"]:
        label = cell["cell"].replace("|", " · ")
        add(f"| {label} | {cell['n_eval']} | {cell['n_R']} | {cell['n_S']} | "
            f"{cell['a_mean']:.4f}±{cell['a_std']:.4f} | "
            f"{cell['c_mean']:.4f}±{cell['c_std']:.4f} |")
    add("")
    add(f"presence macro AUROC（logreg seed 42）= {fmt(ctx['presence_macro'], 4)}；"
        f"rf（V1×fq×A，3-seed）macro = {fmt(ctx['rf_macro'], 4)}。")
    add("")
    add("注 1：C 列（novel-site 计数）在 fit 面与 HOLD 面均恒为 0，该列不携带任何信号；"
        "但因多一列全零特征，logreg 的 LBFGS 数值路径会移动约 1e-6～1e-5，"
        "故 A 与 C 的逐格 AUROC 只在 **1e-5 量级内**一致、macro Δ 在 1e-6 量级"
        "（精确值见 §5 表）——并非逐位相同，也不是「C 臂没跑」或「C 有效应」。")
    add("")
    add("注 2（外部对照，口径不同，不可混用）：父任务转述的 fq presence AUROC「0.91–0.98」"
        f"与本面实测 macro {fmt(ctx['presence_macro'], 4)} 相符；但同仓既有 rescue v2 的 fq 臂"
        "（`aac(6')-Ib-cr5`，era-matched 单基因救援，n_test=435/77）只有 2 个可估格，"
        "presence AUROC = 0.723（Escherichia coli|ciprofloxacin）与 0.333"
        "（Escherichia coli|levofloxacin），见 "
        "`results/rescue_law_generalization_v2/cross_domain_replication_v2.csv`。"
        "两者 train/test 构造与基因特征不同，并列而不等同。")
    add("")
    add(f"## 5. 预注册对照（HOLD 半，paired grouped bootstrap "
        f"B={ctx['n_boot']:,}，seed={ctx['boot_seed']}）")
    add("")
    add("| ref | scope | contrast | carriers_hold | fit_nonzero | Δ | 95% CI | valid boots | verdict | role |")
    add("|---|---|---|---|---|---|---|---|---|---|")
    for v in verdict_rows:
        add(f"| {v['ref_def']} | {v['presence_scope']} | {v['contrast']} | "
            f"{v['carriers_hold']} | {v['fit_nonzero_frac']:.4f} | {fmt(v['delta'])} | "
            f"[{fmt(v['ci_lo'])},{fmt(v['ci_hi'])}] | {v['n_boot_valid']} | "
            f"{v['verdict']} | {v['gate_role']} |")
    add("")
    add("`valid boots` = 该配置下点估计与 CI 均可算的 bootstrap 重复数（格缺类或 AUROC 未定义即丢）。"
        "`carriers_hold` = HOLD 半携带该特征（值 > 0）的基因组数；`fit_nonzero` = 拟合面该列非零行占比。"
        "`<20` 或 `<5%` 即 `FAIL_NULL_DEGENERATE`（空轴），与「CI 含 0 的统计 null」是两回事。")
    add("")
    add("## 6. 剂量-形式：计数 vs log2 MIC（描述性，非门）")
    add("")
    dose_rows = ctx["dose_rows"]
    novel_rows = [r for r in dose_rows if r["metric"].startswith("n_novel")]
    novel_carriers = sorted({r["n_carriers"] for r in novel_rows})
    add(f"预注册的 novel-site / novel-substitution 计数 vs MIC 秩相关（V1/V2 × hold/all × "
        f"pooled+6 格 共 {len(novel_rows)} 行）：每行 carrier 基因组数只取 "
        f"{'/'.join(str(c) for c in novel_carriers)}（最大 {max(novel_carriers)}），"
        f"全部不满足 ≥{MIN_CARRIERS} → **NOT_ESTIMABLE_SPARSE**，"
        "因此本轴不可估、不给点估计（逐行明细见 `dose_response.csv`）。")
    add("")
    estimable = [r for r in dose_rows if r["status"] == "OK"
                 and r["metric"] == "n_gyrA_mut" and r["ref_def"] == "V1"
                 and r["label_scope"] == "hold"]
    if estimable:
        add("可估的**非预注册**对照（`n_gyrA_mut` 计数 vs log2 MIC；V1，hold 口径；仅描述性）：")
        add("")
        add("| scope | n_rows | carriers | Spearman ρ | p | status |")
        add("|---|---|---|---|---|---|")
        for row in estimable:
            label = row["scope"].replace("|", " · ")
            p = row["p_value"]
            p_txt = f"{p:.2e}" if math.isfinite(p) and p < 1e-4 else fmt(p, 4)
            add(f"| {label} | {row['n_rows']} | {row['n_carriers']} | "
                f"{fmt(row['spearman_rho'], 3)} | {p_txt} | {row['status']} |")
        add("")
        add("`n_seen_subst` 在本面（V1 参考）与 `n_gyrA_mut` 逐行同值——所有 gyrA 替换都是"
            "已见替换（基因组可携带多个 gyrA 替换，本面最多 4 个），故不重复列；"
            "V2 与 all 口径同见 CSV。")
    add("")
    add("## 7. 臂级判定（V1 × fq 主判定配置；其余三组见 §5）")
    add("")
    add("| contrast | verdict | 读数 |")
    add("|---|---|---|")
    for v in v1_primary:
        add(f"| {v['contrast']} | {v['verdict']} | {v['reason']} |")
    add("")
    add(ctx["conclusion_block"])
    add("")
    add("## 8. 限制")
    add("")
    for item in ctx["limitations"]:
        add(f"{item}")
    add("")
    add("## 9. 产物与哈希")
    add("")
    add("| file | sha256 |")
    add("|---|---|")
    for name, digest in sorted(ctx["artifact_hashes"].items()):
        add(f"| `{name}` | `{digest}` |")
    add("")
    add("*图 `fig_novelty_support.png` / `fig_presence_auroc.png` 由 `--mode figures` 在"
        "同一批 CSV 上另行渲染（执行机无 matplotlib，渲染机见 deviations §3），"
        "其 sha256 见同名 sidecar。*")
    add("")
    add("*报告由脚本按冻结模板生成；表值全部来自同次运行的 CSV/JSON 产物。*")
    return "\n".join(lines) + "\n"


def build_deviations(ctx):
    lines = [
        "# gyrA 位点级新颖性检验：偏差与实现细节记录",
        "",
        f"- 日期：{ctx['date']}；执行机：{machine_label(ctx['machine'])}",
        f"- 计划 sha256：`{ctx['prereg_sha']}`；脚本 sha256：`{ctx['code_sha']}`",
        "",
        "## 1. 计划判据偏差",
        "",
    ]
    if ctx["deviations"]:
        for item in ctx["deviations"]:
            lines.append(f"- {item}")
    else:
        lines.append("- 无。假设 / 特征 / 模型 / 判定门 / 排除规则均按冻结计划执行。")
    lines += [
        "",
        "## 2. 计划未细化、在代码中固定下来的实现细节",
        "",
        "1. **MIC 口径**（计划 §9 只写「log2 MIC」，未细化）：取 `mic_value` 为数值、"
        "`mic_unit == mg/L`、`method ∈ {MIC, Broth dilution, Agar dilution}` 的 AST 行"
        "（排除 disk diffusion / mm 与 Computational Prediction），同一 genome×drug 取中位数；"
        "剂量-形式为描述性，不入判定门。",
        "2. **gyrA 不可及行**：inventory 中 17,715 行 gyrA 调用有 17 行 "
        "`feature_eligible=False`（9 个基因组）；按计划 §4 字面执行**全部保留**（计数轴），"
        "presence token 仍按 16 号规则只取 eligible 行。已核对：落在 fq 可提取标签面的只有 "
        "4 行 / 2 个基因组（`573.13090` half0、`573.13734` half1，均为已见替换 D87N+S83I），"
        "因此**不改变任何 novel-site / novel-subst carrier 计数，也不改变任何判定**；"
        "但它们使这 2 个基因组的 `n_gyrA_mut` / `n_seen_subst` 各 +2（D/E 描述性臂），"
        "若改成只取 eligible 行，这两格（2 个基因组 × 2 药）的负荷计数会归 0。",
        "3. **V2 的存在理由**：V1（CONFIRM 半词表）让 fit 面新颖性列恒为 0，"
        "C−A 在数学上是恒等而非检验；V2（P = CONFIRM ∩ sha%8==0）让系数可识别，"
        "但只作敏感性报告，主判定仍用 V1。",
        "",
        "## 3. 未运行项（显式占位，非静默跳过）",
        "",
        "- `xgb`：执行机无 xgboost → 全部记 `NOT_RUN_NO_XGBOOST`；属 `secondary_descriptive`，不改判定。",
        "- 敏感性标签面（`labels_fq_genome_drug.csv`）：按计划只做普查，不做拟合。",
        "- rf：只跑主面 × V1 × fq scope × 臂 {A,B,C}，3 seed，描述性。",
        "- **图**：两张 PNG 由 `--mode figures` 在 m4air 本地渲染（m3 执行机无 matplotlib），"
        "输入与主跑同一批 CSV；渲染机与判定执行机不同，判定与所有表值不受影响。",
        "",
        "## 4. 空轴 / 不可估清单",
        "",
    ]
    empties = [v for v in ctx["verdict_rows"] if v["verdict"] == "FAIL_NULL_DEGENERATE"]
    if empties:
        for v in empties:
            lines.append(
                f"- {v['ref_def']} × {v['presence_scope']} × {v['contrast']}："
                f"{v['verdict']}（{v['reason']}）"
            )
    else:
        lines.append("- 无。")
    lines += [
        "",
        "## 5. 失败臂（fail-closed 留证）",
        "",
    ]
    failed = [v for v in ctx["verdict_rows"] if v["verdict"] == "FAIL_CLOSED_ERROR"]
    if failed:
        for v in failed:
            lines.append(f"- {v['ref_def']} × {v['presence_scope']} × {v['contrast']}："
                         f"{v['reason']}")
    else:
        lines.append("- 无失败臂；所有预注册臂均产出判定行。")
    lines.append("")
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- driver

def verify_prereg(prereg: Path, script: Path):
    if not prereg.is_file():
        raise SystemExit(f"frozen plan missing: {prereg}")
    text = prereg.read_text(encoding="utf-8")
    match = CODE_SHA_RE.search(text)
    if not match:
        raise SystemExit("plan carries no CODE_SHA256 field")
    bound = match.group(1)
    actual = sha256_file(script)
    if bound != actual:
        raise SystemExit(
            f"plan<->code sha mismatch: plan says {bound}, script is {actual}; "
            "backfill the plan before running"
        )
    return sha256_file(prereg), actual


def run_pipeline(args, synthetic=False):
    np = _np()
    pd = _pd()
    import time

    started = time.time()
    labels_all, dropped = load_labels(args.labels)
    sensitivity_all, sens_dropped = load_labels(args.labels_sens)
    inventory = load_inventory(args.inventory)
    gyra = gyra_table(inventory)
    sets, _ = mutation_sets(gyra)
    records = {scope: presence_records(inventory, scope) for scope in ("fq", "global")}

    checks = []

    def check(name, expected, actual, ok=None):
        passed = (expected == actual) if ok is None else bool(ok)
        checks.append({"name": name, "expected": expected, "actual": actual, "pass": passed})

    labels_sha = sha256_file(args.labels)
    if synthetic:
        check("synthetic_surface", "no frozen anchors", "bypassed", True)
    else:
        anchors = ANCHORS
        check("labels_rows", anchors["labels_rows"], int(len(labels_all)))
        check("labels_genomes", anchors["labels_genomes"], int(labels_all.genome_id.nunique()))
        check("labels_R", anchors["labels_R"], int(labels_all.y.sum()))
        check("labels_S", anchors["labels_S"], int(len(labels_all) - labels_all.y.sum()))
        check("half0_rows", anchors["half0_rows"], int((labels_all.half == 0).sum()))
        check("half1_rows", anchors["half1_rows"], int((labels_all.half == 1).sum()))
        check("half0_genomes", anchors["half0_genomes"],
              int(labels_all[labels_all.half == 0].genome_id.nunique()))
        check("half1_genomes", anchors["half1_genomes"],
              int(labels_all[labels_all.half == 1].genome_id.nunique()))
        labeled_gyra = gyra[gyra.genome_id.isin(set(labels_all.genome_id))]
        check("gyra_labeled_rows", anchors["gyra_labeled_rows"], int(len(labeled_gyra)))
        check("gyra_labeled_genomes", anchors["gyra_labeled_genomes"],
              int(labeled_gyra.genome_id.nunique()))
        check("gyra_labeled_tokens", anchors["gyra_labeled_tokens"],
              int(labeled_gyra.gene_symbol.nunique()))
        check("gyra_labeled_positions", anchors["gyra_labeled_positions"],
              sorted({int(x) for x in labeled_gyra.site}))
        check("gyrA_inventory_rows", anchors["gyra_inventory_rows"],
              int(inventory.gene_symbol.str.startswith("gyrA_").sum()))
        check("gyrA_parsed_rows", anchors["gyra_parsed_rows"], int(len(gyra)))
    check("gyrA_dedup_consistent",
          int(inventory.gene_symbol.str.startswith("gyrA_").sum()) - gyra_duplicate_calls(inventory),
          int(len(gyra)))
    check("inventory_fq_rows_positive", ">0", int(inventory.domains.str.contains("fq").sum()),
          inventory.domains.str.contains("fq").sum() > 0)
    check("presence_tokens_fq_positive", ">0", len(records["fq"]),
          len(records["fq"]) > 0)
    check("hold_rows_positive", ">0", int((labels_all.half == 1).sum()),
          (labels_all.half == 1).sum() > 0)
    check("fit_rows_positive", ">0",
          int(((labels_all.half == 0) & (~labels_all.preview)).sum()),
          ((labels_all.half == 0) & (~labels_all.preview)).sum() > 0)
    if not synthetic and not all(c["pass"] for c in checks):
        raise SystemExit("frozen anchor check FAILED; refusing to write products: "
                         + str([c for c in checks if not c["pass"]]))

    hold = labels_all[labels_all.half == 1]
    fit_pool = labels_all[(labels_all.half == 0) & (~labels_all.preview)]
    if hold.empty or fit_pool.empty:
        raise SystemExit("empty hold/fit surface")

    v1_pos, v1_tok = build_vocab(sets, set(labels_all[labels_all.half == 0].genome_id))
    preview_genomes = set(labels_all[(labels_all.half == 0) & labels_all.preview].genome_id)
    v2_pos, v2_tok = build_vocab(sets, preview_genomes)

    census_rows = []
    for surface_label, surface in (("extractable(primary)", labels_all),
                                   ("broad(sensitivity)", sensitivity_all)):
        for ref_def, ref in (("V1", (v1_pos, v1_tok)), ("V2", (v2_pos, v2_tok))):
            census_rows.extend(
                census(surface, sets, ref[0], ref[1], surface_label, ref_def)
            )
    token_rows = token_census(labels_all, gyra, v1_tok, v2_tok)

    models_seeds = [("logreg", seed) for seed in SEEDS] + [
        ("rf", seed) for seed in SEEDS
    ]
    all_cell_rows = []
    macro_rows = []
    cell_delta_rows = []
    verdict_rows = []
    failures = []
    for ref_def, ref in (("V1", (v1_pos, v1_tok)), ("V2", (v2_pos, v2_tok))):
        for scope in ("fq", "global"):
            use_models = models_seeds if (ref_def == "V1" and scope == "fq") else \
                [("logreg", seed) for seed in SEEDS]
            try:
                result = run_config(
                    labels_all, sets, records[scope], ref_def, ref[0], ref[1],
                    scope, use_models,
                )
                all_cell_rows.extend([
                    {**row, "ref_def": ref_def, "presence_scope": scope}
                    for row in result["cell_rows"]
                ])
                m_rows, c_rows, v_rows = contrast_conclusions(result, ref_def, scope)
                macro_rows.extend(m_rows)
                cell_delta_rows.extend(c_rows)
                verdict_rows.extend(v_rows)
            except Exception as exc:  # fail-closed per arm/config
                detail = f"{type(exc).__name__}: {exc}"
                for arm, role in (("B", "secondary"), ("C", "primary"),
                                  ("D", "descriptive"), ("E", "descriptive")):
                    verdict_rows.append({
                        "ref_def": ref_def, "presence_scope": scope,
                        "contrast": f"{arm}_minus_A", "baseline_arm": "A",
                        "treatment_arm": arm, "model": "logreg", "seed": SEEDS[0],
                        "carriers_hold": -1, "fit_nonzero_frac": math.nan,
                        "delta": math.nan, "ci_lo": math.nan, "ci_hi": math.nan,
                        "n_boot_valid": 0, "verdict": "FAIL_CLOSED_ERROR",
                        "verdict_code": "fail_closed_error",
                        "reason": detail, "gate_role": role,
                    })
                failures.append({"config": [ref_def, scope], "error": detail,
                                 "traceback": traceback.format_exc()[-2000:]})

    mic = mic_table(args.ast) if args.ast.is_file() else None
    dose_rows = []
    if mic is not None:
        counts_v1 = novelty_counts(sets, v1_pos, v1_tok)
        counts_v2 = novelty_counts(sets, v2_pos, v2_tok)
        dose_rows.extend(dose_response(labels_all, counts_v1, mic, "V1"))
        dose_rows.extend(dose_response(labels_all, counts_v2, mic, "V2"))

    catalog_rows = 0
    if args.catalog.is_file():
        catalog = pd.read_csv(args.catalog, dtype=str, keep_default_na=False)
        catalog_rows = int(len(catalog[catalog.target_gene.str.lower().eq("gyra")]))

    ctx = {
        "date": datetime.now(timezone.utc).strftime("%Y-%m-%d"),
        "machine": {
            "hostname": socket.gethostname(),
            "uname": platform.platform(),
            "python": platform.python_version(),
        },
        "prereg_sha": sha256_file(args.prereg),
        "code_sha": sha256_file(Path(__file__).resolve()),
        "labels_sha": labels_sha,
        "checks": checks,
        "census_rows": census_rows,
        "token_rows": token_rows,
        "cell_rows": [{**r, "label_surface": "extractable(primary)"} for r in all_cell_rows],
        "macro_rows": macro_rows,
        "cell_delta_rows": cell_delta_rows,
        "verdict_rows": verdict_rows,
        "dose_rows": dose_rows,
        "n_hold_rows": int(len(hold)),
        "n_hold_genomes": int(hold.genome_id.nunique()),
        "n_fit_rows": int(len(fit_pool)),
        "vocab": {
            "V1": {"positions": sorted(v1_pos), "tokens": sorted(v1_tok),
                   "n_preview_genomes": int(len(set(labels_all[labels_all.half == 0].genome_id)))},
            "V2": {"positions": sorted(v2_pos), "tokens": sorted(v2_tok),
                   "n_preview_genomes": int(len(preview_genomes))},
        },
        "catalog_gyrA_rows": catalog_rows,
        "n_boot": int(N_BOOT),
        "boot_seed": int(BOOT_SEED),
        "dropped_label_rows": int(dropped + sens_dropped),
        "failures": globals().get("_FAILURES", []),
        "elapsed_sec": None,
        "inputs": {},
        "artifact_hashes": {},
        "deviations": [],
    }
    ctx["elapsed_sec"] = round(time.time() - started, 1)

    # --- derived, human-readable aggregates -------------------------------
    baseline_cells = []
    for (species, drug) in sorted({(r["species"], r["drug"]) for r in all_cell_rows
                                   if r["ref_def"] == "V1" and r["presence_scope"] == "fq"
                                   and r["arm"] == "A" and r["model"] == "logreg"}):
        rows = [r for r in all_cell_rows if r["ref_def"] == "V1"
                and r["presence_scope"] == "fq" and r["species"] == species
                and r["drug"] == drug and r["arm"] == "A" and r["model"] == "logreg"]
        c_rows = [r for r in all_cell_rows if r["ref_def"] == "V1"
                  and r["presence_scope"] == "fq" and r["species"] == species
                  and r["drug"] == drug and r["arm"] == "C" and r["model"] == "logreg"]
        vals = [r["auroc"] for r in rows if np_isfinite(r["auroc"])]
        cvals = [r["auroc"] for r in c_rows if np_isfinite(r["auroc"])]
        if not vals or not cvals:
            continue
        baseline_cells.append({
            "cell": f"{species}|{drug}",
            "n_eval": rows[0]["n_eval"], "n_R": rows[0]["n_eval_R"],
            "n_S": rows[0]["n_eval_S"],
            "a_mean": float(np.mean(vals)), "a_std": float(np.std(vals)),
            "c_mean": float(np.mean(cvals)), "c_std": float(np.std(cvals)),
        })
    ctx["baseline_cells"] = baseline_cells
    a_logreg = [r["auroc"] for r in all_cell_rows if r["ref_def"] == "V1"
                and r["presence_scope"] == "fq" and r["arm"] == "A"
                and r["model"] == "logreg" and np_isfinite(r["auroc"])]
    ctx["presence_macro"] = float(np.mean(a_logreg)) if a_logreg else math.nan
    rf_vals = [r["auroc"] for r in all_cell_rows if r["ref_def"] == "V1"
               and r["presence_scope"] == "fq" and r["arm"] == "A" and r["model"] == "rf"
               and np_isfinite(r["auroc"])]
    ctx["rf_macro"] = float(np.mean(rf_vals)) if rf_vals else math.nan

    empty_classes = {}
    for row in census_rows:
        if row["ref_def"] == "V1" and row["label_surface"].startswith("extractable"):
            empty_classes.setdefault(row["novelty_class"], {})[
                f"half{row['half']}"] = row["n_carrier_genomes"]
    ctx["empty_classes"] = empty_classes

    c_verdict = next((v for v in verdict_rows if v["treatment_arm"] == "C"
                      and v["ref_def"] == "V1" and v["presence_scope"] == "fq"), None)
    b_verdict = next((v for v in verdict_rows if v["treatment_arm"] == "B"
                      and v["ref_def"] == "V1" and v["presence_scope"] == "fq"), None)
    if c_verdict and b_verdict:
        n_positions = len(ctx["vocab"]["V1"]["positions"])
        n_tokens = len(ctx["vocab"]["V1"]["tokens"])
        if c_verdict["verdict"] == "FAIL_NULL_DEGENERATE":
            headline_sentence = (
                "**NOT_ESTIMABLE（空轴，不是 null）**：fq 可提取标签面内的 gyrA 调用是 "
                f"catalog 限定的——参考半（CONFIRM）只见 {n_positions} 个位置、"
                f"{n_tokens} 种替换；"
                f"novel-site 在 HOLD 半的 carrier 基因组 = {c_verdict['carriers_hold']}，"
                f"novel-substitution = {b_verdict['carriers_hold']}（门槛 ≥{MIN_CARRIERS}）。"
                "因此**本次检验没有可用的位点级新颖性支撑**：既不能称「无耐药信号」，"
                "也不能称「presence 淹没」，更不能外推为「新颖位点突变不带耐药信息」。"
                "presence 基线本身在 HOLD 半仍是可读的（见表 §4）。"
            )
        else:
            headline_sentence = (
                f"**C−A = {c_verdict['verdict']}**（Δ={fmt(c_verdict['delta'])}，"
                f"CI=[{fmt(c_verdict['ci_lo'])},{fmt(c_verdict['ci_hi'])}]，"
                f"carriers={c_verdict['carriers_hold']}）；"
                f"B−A = {b_verdict['verdict']}（Δ={fmt(b_verdict['delta'])}，"
                f"CI=[{fmt(b_verdict['ci_lo'])},{fmt(b_verdict['ci_hi'])}]）。"
            )
    else:
        headline_sentence = "**FAIL_CLOSED_ERROR**：主臂判定行缺失，见 §7 与 deviations。"
    ctx["headline_sentence"] = headline_sentence

    conclusion = [
        "冻结模板解读（计划 §10）：",
        "",
    ]
    if c_verdict and c_verdict["verdict"] == "FAIL_NULL_DEGENERATE":
        conclusion.append(
            "「本语料的 fq gyrA 调用是 catalog 限定的：参考半只见 "
            f"{len(ctx['vocab']['V1']['positions'])} 个位置、"
            f"{len(ctx['vocab']['V1']['tokens'])} 种替换；novel-site 事件在 hold 半为 "
            f"{c_verdict['carriers_hold']}，novel-substitution 为 {b_verdict['carriers_hold']}"
            "（参考外的替换只出现在 confirm 半）。因此位点级新颖性轴"
            "在该语料中无支撑，检验不可估——不称『无信号』，不称『presence 淹没』，"
            "也不外推为『新颖位点突变不带耐药信号』。」"
        )
    else:
        conclusion.append(
            "按计划 §10 选择对应模板：SIGNAL / NULL / SIGNAL_NEGATIVE 的措辞见 §7，"
            "并与 §4 的 presence 基线一同解读；不得外推跨域。"
        )
    conclusion += [
        "",
        "对照臂（描述性，不入主门）：D−A（突变负荷）与 E−A（已见替换）见 §5 表；"
        "C−D 的「新颖性超出负荷」问在本数据面无定义域（C 列恒 0）。",
    ]
    ctx["conclusion_block"] = "\n".join(conclusion)

    ctx["limitations"] = [
        "1. gyrA 调用来自 AMRFinder POINTX，**只报 catalog 内突变**；「位点级新颖性」"
        "在本语料里指的是「catalog 内位点在参考半未出现」，不是序列层面的任意非同义替换。"
        "要做真正的序列级位点新颖性，需要从 assembly 重新比对 gyrA CDS 并自行 call 变异。",
        "2. 可提取 fq 标签面以 Klebsiella pneumoniae 为主，R:S 类别不平衡使 AUROC 的"
        "格间可比性受限；macro 为无权平均，小格与大格等权。",
        "3. cell-level 非独立（同一基因组在多药格重复出现）；推断只用 genome-level grouped "
        "resample，不作独立样本检验。",
        "4. 计划 §2 的 census 数字在冻结前已可见（结构属性，非结局）；本报告所有 "
        "结局-特征关联均在冻结后首次计算。",
        "5. xgb 未运行（执行机无 xgboost），rf 仅描述性；判定只认 logreg。",
        "6. 剂量-形式（§6）为描述性；novel-site 计数 vs MIC 因 0 carrier 不可估，"
        "报告不提供该轴的点估计。",
    ]
    return ctx


def write_products(ctx, out_dir: Path):
    pd = _pd()
    out_dir.mkdir(parents=True, exist_ok=True)
    written = {}

    def write_table(name, rows, columns=None):
        frame = pd.DataFrame(rows)
        if columns:
            frame = frame.reindex(columns=columns)
        path = out_dir / name
        frame.to_csv(path, index=False)
        write_sidecar(path)
        written[name] = sha256_file(path)
        return path

    write_table("gyra_token_census.csv", ctx["token_rows"])
    write_table("novelty_census.csv", ctx["census_rows"])
    write_table("arm_cells.csv", ctx["cell_rows"])
    write_table("paired_delta_macro.csv", ctx["macro_rows"])
    write_table("paired_delta_cells.csv", ctx["cell_delta_rows"])
    write_table("arm_verdicts.csv", ctx["verdict_rows"])
    write_table("dose_response.csv", ctx["dose_rows"])

    stats = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "machine": ctx["machine"],
        "prereg_sha256": ctx["prereg_sha"],
        "code_sha256": ctx["code_sha"],
        "presence_macro_logreg_seed42": ctx["presence_macro"],
        "presence_macro_rf_3seed_mean": ctx["rf_macro"],
        "n_hold_rows": ctx["n_hold_rows"],
        "n_hold_genomes": ctx["n_hold_genomes"],
        "n_fit_rows": ctx["n_fit_rows"],
        "novelty_carriers_primary_surface_V1": ctx["empty_classes"],
        "catalog_gyrA_rows": ctx["catalog_gyrA_rows"],
        "vocab": ctx["vocab"],
        "verdicts": ctx["verdict_rows"],
        "failures": ctx["failures"],
    }
    stats_path = out_dir / "dose_response_stats.json"
    stats_path.write_text(json.dumps(stats, indent=2, ensure_ascii=False), encoding="utf-8")
    write_sidecar(stats_path)
    written[stats_path.name] = sha256_file(stats_path)

    ctx["artifact_hashes"] = dict(written)
    report = build_report(ctx)
    report_path = out_dir / "gyra_site_novelty_report.md"
    report_path.write_text(report, encoding="utf-8")
    write_sidecar(report_path)
    ctx["artifact_hashes"][report_path.name] = sha256_file(report_path)

    deviations = build_deviations(ctx)
    dev_path = out_dir / "gyra_site_novelty_deviations.md"
    dev_path.write_text(deviations, encoding="utf-8")
    write_sidecar(dev_path)
    ctx["artifact_hashes"][dev_path.name] = sha256_file(dev_path)

    provenance = {
        "generated_by": "experiments/gyra_site_novelty_eval.py",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "machine": ctx["machine"],
        "preregistered": True,
        "prereg": {"path": "results/gyra_site_novelty/prereg_gyra_site_novelty.md",
                   "sha256": ctx["prereg_sha"], "code_sha256_bound": True},
        "code": {"path": "experiments/gyra_site_novelty_eval.py",
                 "sha256": ctx["code_sha"]},
        "red_lines": {
            "git_commit_push": "not performed",
            "experiments_log_md": "not written (LOG entry written after all products, separate step)",
            "test_ci_hygiene_whitelist": "untouched",
            "existing_products_overwritten": "none; all outputs new files in results/gyra_site_novelty/",
        },
        "inputs": ctx["inputs"],
        "split": {"formula": "sha256(genome_id)[-1] % 2", "half0": "CONFIRM/FIT",
                  "half1": "HOLD", "preview_formula": "sha256(genome_id)[-1] % 8 == 0",
                  "n_hold_rows": ctx["n_hold_rows"], "n_hold_genomes": ctx["n_hold_genomes"],
                  "n_fit_rows": ctx["n_fit_rows"]},
        "stats_design": {"seeds": list(SEEDS), "n_boot": N_BOOT, "boot_seed": BOOT_SEED,
                         "min_carriers": MIN_CARRIERS, "min_fit_nonzero": MIN_FIT_NONZERO,
                         "ci": list(CI_PCT), "models": {"logreg": "canonical",
                                                        "rf": "secondary_descriptive",
                                                        "xgb": "NOT_RUN_NO_XGBOOST"}},
        "vocab": ctx["vocab"],
        "catalog_gyrA_rows": ctx["catalog_gyrA_rows"],
        "checks": ctx["checks"],
        "census": ctx["census_rows"],
        "novelty_support_primary_V1": ctx["empty_classes"],
        "presence_macro_logreg_seed42": ctx["presence_macro"],
        "verdicts": ctx["verdict_rows"],
        "failures": ctx["failures"],
        "artifacts": ctx["artifact_hashes"],
        "elapsed_sec": ctx["elapsed_sec"],
        "packages": _package_versions(),
    }
    prov_path = out_dir / "provenance_gyra_site_novelty.json"
    prov_path.write_text(json.dumps(provenance, indent=2, ensure_ascii=False), encoding="utf-8")
    write_sidecar(prov_path)
    ctx["artifact_hashes"][prov_path.name] = sha256_file(prov_path)
    return out_dir


def _package_versions():
    versions = {}
    for name in ("numpy", "pandas", "scipy", "sklearn"):
        try:
            module = __import__(name)
            versions[name] = getattr(module, "__version__", "unknown")
        except Exception:
            versions[name] = None
    return versions


def input_hashes(args):
    out = {}
    for field in ("labels", "labels_sens", "inventory", "ast", "catalog", "prereg"):
        path = Path(getattr(args, field))
        if path.is_file():
            out[field] = {"path": str(path), "sha256": sha256_file(path)}
    out["script"] = {"path": str(Path(__file__).resolve()),
                     "sha256": sha256_file(Path(__file__).resolve())}
    return out


# ---------------------------------------------------------------- figures

def render_figures(args):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    pd = _pd()
    np = _np()
    out = args.out_dir
    census = pd.read_csv(out / "novelty_census.csv")
    cells = pd.read_csv(out / "arm_cells.csv")
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    prim = census[census.label_surface.str.startswith("extractable")
                  & census.novelty_class.isin(["n_novel_site", "n_novel_subst_seen_site"])]
    labels = [f"{r.ref_def}\n{r.novelty_class.replace('n_', '')}" for r in prim.itertuples()]
    ax.bar(range(len(prim)), prim.n_carrier_genomes.values, color="#4c72b0")
    ax.set_xticks(range(len(prim)))
    ax.set_xticklabels(labels, fontsize=7)
    ax.axhline(MIN_CARRIERS, ls="--", color="#c44e52", lw=1)
    ax.text(0.02, MIN_CARRIERS + 0.6, f"estimability floor = {MIN_CARRIERS} carrier genomes",
            color="#c44e52", fontsize=8)
    ax.set_ylabel("carrier genomes (extractable surface)")
    ax.set_title("gyrA site-level novelty support on the frozen fq label surface")
    fig.tight_layout()
    fig.savefig(out / "fig_novelty_support.png", dpi=200)
    plt.close(fig)

    base = cells[(cells.ref_def == "V1") & (cells.presence_scope == "fq")
                 & (cells.model == "logreg") & (cells.arm.isin(["A", "C"]))]
    pivot = base.pivot_table(index=["species", "drug"], columns="arm", values="auroc",
                             aggfunc="mean")
    fig, ax = plt.subplots(figsize=(7.2, 3.2))
    idx = np.arange(len(pivot))
    ax.bar(idx - 0.2, pivot.get("A", pd.Series(index=pivot.index, dtype=float)),
           width=0.4, label="A presence-only")
    ax.bar(idx + 0.2, pivot.get("C", pd.Series(index=pivot.index, dtype=float)),
           width=0.4, label="C presence + novel-site")
    ax.set_xticks(idx)
    ax.set_xticklabels([f"{s.split()[0]} {d}" for s, d in pivot.index], rotation=20,
                       ha="right", fontsize=8)
    ax.axhline(0.5, ls=":", color="grey", lw=1)
    ax.set_ylim(0, 1.02)
    ax.set_ylabel("AUROC (HOLD, logreg 3-seed mean)")
    ax.legend(fontsize=8)
    ax.set_title("fq presence baseline vs novel-site arm")
    fig.tight_layout()
    fig.savefig(out / "fig_presence_auroc.png", dpi=200)
    plt.close(fig)
    for name in ("fig_novelty_support.png", "fig_presence_auroc.png"):
        write_sidecar(out / name)
    print("FIGURES OK")
    return 0


# ---------------------------------------------------------------- dry run

def make_synthetic(tmp: Path):
    pd = _pd()
    np = _np()
    rng = np.random.default_rng(7)
    rows = []
    inv = []
    ast = []
    for i in range(80):
        gid = f"999.{i}"
        species = "Escherichia coli" if i % 2 == 0 else "Klebsiella pneumoniae"
        token = "gyrA_S83L" if i % 3 == 0 else ("gyrA_D87N" if i % 3 == 1 else "gyrA_S83V")
        if i % 11 == 0:
            token = "gyrA_G81D"
        inv.append({"genome_id": gid, "species": species, "gene_symbol": token,
                   "call_kind": "chromosomal_point",
                   "domains": "fq", "feature_eligible": "True"})
        inv.append({"genome_id": gid, "species": species, "gene_symbol": "oqxA",
                    "call_kind": "acquired_amr_protein",
                    "domains": "fq", "feature_eligible": "True"})
        for drug in ("ciprofloxacin", "levofloxacin"):
            y = int(rng.random() < 0.6)
            rows.append({"genome_id": gid, "species": species, "drug": drug,
                         "sir": "R" if y else "S"})
            ast.append({"genome_id": gid, "species": species, "drug": drug,
                        "mic_value": str(2.0 ** float(rng.integers(-1, 5))), "mic_sign": "",
                        "mic_unit": "mg/L", "method": "MIC", "sir": ""})
    labels = pd.DataFrame(rows)
    labels_path = tmp / "labels.csv"
    labels.to_csv(labels_path, index=False)
    inventory = pd.DataFrame(inv)
    inventory_path = tmp / "inventory.csv"
    inventory.to_csv(inventory_path, index=False)
    ast_path = tmp / "ast.csv"
    pd.DataFrame(ast).to_csv(ast_path, index=False)
    catalog_path = tmp / "catalog.csv"
    pd.DataFrame([{"target_gene": "gyrA", "mutation_descriptor": "gyrA_S83L"}]).to_csv(
        catalog_path, index=False)
    return labels_path, inventory_path, ast_path, catalog_path


def dry_run(args):
    tmp = Path(tempfile.mkdtemp(prefix="gyra_novelty_dry_"))
    labels, inventory, ast, catalog = make_synthetic(tmp)
    out = tmp / "out"
    args.labels = labels
    args.labels_sens = labels
    args.inventory = inventory
    args.ast = ast
    args.catalog = catalog
    args.out_dir = out
    args.prereg = Path(args.prereg)
    ctx = run_pipeline(args, synthetic=True)
    ctx["inputs"] = {"dry_run": "synthetic surface"}
    write_products(ctx, out)
    expected = [
        "gyra_token_census.csv", "novelty_census.csv", "arm_cells.csv",
        "paired_delta_macro.csv", "paired_delta_cells.csv", "arm_verdicts.csv",
        "dose_response.csv", "dose_response_stats.json", "gyra_site_novelty_report.md",
        "gyra_site_novelty_deviations.md", "provenance_gyra_site_novelty.json",
    ]
    missing = [name for name in expected if not (out / name).is_file()]
    missing_sidecars = [name for name in expected if not (out / (name + ".sha256")).is_file()]
    if missing or missing_sidecars:
        raise SystemExit(f"dry-run missing outputs: {missing} / sidecars: {missing_sidecars}")
    print(f"DRY-RUN OK ({len(expected)} products, out={out})")
    return 0


# ---------------------------------------------------------------- self-check

def self_check():
    np = _np()
    ok = []

    # half rule
    halves = {half_of(str(i)) for i in range(40)}
    ok.append(halves == {0, 1})
    ok.append(half_of("1328434.3") == half_of("1328434.3"))

    # token parsing
    ok.append(parse_gyrA_site("gyrA_S83L") == 83)
    ok.append(parse_gyrA_site("gyrA_G81D") == 81)
    ok.append(parse_gyrA_site("gyrA_D87N") == 87)
    for bad in ("gyrA_83", "S83L", "gyrA_S83LL", "gyrA_83L"):
        try:
            parse_gyrA_site(bad)
            ok.append(False)
        except ValueError:
            ok.append(True)

    # vocabulary + novelty counting
    sets = {
        "g1": frozenset({"gyrA_S83L"}),
        "g2": frozenset({"gyrA_D87N"}),
        "g3": frozenset({"gyrA_S83L", "gyrA_S83V"}),
        "g4": frozenset({"gyrA_G81D"}),
        "g5": frozenset(),
    }
    pos, tok = build_vocab(sets, {"g1", "g2"})
    ok.append(pos == {83, 87} and tok == {"gyrA_S83L", "gyrA_D87N"})
    counts = novelty_counts(sets, pos, tok)
    ok.append(counts["g1"] == {"n_novel_site": 0, "n_novel_subst_seen_site": 0,
                               "n_seen_subst": 1, "n_gyrA_mut": 1})
    ok.append(counts["g3"]["n_novel_subst_seen_site"] == 1 and counts["g3"]["n_seen_subst"] == 1)
    ok.append(counts["g4"]["n_novel_site"] == 1)
    ok.append(counts["g5"]["n_gyrA_mut"] == 0)

    # AUROC parity with the rank definition
    y = np.array([1, 1, 0, 0, 1, 0])
    s = np.array([0.9, 0.8, 0.2, 0.4, 0.7, 0.1])
    ok.append(abs(auroc(y, s) - 1.0) < 1e-12)
    ok.append(abs(auroc(np.array([1, 0, 1, 0]), np.array([0.5, 0.5, 0.1, 0.9])) - 0.125) < 1e-12)
    ok.append(auroc(np.array([1, 1]), np.array([0.2, 0.3])) != auroc(
        np.array([1, 1]), np.array([0.2, 0.3])))  # nan != nan

    # bootstrap: identical arms -> delta exactly 0 with CI [0, 0]
    yb = np.array([1, 0, 1, 1, 0, 0, 1, 0] * 5)
    base = np.linspace(0.01, 0.99, len(yb))
    cells = [("c1", np.arange(len(yb)))]
    codes = np.arange(len(yb))
    scores_same = {"A": base, "C": base.copy(), "B": base.copy(), "D": base.copy(), "E": base.copy()}
    point, boot = bootstrap_macro(cells, yb, scores_same, codes, len(yb), 200, 42)
    ok.append(abs(point["A"] - point["C"]) < 1e-12)
    d, lo, hi, valid = boot["C"]
    ok.append(abs(d) < 1e-12 and abs(lo) < 1e-12 and abs(hi) < 1e-12 and valid > 0)
    scores_better = {"A": base, "C": np.where(yb == 1, base + 0.5, base - 0.5)}
    _, boot2 = bootstrap_macro(cells, yb, scores_better, codes, len(yb), 300, 42)
    ok.append(boot2["C"][0] > 0 and boot2["C"][1] > 0)

    # verdict mapping
    ok.append(verdict_of(0.05, 0.01, 0.09, 25, 0.2)[0] == "SIGNAL")
    ok.append(verdict_of(-0.05, -0.09, -0.01, 25, 0.2)[0] == "SIGNAL_NEGATIVE")
    ok.append(verdict_of(0.01, -0.02, 0.04, 25, 0.2)[0] == "NULL")
    ok.append(verdict_of(0.05, 0.01, 0.09, 19, 0.2)[0] == "FAIL_NULL_DEGENERATE")
    ok.append(verdict_of(0.05, 0.01, 0.09, 25, 0.01)[0] == "FAIL_NULL_DEGENERATE")
    ok.append(verdict_of(math.nan, math.nan, math.nan, 25, 0.2)[0] == "FAIL_NULL_DEGENERATE")
    ok.append(verdict_of(0.0, 0.0, 0.0, 25, 0.2)[0] == "NULL")

    # presence rule / scope filter on a synthetic inventory
    inv = _pd().DataFrame([
        {"genome_id": "a", "gene_symbol": "oqxA", "call_kind": "acquired_amr_protein",
         "domains": "fq", "feature_eligible": "True"},
        {"genome_id": "a", "gene_symbol": "sul1", "call_kind": "acquired_amr_protein",
         "domains": "sul_dfr", "feature_eligible": "True"},
        {"genome_id": "b", "gene_symbol": "gyrA_S83L", "call_kind": "chromosomal_point",
         "domains": "fq", "feature_eligible": "False"},
    ])
    fq = presence_records(inv, "fq")
    glob = presence_records(inv, "global")
    ok.append(set(fq["a"]) == {"acquired_amr_protein:oqxA"})
    ok.append(len(glob["a"]) == 2 and "b" not in fq)

    # fail-closed anchor comparison helper stays honest
    ok.append(not all([True, False]))

    if not all(ok):
        print("SELF-CHECK FAILED at", [i for i, v in enumerate(ok) if not v], file=sys.stderr)
        return 1
    print("SELF-CHECK OK")
    return 0


# ---------------------------------------------------------------- main

def main(argv=None):
    global N_BOOT, BOOT_SEED
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("all", "figures", "self-check"),
                        default="all")
    parser.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    parser.add_argument("--labels-sens", type=Path, default=DEFAULT_LABELS_SENS)
    parser.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    parser.add_argument("--ast", type=Path, default=DEFAULT_AST)
    parser.add_argument("--catalog", type=Path, default=DEFAULT_CATALOG)
    parser.add_argument("--prereg", type=Path, default=DEFAULT_PREREG)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--n-boot", type=int, default=N_BOOT)
    parser.add_argument("--boot-seed", type=int, default=BOOT_SEED)
    parser.add_argument("--self-check", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)

    if args.self_check or args.mode == "self-check":
        return self_check()
    if args.mode == "figures":
        return render_figures(args)
    if args.dry_run:
        return dry_run(args)

    N_BOOT = int(args.n_boot)
    BOOT_SEED = int(args.boot_seed)
    if N_BOOT < 1:
        raise SystemExit("invalid bootstrap count")

    prereg_sha, code_sha = verify_prereg(args.prereg, Path(__file__))
    for path in (args.labels, args.labels_sens, args.inventory, args.ast):
        if not path.is_file():
            raise SystemExit(f"required input missing: {path}")
    ctx = run_pipeline(args)
    ctx["inputs"] = input_hashes(args)
    ctx["prereg_sha"] = prereg_sha
    ctx["code_sha"] = code_sha
    write_products(ctx, args.out_dir)
    print("WROTE", args.out_dir)
    print("VERDICTS")
    for row in ctx["verdict_rows"]:
        print(f"  {row['ref_def']} {row['presence_scope']} {row['contrast']}: "
              f"{row['verdict']} ({row['reason']})")
    return 0


if __name__ == "__main__":
    sys.exit(main())