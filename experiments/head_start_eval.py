#!/usr/bin/env python3
"""C2 head-start curve: how many new-family labels does presence need to catch
the zero-label embedding?

On the frozen ``family_era_matched`` split (train = pure TEM/SHV, test = pure
CTX-M; family novelty with era drift pressed out) the presence model starts
structurally blind to the held-out family while the frozen ESMC-600M embedding
generalises across families with zero labels. This script prices that head
start in labelled examples: a k-injection series adds the labels of k CTX-M
CARRIERS to the train side (k in 0/2/5/10/20/50/100/full, nested per seed) and
re-scores presence — and, as a second curve, the embedding model — on the
untouched frozen test each k.

Injection pool (fail-closed, built from the frozen split contract): every
holdout-free Escherichia coli genome that carries CTX-M, is NOT pure CTX-M
(the in-window pure CTX-M genomes are the frozen test itself; co-carriers are
the only CTX-M carriers legitimately available for train-side injection), lies
inside the frozen contract's era window [2003, 2017], and is disjoint from the
frozen train and test genome sets. The full in-window co-carrier pool is
Kp-dominated (2014 Kp vs 845 Ec) but every scored cell on this split is
Escherichia coli, so the pool is Ec-only; the per-drug composition of that
Ec-only pool (rows / genomes / R / S per drug) is recorded in provenance and
the report. k counts labelled carrier GENOMES; the per-cell realised row
counts are recorded in curves.csv.

Readings (predefined): per-cell and macro AUROC curves (3-seed mean +/- std,
complete-case = the cells already OK at k=0), the catch-up point N (smallest k
whose presence curve first reaches the embedding k=0 zero-label line) on (a)
all complete-case cells — referenced to the all-cell embed0 macro — and (b)
the per-model embedding-leading cell set (cells where the STORED k=0
embedding beats the STORED k=0 presence ON THIS SPLIT — fixed before the
sweep) — referenced to the leading set's OWN embed0 macro —, plus the
advantage AUC (trapezoid of embed0 - presence(k) over log10(k+1), normalised
by the log-span, per scope reference). Curves summarise per-seed AUROC
(data_efficiency precedent); the fail-closed k=0 reproduction and the paired
bootstrap Delta(k) = presence(k) - embed0 use mean-over-seed scores, the
exact 21_g2 estimator. No bootstrap in the sweep itself; per-cell paired
bootstrap (B=10,000, grouped, BOOT_SEED 42) CI for Delta(k) is computed at
every k as the significance companion of the catch-up reading.

Fail-closed: before anything is written the stored headline anchors of
results/era_matched/paired_delta_era_matched.csv are re-verified, and the
recomputed k=0 presence/embedding AUROC of every OK cell must reproduce the
stored values within 1e-9 (same machine, same protocol — rescue_decomposition
standard). Nothing under data/processed/splits*/, results/embed_baseline/ or
results/era_matched/ is modified; all outputs land in results/head_start/.

Outputs (results/head_start/):
  curves.csv                    -- per cell x feature x model x k x seed AUROC
  summary.csv                   -- macro curves (mean +/- std over seeds)
  catchup_points.csv            -- N (macro / leading-set / per cell) + AUC
  paired_delta_vs_embed0.csv    -- per-cell Delta(k) vs embed0, paired CI
  fig_head_start.png            -- presence/embedding curves vs embed0 line
  head_start.md                 -- report incl. one-sentence conclusion
  provenance.json               -- input hashes, pool census, anchor checks

Pure-logic helpers (pool construction, nested subsets, catch-up point,
advantage AUC) are exercised by tests/test_head_start.py via the
``--self-check`` subprocess (era_matched_eval precedent; no importlib load,
test_ci_hygiene whitelist untouched, no gitignored artifact read).

Usage (repo root): .venv/bin/python experiments/head_start_eval.py
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import sha256_file  # noqa: E402

DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_SPLIT_DIR = REPO / "data/processed/splits_era_matched"
DEFAULT_STORED_DELTA = REPO / "results/era_matched/paired_delta_era_matched.csv"
OUT_DIR = REPO / "results/head_start"
SPLIT_NAME = "family_era_matched"

SEEDS = (42, 43, 44)
MODELS = ("logreg", "rf", "xgb")
PRIMARY_MODEL = "logreg"
N_BOOT = 10_000
K_GRID = (0, 2, 5, 10, 20, 50, 100)  # "full" = whole pool, resolved at runtime
POOL_SPECIES = "Escherichia coli"
REPRO_TOL = 1e-9

# Stored family_era_matched headline anchors (results/era_matched/, 3-dp).
HEADLINE_LOGREG_OK = 7
HEADLINE_LOGREG_FLIPS = 2
HEADLINE_ERITAPENEM = {"presence": 0.356, "embedding": 0.753}
HEADLINE_PIPTAZO = {"presence": 0.087, "embedding": 0.631}


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ---------------------------------------------------------------------------
# Pure-logic helpers (exercised by --self-check; no artifact reads)
# ---------------------------------------------------------------------------


def family_of(families: str) -> frozenset[str]:
    """Genome-level ``families`` cell -> family set (empty cell -> empty set)."""
    return frozenset(s for s in str(families).split(";") if s)


def build_injection_pool(genomes: pd.DataFrame, window: tuple[int, int],
                         exclude_ids: set[str]) -> list[str]:
    """Holdout-free in-window CTX-M CO-carriers of the scored species.

    Pure CTX-M genomes are excluded by construction: on the era-matched split
    every in-window pure CTX-M genome IS the frozen test, so they can never be
    injected. Genomes in ``exclude_ids`` (frozen train+test) are dropped
    defensively; any leftover overlap or an empty pool raises.
    """
    dev = genomes[genomes.holdout_reason.eq("")].reset_index(drop=True)
    years = pd.to_numeric(dev.collection_year, errors="coerce")
    carrier = dev.families.map(lambda s: "CTX-M" in family_of(s))
    pure = dev.families.map(lambda s: family_of(s) == frozenset({"CTX-M"}))
    in_window = years.ge(window[0]) & years.le(window[1])
    species_ok = dev.species.eq(POOL_SPECIES)
    pool = dev[carrier & ~pure & in_window & species_ok]
    ids = sorted(pool.genome_id.tolist())
    overlap = set(ids) & exclude_ids
    if overlap:
        raise ValueError(f"injection pool overlaps frozen split: {sorted(overlap)[:5]}")
    if not ids:
        raise ValueError("empty CTX-M co-carrier injection pool")
    return ids


def nested_subset(pool_ids: list[str], k: int, seed: int) -> list[str]:
    """First k ids of a seeded permutation; nested in k within a seed."""
    if k < 0 or k > len(pool_ids):
        raise ValueError(f"invalid k={k} for pool size {len(pool_ids)}")
    rng = np.random.default_rng(seed)
    order = rng.permutation(np.asarray(pool_ids, dtype=object))
    return [str(g) for g in order[:k]]


def catchup_k(ks: list[int], curve: list[float], reference: float) -> int | None:
    """Smallest k whose curve value first reaches ``reference``; None if never."""
    for k, v in zip(ks, curve, strict=True):
        if np.isfinite(v) and v >= reference:
            return int(k)
    return None


def advantage_auc(ks: list[int], curve: list[float], reference: float,
                  axis: str = "log") -> tuple[float, float]:
    """(raw, normalised) trapezoid of reference - curve over the k axis.

    axis="log" integrates over log10(k+1) (each label-budget decade counts
    once — the early-label regime the head-start question is about);
    axis="linear" integrates over k. The normalised value divides by the axis
    span, so it is an average advantage in AUROC units; negative means
    presence leads on average.
    """
    if axis not in ("log", "linear"):
        raise ValueError(f"unknown axis {axis!r}")
    if len(ks) != len(curve) or len(ks) < 2:
        raise ValueError("advantage_auc needs matching ks/curve of length >= 2")
    if axis == "log":
        x = np.log10(np.asarray(ks, dtype=float) + 1.0)
    else:
        x = np.asarray(ks, dtype=float)
    v = reference - np.asarray(curve, dtype=float)
    if not np.all(np.isfinite(v)):
        raise ValueError("non-finite curve values")
    span = float(x[-1] - x[0])
    if span <= 0:
        raise ValueError("degenerate axis span")
    raw = float(np.trapezoid(v, x))
    return raw, raw / span


def leading_cells(stored: pd.DataFrame, model: str) -> list[tuple[str, str]]:
    """Cells where the STORED k=0 embedding beats the STORED k=0 presence.

    Scoped to the scored split: the stored CSV also carries the
    family_era_double_new arm, which must not leak into the leading set.
    """
    sub = stored[stored.split.eq(SPLIT_NAME) & stored.model.eq(model)
                 & stored.status.eq("OK")]
    lead = sub[sub.auroc_embedding > sub.auroc_presence]
    return list(lead[["species", "drug"]].itertuples(index=False, name=None))


def self_check() -> int:
    """Pure-logic assertions on synthetic inputs; no artifact is read."""
    assert family_of("TEM;SHV") == frozenset({"TEM", "SHV"})
    assert family_of("CTX-M") == frozenset({"CTX-M"})
    assert family_of("") == frozenset()

    genomes = pd.DataFrame({
        "genome_id": ["g_pure_test", "g_co_in", "g_co_out", "g_hold", "g_tem", "g_kp_co"],
        "species": [POOL_SPECIES] * 5 + ["Klebsiella pneumoniae"],
        "families": ["CTX-M", "TEM;CTX-M", "CTX-M;OXA", "CTX-M;TEM", "TEM", "CTX-M;SHV"],
        "collection_year": ["2010", "2015", "2018", "2010", "2010", "2010"],
        "holdout_reason": ["", "", "", "KPC_case", "", ""],
    })
    pool = build_injection_pool(genomes, (2003, 2017), exclude_ids={"g_pure_test", "g_tem"})
    assert pool == ["g_co_in"], pool
    try:
        build_injection_pool(genomes, (2003, 2017), exclude_ids={"g_co_in"})
    except ValueError:
        pass
    else:
        raise AssertionError("overlap with frozen ids must raise")
    try:
        build_injection_pool(genomes.iloc[:1], (2003, 2017), exclude_ids=set())
    except ValueError:
        pass
    else:
        raise AssertionError("empty pool must raise")

    ids = [f"g{i}" for i in range(10)]
    s42_a = nested_subset(ids, 5, 42)
    s42_b = nested_subset(ids, 5, 42)
    assert s42_a == s42_b and len(s42_a) == 5 and len(set(s42_a)) == 5
    assert set(s42_a) <= set(nested_subset(ids, 10, 42))
    assert set(s42_a) != set(nested_subset(ids, 5, 43))
    assert len(nested_subset(ids, 0, 42)) == 0
    assert len(nested_subset(ids, 10, 42)) == 10

    ks = [0, 2, 5, 10]
    assert catchup_k(ks, [0.40, 0.45, 0.50, 0.55], 0.46) == 5
    assert catchup_k(ks, [0.40, 0.45, 0.50, 0.55], 0.30) == 0
    assert catchup_k(ks, [0.40, 0.45, 0.50, 0.55], 0.90) is None
    assert catchup_k(ks, [0.40, float("nan"), 0.50, 0.55], 0.46) == 5

    raw, norm = advantage_auc([0, 99], [0.4, 0.4], 0.5)
    assert abs(raw - 0.1 * np.log10(100.0)) < 1e-12 and abs(norm - 0.1) < 1e-12
    raw_l, norm_l = advantage_auc([0, 100], [0.4, 0.4], 0.5, axis="linear")
    assert abs(raw_l - 10.0) < 1e-12 and abs(norm_l - 0.1) < 1e-12
    raw_neg, norm_neg = advantage_auc([0, 100], [0.6, 0.6], 0.5)
    assert raw_neg < 0 and abs(norm_neg + 0.1) < 1e-12

    stored = pd.DataFrame({
        "split": ["family_era_matched"] * 5,
        "model": ["logreg", "logreg", "logreg", "rf", "rf"],
        "status": ["OK", "OK", "OK", "OK", "SINGLE_CLASS_TEST"],
        "auroc_presence": [0.10, 0.80, 0.40, 0.30, 0.10],
        "auroc_embedding": [0.70, 0.40, 0.40, 0.50, 0.90],
        "species": ["Ec"] * 5, "drug": ["d1", "d2", "d3", "d1", "d2"],
    })
    assert leading_cells(stored, "logreg") == [("Ec", "d1")]
    assert leading_cells(stored, "rf") == [("Ec", "d1")]
    assert leading_cells(stored, "xgb") == []
    # a same-shape double-new row with embed>presence must NOT leak in
    stored2 = pd.concat([stored, pd.DataFrame({
        "split": ["family_era_double_new"], "model": ["logreg"],
        "status": ["OK"], "auroc_presence": [0.10], "auroc_embedding": [0.90],
        "species": ["Ec"], "drug": ["d9"]})], ignore_index=True)
    assert leading_cells(stored2, "logreg") == [("Ec", "d1")]
    print("SELF-CHECK OK")
    return 0


# ---------------------------------------------------------------------------
# Fail-closed anchor checks against the stored era-matched artifacts
# ---------------------------------------------------------------------------


def check_stored_anchors(stored: pd.DataFrame) -> dict:
    """Re-verify the stored era-matched headline before anything is written."""
    results: dict[str, dict] = {}

    def record(name, expected, actual, ok):
        results[name] = {"expected": expected, "actual": actual, "ok": bool(ok)}
        if not ok:
            raise SystemExit(
                f"stored anchor check FAILED: {name}: expected {expected!r}, "
                f"got {actual!r} — existing artifacts drifted; aborting")

    em = stored[stored.split.eq(SPLIT_NAME)]
    lr = em[em.model.eq(PRIMARY_MODEL) & em.status.eq("OK")]
    record("era_matched_logreg_ok_rows", HEADLINE_LOGREG_OK, int(len(lr)),
           len(lr) == HEADLINE_LOGREG_OK)
    record("era_matched_logreg_flips", HEADLINE_LOGREG_FLIPS,
           int((lr.delta_ci_lo > 0).sum()),
           int((lr.delta_ci_lo > 0).sum()) == HEADLINE_LOGREG_FLIPS)
    for drug, anchor in (("ertapenem", HEADLINE_ERITAPENEM),
                         ("piperacillin/tazobactam", HEADLINE_PIPTAZO)):
        row = lr[lr.drug.eq(drug)]
        record(f"{drug}_rows", 1, int(len(row)), len(row) == 1)
        if len(row) == 1:
            for side in ("presence", "embedding"):
                actual = round(float(row.iloc[0][f"auroc_{side}"]), 3)
                record(f"{drug}_{side}", anchor[side], actual,
                       abs(actual - anchor[side]) < 5e-4)
    return results


def check_k0_reproduction(k0: pd.DataFrame, stored: pd.DataFrame) -> dict:
    """Recomputed k=0 AUROC must match the stored G2 rows bit-tight (same box).

    ``k0`` carries the 21_g2 estimator (AUROC of the mean-over-seed scores),
    which is exactly how the stored era-matched values were produced.
    """
    merged = k0.merge(
        stored[stored.split.eq(SPLIT_NAME)][
            ["species", "drug", "model", "auroc_presence", "auroc_embedding", "n_train"]],
        on=["species", "drug", "model"], suffixes=("", "_stored"))
    ok_rows = merged[merged.status.eq("OK")]
    if len(ok_rows) == 0:
        raise SystemExit("k=0 reproduction: no OK rows to compare")
    diffs = {}
    for feat in ("presence", "embedding"):
        d = (ok_rows[f"auroc_{feat}"] - ok_rows[f"auroc_{feat}_stored"]).abs()
        diffs[f"max_abs_diff_{feat}"] = float(d.max())
    n_train_mismatch = int((ok_rows["n_train"] != ok_rows["n_train_stored"]).sum())
    results = {
        "n_ok_cells_compared": int(len(ok_rows)),
        "max_abs_diff_presence": diffs["max_abs_diff_presence"],
        "max_abs_diff_embedding": diffs["max_abs_diff_embedding"],
        "n_train_mismatches": n_train_mismatch,
        "tolerance": REPRO_TOL,
    }
    results["ok"] = bool(
        diffs["max_abs_diff_presence"] <= REPRO_TOL
        and diffs["max_abs_diff_embedding"] <= REPRO_TOL
        and n_train_mismatch == 0)
    if not results["ok"]:
        raise SystemExit(
            "k=0 reproduction FAILED: "
            f"{json.dumps(results, indent=2)} — aborting without writing")
    return results


# ---------------------------------------------------------------------------
# Sweep
# ---------------------------------------------------------------------------


def cell_species_drug(labels: pd.DataFrame) -> list[tuple[str, str]]:
    return [(s, d) for s in sorted(labels.species.unique())
            for d in sorted(labels.drug.unique())]


def run_sweep(m16, m20, labels, sp, records, lookup, pool_ids, k_grid, seeds,
              models, label_sha) -> tuple[pd.DataFrame, dict, pd.DataFrame]:
    """Nested k-injection sweep.

    Returns (curves, scores, k0_repro):
      curves   -- long per-seed AUROC rows (curve estimator, data_efficiency
                  precedent);
      scores   -- {(species, drug, model, feature, k): [score array per seed]}
                  kept in-run for the mean-score k=0 reproduction and the
                  paired bootstrap (21_g2 estimator);
      k0_repro -- mean-over-seed AUROC rows at k=0 for the fail-closed
                  reproduction against the stored era-matched CSV.
    """
    from sklearn.feature_extraction import DictVectorizer

    pool_set = set(pool_ids)
    subsets: dict[int, dict[int, list[str]]] = {
        seed: {k: nested_subset(pool_ids, k, seed) for k in k_grid} for seed in seeds}

    curve_rows: list[dict] = []
    scores: dict[tuple, list[np.ndarray]] = {}
    for species, drug in cell_species_drug(labels):
        cells = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
        tr_base = sp["train_idx"][np.isin(sp["train_idx"], cells)]
        te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
        if len(te):
            y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
        else:
            y_te = np.array([], dtype=int)
        cell_meta = {
            "split": SPLIT_NAME, "species": species, "drug": drug,
            "n_test": int(len(te)),
            "n_test_R": int(y_te.sum()) if len(te) else 0,
            "n_test_S": int(len(te) - y_te.sum()) if len(te) else 0,
            "labels_sha256": label_sha,
        }
        if len(te) == 0:
            for k in k_grid:
                for feature in ("presence", "embedding"):
                    for model in models:
                        curve_rows.append({
                            **cell_meta, "feature": feature, "model": model,
                            "k": int(k), "k_label": str(k), "seed": -1,
                            "n_train": int(len(tr_base)),
                            "n_train_base": int(len(tr_base)),
                            "n_injected_genomes": 0, "n_injected_rows": 0,
                            "auroc": float("nan"), "status": "NO_TEST_ROWS",
                            "in_macro": False})
            continue

        # label rows of pool genomes inside this cell (species already matches)
        inj_positions = np.array([
            i for i, g in enumerate(labels.genome_id)
            if g in pool_set and labels.species.iat[i] == species
            and labels.drug.iat[i] == drug
        ], dtype=int)
        inj_by_genome = {labels.genome_id.iat[i]: i for i in inj_positions}
        test_single = len(set(y_te)) < 2
        tr_base_genomes = labels.iloc[tr_base].genome_id.tolist()
        y_tr_base = labels.iloc[tr_base].sir.eq("R").to_numpy(dtype=int)

        for k in k_grid:
            k_label = "full" if k == k_grid[-1] and k not in K_GRID else str(k)
            for seed in seeds:
                subset = subsets[seed][k]
                # sorted so the injected block order — hence the fitted data —
                # depends only on the subset SET, not the permutation order
                inj_idx = np.sort(np.array(
                    [inj_by_genome[g] for g in subset if g in inj_by_genome], dtype=int))
                if len(inj_idx):
                    tr_aug = np.concatenate([tr_base, inj_idx])
                    y_tr = np.concatenate([
                        y_tr_base, labels.iloc[inj_idx].sir.eq("R").to_numpy(dtype=int)])
                else:
                    tr_aug = tr_base
                    y_tr = y_tr_base
                n_inj_rows = int(len(inj_idx))
                base = {**cell_meta, "k": int(k), "k_label": k_label, "seed": int(seed),
                        "n_train": int(len(tr_aug)), "n_train_base": int(len(tr_base)),
                        "n_injected_genomes": int(len(subset)),
                        "n_injected_rows": n_inj_rows}
                if len(tr_aug) == 0 or len(set(y_tr)) < 2:
                    for feature in ("presence", "embedding"):
                        for model in models:
                            curve_rows.append({**base, "feature": feature, "model": model,
                                               "auroc": float("nan"),
                                               "status": "UNAVAILABLE_CLASS_COUNTS",
                                               "in_macro": False})
                    continue
                if test_single:
                    for feature in ("presence", "embedding"):
                        for model in models:
                            curve_rows.append({**base, "feature": feature, "model": model,
                                               "auroc": float("nan"),
                                               "status": "SINGLE_CLASS_TEST",
                                               "in_macro": False})
                    continue

                aug_genomes = tr_base_genomes + [
                    labels.genome_id.iat[i] for i in inj_idx]
                # presence: per-(cell, k, seed) DictVectorizer fit on augmented train
                vectorizer = DictVectorizer(sparse=True)
                x_p_tr = vectorizer.fit_transform(
                    [records.get(g, {}) for g in aug_genomes])
                x_p_te = vectorizer.transform(
                    [records.get(g, {}) for g in labels.iloc[te].genome_id.tolist()])
                # embedding: lookup rows, zero-fill for unseen
                x_e_tr, miss_tr = m20.feature_matrix(lookup, aug_genomes)
                x_e_te, miss_te = m20.feature_matrix(
                    lookup, labels.iloc[te].genome_id.tolist())

                for model in models:
                    for feature, x_tr, x_te in (("presence", x_p_tr, x_p_te),
                                                ("embedding", x_e_tr, x_e_te)):
                        seed_scores = m16._seed_scores(model, x_tr, y_tr, x_te, (seed,))
                        scores.setdefault(
                            (species, drug, model, feature, int(k)), []).append(seed_scores[0])
                        aucs = [float(m16.metric_fn("auroc", y_te, s)) for s in seed_scores]
                        curve_rows.append({
                            **base, "feature": feature, "model": model,
                            "auroc": aucs[0], "status": "OK", "in_macro": True,
                            "n_missing_embedding": int(miss_tr + miss_te)})

    curves = pd.DataFrame(curve_rows)
    k0_repro = k0_reproduction_rows(m16, scores, labels, sp, models)
    return curves, scores, k0_repro


def k0_reproduction_rows(m16, scores: dict, labels: pd.DataFrame, sp,
                         models: tuple[str, ...]) -> pd.DataFrame:
    """Mean-over-seed AUROC at k=0 (the 21_g2 estimator) for every OK cell."""
    cells = sorted({(s, d) for (s, d, _m, _f, k) in scores if k == 0})
    rows = []
    for species, drug in cells:
        cell_idx = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
        tr = sp["train_idx"][np.isin(sp["train_idx"], cell_idx)]
        te = sp["test_idx"][np.isin(sp["test_idx"], cell_idx)]
        y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
        for model in models:
            key_p = (species, drug, model, "presence", 0)
            key_e = (species, drug, model, "embedding", 0)
            if key_p not in scores or key_e not in scores:
                continue
            mean_p = np.mean(np.stack(scores[key_p]), axis=0)
            mean_e = np.mean(np.stack(scores[key_e]), axis=0)
            rows.append({
                "species": species, "drug": drug, "model": model, "status": "OK",
                "n_train": int(len(tr)), "n_test": int(len(te)),
                "auroc_presence": float(m16.metric_fn("auroc", y_te, mean_p)),
                "auroc_embedding": float(m16.metric_fn("auroc", y_te, mean_e)),
            })
    return pd.DataFrame(rows)


def macro_curves(curves: pd.DataFrame, complete_cells: list[tuple[str, str]]) -> pd.DataFrame:
    """Cell-macro AUROC per (feature, model, k, seed) over the fixed cell set."""
    keys = pd.DataFrame(complete_cells, columns=["species", "drug"])
    merged = curves.merge(keys, on=["species", "drug"], how="inner")
    merged = merged[merged.status.eq("OK")]
    grouped = merged.groupby(["feature", "model", "k", "seed"], sort=True).auroc
    out = grouped.mean().rename("macro_auroc").reset_index()
    out["n_cells"] = grouped.size().to_numpy()
    bad = out[~out.n_cells.eq(len(complete_cells))]
    if len(bad):
        raise SystemExit(
            "complete-case violation: some (feature, model, k, seed) macro rests on "
            f"{sorted(bad.n_cells.unique())} cells, expected {len(complete_cells)}")
    return out


def summarise_macro(macro: pd.DataFrame, embed0_ref: dict[str, float]) -> pd.DataFrame:
    """3-seed mean +/- std per (feature, model, k) plus advantage vs embed0."""
    rows = []
    for (feature, model), grp in macro.groupby(["feature", "model"], sort=True):
        ref = embed0_ref[model]
        for k, sub in grp.groupby("k", sort=True):
            vals = sub.macro_auroc.to_numpy(dtype=float)
            rows.append({
                "feature": feature, "model": model, "k": int(k),
                "n_cells": int(sub.n_cells.iat[0]),
                "macro_mean": float(vals.mean()),
                "macro_std": float(vals.std(ddof=1)) if len(vals) > 1 else float("nan"),
                "embed0_ref": ref, "advantage_vs_embed0": float(ref - vals.mean()),
            })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Figure + report
# ---------------------------------------------------------------------------


def write_figure(summary: pd.DataFrame, models: tuple[str, ...], k_grid: list[int],
                 path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, len(models), figsize=(5 * len(models), 4.2), sharey=True)
    if len(models) == 1:
        axes = [axes]
    tick_labels = ["full" if k not in K_GRID else str(k) for k in k_grid]
    for ax, model in zip(axes, models, strict=True):
        sub = summary[summary.model.eq(model)]
        for feature, color in (("presence", "#4c78a8"), ("embedding", "#e45756")):
            s = sub[sub.feature.eq(feature)].sort_values("k")
            x = np.log10(s.k.to_numpy(dtype=float) + 1.0)
            ax.plot(x, s.macro_mean, "o-", color=color, label=feature, lw=1.6)
            ax.fill_between(x, s.macro_mean - s.macro_std, s.macro_mean + s.macro_std,
                            color=color, alpha=0.18, lw=0)
        ref = float(sub.embed0_ref.iat[0])
        ax.axhline(ref, color="k", ls="--", lw=1.0)
        ax.text(0.02, ref, " embed0", transform=ax.get_yaxis_transform(),
                va="bottom", fontsize=8)
        ax.set_xticks(np.log10(np.asarray(k_grid, dtype=float) + 1.0))
        ax.set_xticklabels(tick_labels, fontsize=7, rotation=45)
        ax.set_xlabel("k injected CTX-M carrier labels (log10(k+1))", fontsize=8)
        ax.set_title(f"{model} (macro over complete-case cells)", fontsize=9)
        ax.grid(alpha=0.25)
    axes[0].set_ylabel("AUROC (3-seed mean ± std)", fontsize=9)
    axes[0].legend(fontsize=8)
    fig.suptitle("C2 head-start: presence(label budget k) vs zero-label embedding",
                 fontsize=11)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fmt_k(k, k_full: int) -> str:
    if k is None or (isinstance(k, float) and not np.isfinite(k)):
        return "未追平"
    return f"全量({k_full})" if int(k) == int(k_full) else str(int(k))


def conclusion_text(catchup: pd.DataFrame, lead_sets: dict, k_full: int,
                    model: str) -> str:
    macro = catchup[catchup.scope.eq("macro")].set_index("model")
    r = macro.loc[model]
    lead_names = "、".join(d for _, d in lead_sets[model]) or "无"
    n_lead = fmt_k(r["N_leading"], k_full)
    n_all = fmt_k(r["N_all"], k_full)
    caught = r["N_leading"] is not None and (
        not isinstance(r["N_leading"], float) or np.isfinite(r["N_leading"]))
    if caught:
        lead_part = (f"在这 {int(r['n_leading_cells'])} 格的 macro 上，presence 需要 "
                     f"**N = {n_lead}** 个 CTX-M 共携带体标签才追平零标签嵌入")
        gloss = (f"即：嵌入买到的领先集中在 presence 塌方格上，其价格是 "
                 f"N = {n_lead} 个新家族标签（对数预算轴上面积 "
                 f"{r['adv_auc_leading_log']:+.3f} AUROC）。")
    else:
        lead_part = (f"在这 {int(r['n_leading_cells'])} 格的 macro 上，presence "
                     f"**到全量注入（k={k_full}）仍未追平**零标签嵌入")
        gloss = (f"即：嵌入买到的领先集中在 presence 塌方格上，且在本实验全部标签预算"
                 f"（直至 k={k_full}）内 presence 都未能买回——这段领先在测试范围内"
                 f"非卖品（对数预算轴上面积 {r['adv_auc_leading_log']:+.3f} AUROC）。")
    return (f"**{model}（主读数）**：macro 尺度（全部 {int(r['n_cells_all'])} 个完整案例格）"
            f"presence 的追平点 N = {n_all}；嵌入的领先其实只存在于其救回的 leading 格"
            f"（{lead_names}）上——{lead_part}。{gloss}")


def build_report(summary: pd.DataFrame, catchup: pd.DataFrame, delta: pd.DataFrame,
                 repro: dict, pool_census: dict, complete_cells: list[tuple[str, str]],
                 k_full: int, lead_sets: dict[str, list[tuple[str, str]]]) -> str:
    ks = sorted(summary.k.unique().tolist())

    def macro_line(model: str, feature: str) -> str:
        sub = summary[summary.model.eq(model) & summary.feature.eq(feature)]
        return "; ".join(f"k={int(r.k)}: {r.macro_mean:.3f}±{r.macro_std:.3f}"
                         for r in sub.sort_values("k").itertuples())

    macro_cu = catchup[catchup.scope.eq("macro")].set_index("model")
    per_cell = catchup[catchup.scope.eq("cell") & catchup.model.eq(PRIMARY_MODEL)]

    pool_rows = pool_census["per_drug"]
    pool_table = ["| drug | 池内标签行 | 池内基因组 | R | S |", "|---|---|---|---|---|"]
    for drug in sorted(pool_rows, key=lambda d: -pool_rows[d]["rows"]):
        p = pool_rows[drug]
        pool_table.append(f"| {drug} | {p['rows']} | {p['genomes']} | {p['R']} | {p['S']} |")

    lines = [
        "# C2 头名优势曲线：presence 攒多少个新家族标签才能追平零标签嵌入",
        "",
        "**性质**：era-matched 家族外推上的受控剂量-反应实验（post-hoc，非预注册），"
        "回答 rescue_decomposition 遗留的「presence 要攒多少个新家族标签才能追平嵌入」。"
        "**不改任何既有数字**：`data/processed/splits*/`、`results/embed_baseline/`、"
        "`results/era_matched/` 全部只读；产物全部落 `results/head_start/`。协议主体"
        "沿用 21_g2/era_matched_eval（seeds 42/43/44、per-cell DictVectorizer presence、"
        "冻结 ESMC-600M 基因组嵌入、logreg 主读数）；曲线为逐 seed AUROC 的 3-seed "
        "mean±std（data_efficiency 先例），k=0 复现与逐格 paired bootstrap"
        "（B=10,000，grouped，BOOT_SEED 42）用 mean-over-seed scores（21_g2 估计量）。",
        "",
        "## 0. 输入与 k=0 自洽（fail-closed，先查后算）",
        "",
        f"- 存储 headline（`paired_delta_era_matched.csv`，{repro['n_ok_cells_compared']} 个 OK 格逐一比对）："
        f"presence 最大 |Δ| = {repro['max_abs_diff_presence']:.2e}，embedding 最大 |Δ| = "
        f"{repro['max_abs_diff_embedding']:.2e}，n_train 不符行 = {repro['n_train_mismatches']}"
        f"（容差 {REPRO_TOL:.0e}）—— **{'PASS' if repro['ok'] else 'FAIL'}**（重算 k=0 与存储逐位一致）；",
        "- 注入池 census：全窗口 holdout-free CTX-M 共携带体按 species = "
        + "、".join(f"{sp_} {n}" for sp_, n in
                    sorted(pool_census["full_pool_by_species"].items(), key=lambda kv: -kv[1]))
        + f"（Kp 为主但评分格全为 Ec，故池取 Ec-only）；Ec 池 = {pool_census['n_pool']} 基因组"
        f"（holdout 剔除、与冻结 train/test 逐位不相交；窗口内 pure Ec CTX-M "
        f"{pool_census['n_pure_ctxm_window']} 个 = 冻结 test {pool_census['n_test_genomes']} 个，"
        "逐一对应、不可注入）；每基因组标签行均值 "
        f"{pool_census['labels_per_genome_mean']:.2f}，全量 k={k_full} → "
        f"{pool_census['total_label_rows']} 个 genome×drug 标签行；",
        f"- 完整案例格集（k=0 已 OK、macro 全程固定，n={len(complete_cells)}）："
        + "、".join(f"{sp_}/{dr}" for sp_, dr in complete_cells) + "。",
        "",
        "## 1. 协议",
        "",
        f"- 主战场：冻结 `family_era_matched`（train=纯 TEM/SHV {pool_census['n_train_genomes']} 基因组，"
        f"test=纯 CTX-M {pool_census['n_test_genomes']} 基因组，era 窗口 "
        f"[{pool_census['era_window'][0]}, {pool_census['era_window'][1]}]、year-TVD 0.09）；test 全程不动；",
        f"- 注入系列：k ∈ {{{', '.join(str(k) for k in ks[:-1])}, 全量={k_full}}}，k 计 **CTX-M 共携带体基因组数**"
        "（每基因组贡献其持有的全部 drug 标签行）；每个 seed 内嵌套（前缀子集），"
        "k=0=纯外推、k=全量=整池（三 seed 同池同序 → 该点 std 仅来自模型随机性）；",
        "- 对照线 = **嵌入模型 k=0（零标签基准）**；嵌入随 k 的曲线同跑（同一注入、同一 seed）；",
        "- 核心读数：追平点 N（presence 曲线均值首次 ≥ embed0 线的最小 k）——"
        "macro（全部完整案例格，基准 = 全部完整案例格的 embed0 macro）与 **leading 集**"
        "（本切分 k=0 存储值上 embed>presence 的格，看扫描前已定；基准 = 该 leading 集"
        "自己的 embed0 macro，同一细胞群上的零标签线）双口径；外加领先面积 "
        "AUC = ∫(embed0 − presence(k)) dlog10(k+1) / log-span。",
        "",
        "### 1.1 Ec-only 注入池按 drug 构成（池以 Kp 为主、评分格全 Ec，故逐 drug 核查）",
        "",
        *pool_table,
        "",
        "（注入按基因组计 k；某基因组在某 drug 无标签行则该格不吸收它——"
        "逐格实现行数见 `curves.csv` 的 `n_injected_rows`。池内 cefpodoxime 全 R、"
        "ceftazidime/avibactam 全 S 等退化构成照实记录，不作平衡化处理。）",
        "",
        "## 2. 核心读数",
        "",
        "### 2.1 追平点（macro 与 leading 集；3-seed 均值口径）",
        "",
        "| model | 完整案例格 macro N | leading 集 | leading 格数 | leading embed0 线 | leading 集 N | leading AUC（log 轴归一） | 全量点 presence | 全量点 embed(k) |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for model in MODELS:
        r = macro_cu.loc[model]
        lead_cells_txt = "、".join(d for _, d in lead_sets[model]) or "—"
        lead_ref_txt = (f"{r['embed0_ref_leading']:.3f}"
                        if pd.notna(r["embed0_ref_leading"]) else "—")
        lines.append(
            f"| {model} | {fmt_k(r['N_all'], k_full)} | {lead_cells_txt} | {int(r['n_leading_cells'])} | "
            f"{lead_ref_txt} | {fmt_k(r['N_leading'], k_full)} | {r['adv_auc_leading_log']:+.3f} | "
            f"{r['presence_full_macro']:.3f} | {r['embedding_full_macro']:.3f} |")

    lines += [
        "",
        "### 2.2 逐格追平点（logreg 主读数；embed0 线 = 存储 k=0 嵌入 AUROC）",
        "",
        "| cell | presence k=0 | embed0 线 | 追平点 N_cell | 全量 presence | 全量是否追平 | ΔCI@全量 |",
        "|---|---|---|---|---|---|---|",
    ]
    for r in per_cell.sort_values(["species", "drug"]).itertuples():
        drow = delta[(delta.model.eq(PRIMARY_MODEL)) & delta.k.eq(k_full)
                     & delta.species.eq(r.species) & delta.drug.eq(r.drug)]
        ci_txt = "—"
        if len(drow) and pd.notna(drow.delta_ci_lo.iat[0]):
            ci_txt = f"[{drow.delta_ci_lo.iat[0]:+.3f}, {drow.delta_ci_hi.iat[0]:+.3f}]"
        lines.append(
            f"| {r.drug} | {r.presence_k0:.3f} | {r.embed0:.3f} | {fmt_k(r.N_cell, k_full)} | "
            f"{r.presence_full:.3f} | {'是' if r.caught_by_full else '否'} | {ci_txt} |")

    lines += [
        "",
        "（ΔCI = presence(k) − embed0 的逐格 grouped paired bootstrap 95% CI，"
        "完整逐 k 值在 `paired_delta_vs_embed0.csv`。）",
        "",
        "### 2.3 macro 曲线摘要（3-seed mean±std）",
        "",
        f"- logreg presence：{macro_line(PRIMARY_MODEL, 'presence')}；",
        f"- logreg embedding：{macro_line(PRIMARY_MODEL, 'embedding')}；",
        f"- rf presence：{macro_line('rf', 'presence')}；",
        f"- xgb presence：{macro_line('xgb', 'presence')}。",
        "",
        "![curves](fig_head_start.png) — `fig_head_start.png`（dpi=200；三模型面板，"
        "presence/embedding 曲线 ±3-seed std，虚线 = embed0 零标签基准）。",
        "",
        "## 3. 一句话结论（嵌入买到前 N 个标签的领先）",
        "",
        conclusion_text(catchup, lead_sets, k_full, PRIMARY_MODEL),
        "",
        "## 4. 限制与遗留",
        "",
        "1. **注入的是共携带体标签**：窗口内纯 CTX-M 全部是冻结 test（417/417），"
        "唯一合法的 train 侧 CTX-M 携带体是共携带体（CTX-M+TEM/SHV/OXA/KPC 等）——"
        "presence 在学到 CTX-M 列的同时也看到共携带的已知家族列，这是真实标注过程的形状，"
        "但不是「纯新家族单标签」的理想化；",
        "2. **小 k 方差如实报**：k≤10 的 3-seed std 反映子集抽取方差（对数轴前段每个 decade "
        "只有 2–3 个网格点），追平点落在小 k 时应读作区间而非点；k=全量三 seed 同池同序，"
        "std 只剩模型随机性（logreg 为 0）；",
        "3. **无 bootstrap 的 macro 差**：扫描本身沿用 data_efficiency 先例不做 macro 级 "
        "bootstrap；每个 k 的逐格 Δ CI（vs embed0）在 `paired_delta_vs_embed0.csv`，"
        "macro 级推断留待预注册复验；",
        "4. **单一家族、单一切分**：CTX-M→TEM/SHV 一个方向、family_era_matched 一个切分；"
        "追平点 N 不外推到第二个家族或 time/random 折（原 family 折对照未跑，见遗留）；",
        "5. **leading 集是数据定义的**（k=0 存储值 embed>presence），看扫描前已固定、"
        "但仍是 post-hoc 分组，多重比较未校正；",
        "6. rf/xgb 嵌入侧跨机器漂移风险照旧（rescue_decomposition 已知）——"
        "本机 k=0 重算已逐位复现存储值（§0），跨机引用需带敏感性注记；",
        "7. **遗留**：原 family 折（未 era 匹配）的同款剂量-反应对照未跑；"
        "注入池 Kp 侧 2014 个共携带体因该切分 Kp 格全无 test 行而未使用"
        "（评分格全为 Ec，注入 Kp 不进入任何被评分格）。",
        "",
        "## 5. 产物与复现",
        "",
        "- 重建：`.venv/bin/python experiments/head_start_eval.py`"
        "（先 fail-closed 校验存储 headline 与 k=0 重算，任一漂移即 abort，不落盘）；",
        "- `curves.csv` / `summary.csv` / `catchup_points.csv` / "
        "`paired_delta_vs_embed0.csv` / `fig_head_start.png` / `provenance.json` "
        "均附 sha256 sidecar；provenance.json 含全部输入哈希、注入池 census、"
        "协议参数与 anchor 检查结果。",
        "",
    ]
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--split-dir", type=Path, default=DEFAULT_SPLIT_DIR)
    ap.add_argument("--stored-delta", type=Path, default=DEFAULT_STORED_DELTA)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--models", default=",".join(MODELS))
    ap.add_argument("--seeds", default=",".join(str(s) for s in SEEDS))
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--self-check", action="store_true",
                    help="pure-logic self-test; reads no repository artifact")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()

    m15 = load_script("amr_15_splits", REPO / "scripts/15_make_splits.py")
    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
    models = tuple(args.models.split(","))
    seeds = tuple(int(s) for s in args.seeds.split(","))
    if set(models) - set(MODELS):
        raise SystemExit("unknown model")
    if args.n_boot < 1:
        raise SystemExit("invalid bootstrap count")
    if not args.features.is_file():
        raise SystemExit(f"feature cache not found: {args.features}")

    labels, genomes = m15.load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    split_npz = args.split_dir / (SPLIT_NAME + ".npz")
    split_json = args.split_dir / (SPLIT_NAME + ".json")
    sp, contract = m16.verified_split(split_npz, labels, label_sha)
    window = tuple(int(x) for x in contract["era_window"])

    # ---- fail-closed: stored anchors BEFORE anything else ------------------
    stored = pd.read_csv(args.stored_delta, dtype={"drug": str})
    anchors = check_stored_anchors(stored)

    # ---- injection pool (co-carriers only; pure CTX-M IS the frozen test) ---
    test_genomes = set(labels.iloc[sp["test_idx"]].genome_id)
    train_genomes = set(labels.iloc[sp["train_idx"]].genome_id)
    pool_ids = build_injection_pool(genomes, window,
                                    exclude_ids=test_genomes | train_genomes)
    k_full = len(pool_ids)
    k_grid = sorted(set(K_GRID) | {0, k_full})
    if k_full < max(K_GRID):
        raise SystemExit(f"pool too small for the k grid: {k_full} < {max(K_GRID)}")

    # pool census: full in-window co-carrier pool by species (context) + the
    # Ec-only pool per drug (the composition the task requires us to record)
    years_all = pd.to_numeric(genomes.collection_year, errors="coerce")
    fams = genomes.families.map(family_of)
    window_co = genomes[genomes.holdout_reason.eq("")
                        & fams.map(lambda f: "CTX-M" in f)
                        & ~fams.map(lambda f: f == frozenset({"CTX-M"}))
                        & years_all.ge(window[0]) & years_all.le(window[1])]
    full_pool_by_species = {str(k): int(v) for k, v in
                            window_co.species.value_counts().items()}
    pure_ctxm_window = int((
        genomes.holdout_reason.eq("") & fams.map(lambda f: f == frozenset({"CTX-M"}))
        & years_all.ge(window[0]) & years_all.le(window[1])
        & genomes.species.eq(POOL_SPECIES)).sum())
    pool_labels = labels[labels.genome_id.isin(set(pool_ids))]
    per_drug: dict[str, dict] = {}
    for drug, grp in pool_labels.groupby("drug"):
        per_drug[str(drug)] = {
            "rows": int(len(grp)), "genomes": int(grp.genome_id.nunique()),
            "R": int(grp.sir.eq("R").sum()), "S": int(grp.sir.eq("S").sum())}

    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    lookup, feat_prov = m20.load_feature_lookup(args.features)
    if feat_prov.get("labels_sha256") != label_sha:
        raise SystemExit("stale feature cache: labels_sha256 mismatch")

    # cross-check family_of against the frozen split builder (defensive)
    m32 = load_script("amr_32_era", REPO / "scripts" / "32_era_matched_splits.py")
    if not all(m32.family_of(s) == family_of(s) for s in genomes.families.unique()):
        raise SystemExit("family_of diverged from scripts/32_era_matched_splits.py")

    # ---- sweep --------------------------------------------------------------
    curves, scores, k0_repro = run_sweep(
        m16, m20, labels, sp, records, lookup, pool_ids, k_grid, seeds, models, label_sha)
    repro = check_k0_reproduction(k0_repro, stored)

    # ---- complete-case cells + macro curves ---------------------------------
    ok_k0 = curves[curves.k.eq(0) & curves.status.eq("OK")]
    complete_cells = sorted(ok_k0[["species", "drug"]].drop_duplicates()
                            .itertuples(index=False, name=None))
    if not complete_cells:
        raise SystemExit("no complete-case cells at k=0")
    macro = macro_curves(curves, complete_cells)
    embed0_ref = {
        m: float(macro[(macro.feature.eq("embedding")) & (macro.model.eq(m))
                       & macro.k.eq(0)].macro_auroc.mean())
        for m in models}
    summary = summarise_macro(macro, embed0_ref)

    # ---- per-cell paired bootstrap Δ vs embed0 (mean-score estimator) ------
    delta_rows = []
    for model in models:
        for k in k_grid:
            for species, drug in complete_cells:
                key_p = (species, drug, model, "presence", int(k))
                key_e = (species, drug, model, "embedding", 0)
                if key_p not in scores or key_e not in scores:
                    continue
                mean_p = np.mean(np.stack(scores[key_p]), axis=0)
                mean_e = np.mean(np.stack(scores[key_e]), axis=0)
                cell_idx = np.flatnonzero(labels.species.eq(species)
                                          & labels.drug.eq(drug))
                te = sp["test_idx"][np.isin(sp["test_idx"], cell_idx)]
                y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
                groups = sp["group_ids"][te]
                point, lo, hi = m16.paired_bootstrap_delta(
                    y_te, mean_p, mean_e, "auroc",
                    n_boot=args.n_boot, seed=m16.BOOT_SEED, groups=groups)
                cell_curves = curves[curves.status.eq("OK")
                                     & curves.model.eq(model)
                                     & curves.species.eq(species)
                                     & curves.drug.eq(drug)]
                pres_seeds = cell_curves[cell_curves.feature.eq("presence")
                                         & cell_curves.k.eq(k)].auroc
                emb0_seeds = cell_curves[cell_curves.feature.eq("embedding")
                                         & cell_curves.k.eq(0)].auroc
                delta_rows.append({
                    "split": SPLIT_NAME, "model": model, "k": int(k),
                    "k_label": "full" if k == k_full else str(k),
                    "species": species, "drug": drug, "n_test": int(len(te)),
                    "auroc_presence_seed_mean": float(pres_seeds.mean()),
                    "auroc_embed0_seed_mean": float(emb0_seeds.mean()),
                    "delta_auroc": float(point), "delta_ci_lo": float(lo),
                    "delta_ci_hi": float(hi), "n_boot": int(args.n_boot),
                })
    delta = pd.DataFrame(delta_rows)

    # ---- catch-up points ----------------------------------------------------
    catchup_rows = []
    lead_sets = {m: leading_cells(stored, m) for m in models}
    ks_sorted = sorted(k_grid)
    for model in models:
        sub = summary[summary.model.eq(model)]
        pres = sub[sub.feature.eq("presence")].sort_values("k")
        emb = sub[sub.feature.eq("embedding")].sort_values("k")
        ks_p = pres.k.tolist()
        n_all = catchup_k(ks_p, pres.macro_mean.tolist(), embed0_ref[model])
        lead = lead_sets[model]
        n_lead = None
        adv_log = adv_lin = float("nan")
        lead_ref = float("nan")
        pres_full_macro = float(pres.macro_mean.iloc[-1])
        emb_full_macro = float(emb.macro_mean.iloc[-1])
        if lead:
            lead_keys = pd.DataFrame(lead, columns=["species", "drug"])
            ok_curves = curves[curves.status.eq("OK")]
            merged = ok_curves[ok_curves.model.eq(model)
                               & ok_curves.feature.eq("presence")].merge(
                lead_keys, on=["species", "drug"])
            lead_macro = merged.groupby("k").auroc.mean().reindex(ks_p)
            # the leading set is priced against ITS OWN zero-label embedding
            # line (same cells), not the all-cell embed0 macro
            merged_e0 = ok_curves[ok_curves.model.eq(model)
                                  & ok_curves.feature.eq("embedding")
                                  & ok_curves.k.eq(0)].merge(
                lead_keys, on=["species", "drug"])
            lead_ref = float(merged_e0.auroc.mean())
            n_lead = catchup_k(ks_p, lead_macro.tolist(), lead_ref)
            adv_log, _ = advantage_auc(ks_p, lead_macro.tolist(),
                                       lead_ref, axis="log")
            adv_lin, _ = advantage_auc(ks_p, lead_macro.tolist(),
                                       lead_ref, axis="linear")
        # per-seed catch-up on the full macro (variance honesty at small k)
        per_seed: dict[int, int | None] = {}
        for seed in seeds:
            sub_s = macro[macro.model.eq(model) & macro.feature.eq("presence")
                          & macro.seed.eq(seed)].sort_values("k")
            e0_s = macro[macro.model.eq(model) & macro.feature.eq("embedding")
                         & macro.k.eq(0) & macro.seed.eq(seed)].macro_auroc
            per_seed[int(seed)] = catchup_k(
                sub_s.k.tolist(), sub_s.macro_auroc.tolist(), float(e0_s.iat[0]))
        catchup_rows.append({
            "scope": "macro", "model": model,
            "n_cells_all": len(complete_cells), "n_leading_cells": len(lead),
            "leading_cells": ";".join(f"{s}/{d}" for s, d in lead),
            "species": "", "drug": "",
            "embed0_ref": embed0_ref[model],
            "embed0_ref_leading": lead_ref,
            "N_all": n_all, "N_leading": n_lead,
            "N_all_seed42": per_seed.get(42), "N_all_seed43": per_seed.get(43),
            "N_all_seed44": per_seed.get(44),
            "adv_auc_leading_log": adv_log, "adv_auc_leading_linear": adv_lin,
            "presence_full_macro": pres_full_macro,
            "embedding_full_macro": emb_full_macro,
            "caught_by_full_leading": bool(n_lead is not None),
            "presence_k0": float("nan"), "embed0": float("nan"),
            "N_cell": None, "presence_full": float("nan"),
            "caught_by_full": None, "n_cells": len(complete_cells),
        })
    catchup = pd.DataFrame(catchup_rows)

    # per-cell catch-up table (primary model)
    ok_curves = curves[curves.status.eq("OK")]
    per_cell_rows = []
    for species, drug in complete_cells:
        pres = ok_curves[ok_curves.feature.eq("presence")
                         & ok_curves.model.eq(PRIMARY_MODEL)
                         & ok_curves.species.eq(species)
                         & ok_curves.drug.eq(drug)]
        e0 = ok_curves[ok_curves.feature.eq("embedding")
                       & ok_curves.model.eq(PRIMARY_MODEL)
                       & ok_curves.k.eq(0)
                       & ok_curves.species.eq(species)
                       & ok_curves.drug.eq(drug)]
        mean_by_k = pres.groupby("k").auroc.mean().reindex(ks_sorted)
        ref = float(e0.auroc.mean())
        n_cell = catchup_k(ks_sorted, mean_by_k.tolist(), ref)
        k0_val = float(mean_by_k.loc[0])
        full_val = float(mean_by_k.iloc[-1])
        per_cell_rows.append({
            "scope": "cell", "model": PRIMARY_MODEL,
            "species": species, "drug": drug, "n_cells": 1,
            "n_leading_cells": int(ref > k0_val),
            "leading_cells": drug if ref > k0_val else "",
            "embed0": ref, "presence_k0": k0_val,
            "embed0_ref_leading": float("nan"),
            "N_cell": n_cell, "presence_full": full_val,
            "caught_by_full": bool(np.isfinite(full_val) and full_val >= ref),
            "N_all": None, "N_leading": None,
            "N_all_seed42": None, "N_all_seed43": None, "N_all_seed44": None,
            "adv_auc_leading_log": float("nan"),
            "adv_auc_leading_linear": float("nan"),
            "presence_full_macro": float("nan"),
            "embedding_full_macro": float("nan"),
            "caught_by_full_leading": None,
        })
    catchup = pd.concat([catchup, pd.DataFrame(per_cell_rows)], ignore_index=True)

    # ---- figure + outputs ---------------------------------------------------
    args.out_dir.mkdir(parents=True, exist_ok=True)
    out_curves = args.out_dir / "curves.csv"
    out_summary = args.out_dir / "summary.csv"
    out_catchup = args.out_dir / "catchup_points.csv"
    out_delta = args.out_dir / "paired_delta_vs_embed0.csv"
    out_fig = args.out_dir / "fig_head_start.png"
    out_md = args.out_dir / "head_start.md"
    out_prov = args.out_dir / "provenance.json"
    curves.to_csv(out_curves, index=False)
    summary.to_csv(out_summary, index=False)
    catchup.to_csv(out_catchup, index=False)
    delta.to_csv(out_delta, index=False)
    write_figure(summary, models, k_grid, out_fig)

    pool_census = {
        "n_pool": k_full, "species": POOL_SPECIES, "era_window": list(window),
        "full_pool_by_species": full_pool_by_species,
        "n_pure_ctxm_window": pure_ctxm_window,
        "n_train_genomes": len(train_genomes), "n_test_genomes": len(test_genomes),
        "total_label_rows": int(len(pool_labels)),
        "labels_per_genome_mean": float(pool_labels.groupby("genome_id").size().mean()),
        "per_drug": per_drug,
        "selection": ("holdout-free in-window CTX-M co-carriers of the scored "
                      "species, disjoint from frozen train/test; pure CTX-M is "
                      "the frozen test itself and can never be injected; the "
                      "full window pool is Kp-dominated but every scored cell "
                      "on this split is Escherichia coli, so the pool is Ec-only"),
    }
    provenance = {
        "generated_by": "experiments/head_start_eval.py",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "question": ("C2 head-start: labelled CTX-M carriers presence needs to "
                     "catch the zero-label embedding on family_era_matched"),
        "inputs": {
            "labels": {"path": str(args.labels), "sha256": label_sha},
            "inventory": {"path": str(args.inventory),
                          "sha256": sha256_file(args.inventory)},
            "features": {"path": str(args.features),
                         "sha256": sha256_file(args.features),
                         "labels_sha256": feat_prov.get("labels_sha256", "")},
            "split_npz": {"path": str(split_npz), "sha256": sha256_file(split_npz)},
            "split_json": {"path": str(split_json), "sha256": sha256_file(split_json)},
            "stored_delta": {"path": str(args.stored_delta),
                             "sha256": sha256_file(args.stored_delta)},
        },
        "protocol": {
            "seeds": list(seeds), "models": list(models),
            "primary_model": PRIMARY_MODEL,
            "k_grid": k_grid,
            "k_unit": "labelled CTX-M co-carrier GENOMES injected to train",
            "nested_subsets": ("per-seed rng.default_rng(seed).permutation prefix, "
                               "nested in k; injected block sorted by label index "
                               "so the fitted data depends only on the subset set"),
            "k0_and_full_seed_note": ("subsets identical across seeds at k=0 and "
                                      "k=full; seed spread there is model "
                                      "randomness only"),
            "presence": ("per (cell,k,seed) DictVectorizer fit on augmented train "
                         "(16/21 identical)"),
            "embedding": ("genome_features_esmc600m.npz lookup, zero-fill for "
                          "unseen"),
            "curve_estimator": ("per-seed AUROC, summarised as 3-seed mean +/- std "
                                "(data_efficiency precedent)"),
            "k0_reproduction_and_bootstrap_estimator": (
                "AUROC of mean-over-seed scores (21_g2 estimator)"),
            "catchup_definition": ("smallest k with presence mean AUROC >= the "
                                   "embed0 reference; macro scope: all-cell "
                                   "embed0 macro; leading scope: the leading "
                                   "set's own embed0 macro (same cells)"),
            "leading_cells_scope": ("per model, stored k=0 embed > presence "
                                    "among status-OK rows of the "
                                    "family_era_matched split ONLY "
                                    "(family_era_double_new excluded)"),
            "advantage_auc": ("trapezoid of (embed0 - presence(k)) over "
                              "log10(k+1), normalised by the log-span, using "
                              "the scope's own embed0 reference; "
                              "negative = presence leads"),
            "bootstrap": (f"per-cell paired grouped bootstrap B={args.n_boot}, "
                          "BOOT_SEED 42, Delta(k)=presence(k)-embed0; "
                          "no macro bootstrap"),
            "complete_case_cells": [f"{s}/{d}" for s, d in complete_cells],
        },
        "pool_census": pool_census,
        "anchor_checks": anchors,
        "k0_reproduction": repro,
        "leading_cells": {m: [f"{s}/{d}" for s, d in lead_sets[m]] for m in models},
        "embed0_macro_refs": embed0_ref,
        "outputs": {"curves": str(out_curves), "summary": str(out_summary),
                    "catchup": str(out_catchup), "delta": str(out_delta),
                    "figure": str(out_fig), "report": str(out_md)},
    }
    out_prov.write_text(json.dumps(provenance, indent=2) + "\n")

    md = build_report(summary, catchup, delta, repro, pool_census,
                      complete_cells, k_full, lead_sets)
    out_md.write_text(md)

    for path in (out_curves, out_summary, out_catchup, out_delta, out_fig,
                 out_md, out_prov):
        digest = sha256_file(path)
        path.with_suffix(path.suffix + ".sha256").write_text(
            f"{digest}  {path.name}\n")
    print(f"wrote {len(curves)} curve rows, {len(delta)} delta rows to {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
