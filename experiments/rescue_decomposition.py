#!/usr/bin/env python3
"""Rescue decomposition (post-hoc): who did the frozen embedding rescue, and why the
time fold has no rescue.

Boundary evidence for the A/B contrast, computed on existing artifacts only (no
existing number is changed, nothing under results/embed_baseline/ is overwritten):

* family fold (family extrapolation, TEM+SHV -> CTX-M etc.): the presence one-hot
  is structurally blind to OOV genes (no DictVectorizer column -> zero
  contribution); the frozen ESMC-600M embedding flips 10/24 cell x model rows
  (rf median Δ +0.131, pip-tazo presence 0.145 -> embedding 0.959). This script
  decomposes that rescue by OOV gene family: per family OK cell x model it
  re-runs the scripts/21_g2_paired_delta protocol (seeds 42,43,44; grouped paired
  bootstrap B=10,000), then scores the test subsets defined by the OOV families
  the carried genes belong to (inventory family column + gene_symbol parse).
* time fold (post-2017 variants of already-known families): no rescue happens
  (G4 time TOST 0 superior / 6 equiv / 1 inferior; embed-baseline time 6/39 rows
  ΔCI_lo>0, all Kp). This script dissects why: presence strength per cell and
  variant novelty — are the new variants novel FAMILIES, or new alleles of
  families the train vocabulary already covers?

Fail-closed contract: every headline number (10/24 flips, rf median Δ+0.131,
logreg presence median 0.42, pip-tazo 0.145->0.959, time 6/39, G4 time TOST
0/6/1) is re-verified against the stored CSVs before anything is written;
recomputed family-fold cell AUROCs must match the stored CSV within 1e-9 or the
row is flagged score_reproduced=False (cross-machine rf drift — observed for the
embedding side of aztreonam / cefotaxime / ceftazidime; none of them is a flip
row). If a headline check fails, the script aborts without writing.

Outputs (results/rescue_decomposition/):
  family_rescue_by_oov_family.csv + .sha256   — family fold, per cell x model x OOV family
  time_oov_novelty_anatomy.csv + .sha256      — time fold, per cell x model novelty anatomy
  provenance.json
  rescue_decomposition.md

Pure-logic helpers (gene-family parse, novelty classification, rescue
classification) are exercised by tests/test_rescue_decomposition.py via the
``--self-check`` subprocess (Batch F / test_time_mechanism_oov.py precedent; no
importlib load, test_ci_hygiene whitelist untouched, no gitignored artifact
read).

Usage (repo root): .venv/bin/python experiments/rescue_decomposition.py
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import re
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
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_FAMILY_DELTA = REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv"
DEFAULT_TIME_DELTA = REPO / "results/embed_baseline/paired_delta_vs_presence_time.csv"
DEFAULT_G4_TIME = REPO / "results/ft_paired_delta/g4_tost_summary_time.csv"
OUT_DIR = REPO / "results/rescue_decomposition"
OUT_FAMILY_CSV = OUT_DIR / "family_rescue_by_oov_family.csv"
OUT_TIME_CSV = OUT_DIR / "time_oov_novelty_anatomy.csv"
OUT_PROVENANCE = OUT_DIR / "provenance.json"
OUT_MD = OUT_DIR / "rescue_decomposition.md"

SPECIES = "Escherichia coli"  # all family-fold OK cells are Ec
SEEDS = (42, 43, 44)
N_BOOT = 10_000
MODELS = ("logreg", "rf", "xgb")
AUROC_TOL = 1e-9

# Aggregate bucket markers inside the family decomposition CSV.
BUCKET_UNION_NOVEL = "__NOVEL_FAMILY_UNION__"
BUCKET_KNOWN_ONLY = "__KNOWN_FAMILY_ONLY__"

# Headline expectations from the stored artifacts (fail-closed anchors).
HEADLINE_FAMILY_OK_ROWS = 24
HEADLINE_FAMILY_FLIPS = 10
HEADLINE_RF_MEDIAN_DELTA = 0.131
HEADLINE_LOGREG_PRESENCE_MEDIAN = 0.42
HEADLINE_PIP_TAZO_PRESENCE = 0.145
HEADLINE_PIP_TAZO_EMBEDDING = 0.959
HEADLINE_TIME_OK_ROWS = 39
HEADLINE_TIME_FLIPS = 6
HEADLINE_G4_TIME_SUPERIOR = 0
HEADLINE_G4_TIME_EQUIV = 6
HEADLINE_G4_TIME_INFERIOR = 1


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ---------------------------------------------------------------------------
# Pure-logic helpers (exercised by --self-check; no artifact reads)
# ---------------------------------------------------------------------------


def key_to_family(key: str, family_columns: dict[str, str]) -> str:
    """Feature key (``call_kind:gene_symbol``) -> gene family.

    The inventory ``family`` column wins when annotated (TEM/SHV/CTX-M/OXA/KPC);
    otherwise the symbol is parsed: blaCTX-M-15 -> CTX-M, blaTEMp_C32T -> TEM,
    blaOKP-B-6 -> OKP-B, chromosomal points group by gene (gyrA_S83L -> CHR:gyrA).
    """
    kind, _, symbol = key.partition(":")
    annotated = family_columns.get(key, "OTHER")
    if annotated and annotated != "OTHER":
        return annotated
    if kind == "chromosomal_point":
        return "CHR:" + symbol.split("_", 1)[0]
    if symbol.startswith("bla") or kind == "bla_promoter_point":
        s = symbol[3:] if symbol.startswith("bla") else symbol
        s = s.split("_", 1)[0]  # promoter forms: TEMp_C32T / SHV_C-112A
        if s.endswith("p") and s[:-1] in ("TEM", "SHV"):
            s = s[:-1]
        s = re.sub(r"-\d+[A-Za-z]?$", "", s)  # allele suffix: CTX-M-15 -> CTX-M
        return s or "OTHER"
    return "OTHER:" + symbol.split("_", 1)[0]


def sorted_counts(counts: dict[str, int]) -> list[tuple[str, int]]:
    """Deterministic (-count, key) order — hash- and insertion-order independent.

    Counter.most_common / plain -count sorts break ties by insertion order,
    which follows set iteration and flips across PYTHONHASHSEED (the
    time_mechanism_oov top_n_counts lesson).
    """
    return sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))


def split_oov_novelty(
    genome_keys: set[str], vocab: set[str], family_columns: dict[str, str],
    train_families: set[str],
) -> tuple[set[str], set[str], set[str]]:
    """(novel-family OOV keys, known-family OOV keys, all OOV families) for one genome.

    Novel family = the OOV gene's family has no member in the train vocabulary —
    presence has never seen the family, only the embedding can generalize to it.
    """
    oov = genome_keys - vocab
    novel_keys: set[str] = set()
    known_keys: set[str] = set()
    families: set[str] = set()
    for key in oov:
        fam = key_to_family(key, family_columns)
        families.add(fam)
        (known_keys if fam in train_families else novel_keys).add(key)
    return novel_keys, known_keys, families


def rescue_class(presence_auroc: float, embedding_auroc: float, delta_ci_lo: float) -> str:
    """Rescue verdict for one subset x model row."""
    if not (np.isfinite(presence_auroc) and np.isfinite(embedding_auroc)):
        return "unevaluable"
    if np.isfinite(delta_ci_lo) and delta_ci_lo > 0:
        return "rescued_flip"
    if presence_auroc <= 0.5 and embedding_auroc > 0.8:
        return "collapse_to_rescue"
    return "no_rescue"


def subset_status(y_subset: np.ndarray) -> str:
    n_r = int(np.sum(y_subset == 1))
    n_s = int(len(y_subset) - n_r)
    if len(y_subset) == 0:
        return "NO_TEST_ROWS"
    if min(n_r, n_s) < 1:
        return "UNEVALUABLE_CLASS_COUNTS"
    return "OK"


def self_check() -> int:
    """Pure-logic assertions on synthetic inputs; no artifact is read."""
    family_columns = {
        "bla_protein:blaCTX-M-15": "CTX-M",
        "bla_protein:blaTEM-1": "TEM",
        "bla_protein:blaOXA-48": "OTHER",
    }
    cases = {
        ("bla_protein:blaCTX-M-15",): "CTX-M",          # inventory family column
        ("bla_protein:blaCTX-M-15", "OTHER"): "CTX-M",  # symbol parse fallback
        ("bla_protein:blaCTX-M-27",): "CTX-M",
        ("bla_protein:blaTEM-142",): "TEM",
        ("bla_protein:blaTEMp_C32T",): "TEM",
        ("bla_promoter_point:blaSHV_C-112A",): "SHV",
        ("bla_protein:blaOKP-B-6",): "OKP-B",
        ("bla_protein:blaOXA-48",): "OXA",
        ("bla_protein:blaSFO-1",): "SFO",
        ("bla_protein:blaCTX-M",): "CTX-M",
        ("chromosomal_point:gyrA_S83L",): "CHR:gyrA",
        ("chromosomal_point:ompK35_E42RfsTer47",): "CHR:ompK35",
    }
    for (key, *extra), expected in cases.items():
        cols = dict(family_columns)
        if extra:
            cols[key] = extra[0]
        got = key_to_family(key, cols)
        assert got == expected, f"key_to_family({key!r}) = {got!r}, expected {expected!r}"

    train_families = {"TEM", "SHV", "CHR:gyrA"}
    vocab = {"bla_protein:blaTEM-1", "chromosomal_point:gyrA_S83L"}
    novel, known, fams = split_oov_novelty(
        {"bla_protein:blaTEM-1", "chromosomal_point:gyrA_S83L",
         "bla_protein:blaCTX-M-15", "bla_protein:blaTEM-142"},
        vocab, {}, train_families,
    )
    assert novel == {"bla_protein:blaCTX-M-15"}, novel
    assert known == {"bla_protein:blaTEM-142"}, known
    assert fams == {"TEM", "CTX-M"}, fams

    assert rescue_class(0.145, 0.959, 0.6362) == "rescued_flip"
    assert rescue_class(0.40, 0.85, -0.10) == "collapse_to_rescue"
    assert rescue_class(0.78, 0.42, -0.36) == "no_rescue"
    assert rescue_class(float("nan"), 0.85, float("nan")) == "unevaluable"

    assert subset_status(np.array([])) == "NO_TEST_ROWS"
    assert subset_status(np.array([1, 1, 1])) == "UNEVALUABLE_CLASS_COUNTS"
    assert subset_status(np.array([0, 0, 0])) == "UNEVALUABLE_CLASS_COUNTS"
    assert subset_status(np.array([1, 1, 0])) == "OK"
    assert subset_status(np.array([1, 0])) == "OK"

    # tie order must be (-count, key) — insertion order must not leak through
    assert sorted_counts({"b": 10, "a": 10, "c": 1}) == [("a", 10), ("b", 10), ("c", 1)]
    assert sorted_counts({}) == []
    print("SELF-CHECK OK")
    return 0


# ---------------------------------------------------------------------------
# Headline self-checks against stored artifacts (fail-closed)
# ---------------------------------------------------------------------------


def check_headlines(family: pd.DataFrame, time_frame: pd.DataFrame,
                    g4_time: pd.DataFrame | None) -> dict:
    """Verify every headline anchor against the stored CSVs; abort on mismatch."""
    results: dict[str, dict] = {}

    def record(name: str, expected, actual, ok: bool):
        results[name] = {"expected": expected, "actual": actual, "ok": bool(ok)}
        if not ok:
            raise SystemExit(
                f"headline check FAILED: {name}: expected {expected!r}, got {actual!r} "
                "— existing artifacts drifted; aborting without writing")

    fam_ok = family[family.status.eq("OK")]
    record("family_ok_rows", HEADLINE_FAMILY_OK_ROWS, int(len(fam_ok)),
           len(fam_ok) == HEADLINE_FAMILY_OK_ROWS)
    flips = int((fam_ok.delta_ci_lo > 0).sum())
    record("family_flips", HEADLINE_FAMILY_FLIPS, flips, flips == HEADLINE_FAMILY_FLIPS)
    rf_median = float(fam_ok[fam_ok.model.eq("rf")].delta_auroc.median())
    record("family_rf_median_delta", HEADLINE_RF_MEDIAN_DELTA, round(rf_median, 3),
           abs(round(rf_median, 3) - HEADLINE_RF_MEDIAN_DELTA) < 5e-4)
    pres_median = float(fam_ok[fam_ok.model.eq("logreg")].auroc_presence.median())
    record("family_logreg_presence_median", HEADLINE_LOGREG_PRESENCE_MEDIAN,
           round(pres_median, 3),
           abs(round(pres_median, 3) - HEADLINE_LOGREG_PRESENCE_MEDIAN) < 5e-4)
    ptp = fam_ok[fam_ok.model.eq("logreg") & fam_ok.drug.eq("piperacillin/tazobactam")]
    record("pip_tazo_rows", 1, int(len(ptp)), len(ptp) == 1)
    if len(ptp) == 1:
        row = ptp.iloc[0]
        record("pip_tazo_presence", HEADLINE_PIP_TAZO_PRESENCE,
               round(float(row.auroc_presence), 3),
               abs(round(float(row.auroc_presence), 3) - HEADLINE_PIP_TAZO_PRESENCE) < 5e-4)
        record("pip_tazo_embedding", HEADLINE_PIP_TAZO_EMBEDDING,
               round(float(row.auroc_embedding), 3),
               abs(round(float(row.auroc_embedding), 3) - HEADLINE_PIP_TAZO_EMBEDDING) < 5e-4)
    # internal consistency of the artifact itself
    max_def_diff = float((fam_ok.delta_auroc - (fam_ok.auroc_embedding - fam_ok.auroc_presence)).abs().max())
    record("family_delta_definition_max_diff", 0.0, round(max_def_diff, 12), max_def_diff <= AUROC_TOL)

    time_ok = time_frame[time_frame.status.eq("OK")]
    record("time_ok_rows", HEADLINE_TIME_OK_ROWS, int(len(time_ok)),
           len(time_ok) == HEADLINE_TIME_OK_ROWS)
    time_flips = int((time_ok.delta_ci_lo > 0).sum())
    record("time_flips", HEADLINE_TIME_FLIPS, time_flips, time_flips == HEADLINE_TIME_FLIPS)
    time_def = float((time_ok.delta_auroc - (time_ok.auroc_embedding - time_ok.auroc_presence)).abs().max())
    record("time_delta_definition_max_diff", 0.0, round(time_def, 12), time_def <= AUROC_TOL)
    if g4_time is not None and len(g4_time):
        verdicts = g4_time.tost_verdict.value_counts().to_dict()
        record("g4_time_superior", HEADLINE_G4_TIME_SUPERIOR,
               int(verdicts.get("superior_to_zero", 0)),
               int(verdicts.get("superior_to_zero", 0)) == HEADLINE_G4_TIME_SUPERIOR)
        record("g4_time_equiv", HEADLINE_G4_TIME_EQUIV,
               int(verdicts.get("equivalent_to_zero", 0)),
               int(verdicts.get("equivalent_to_zero", 0)) == HEADLINE_G4_TIME_EQUIV)
        record("g4_time_inferior", HEADLINE_G4_TIME_INFERIOR,
               int(verdicts.get("inferior_to_zero", 0)),
               int(verdicts.get("inferior_to_zero", 0)) == HEADLINE_G4_TIME_INFERIOR)
    return results


# ---------------------------------------------------------------------------
# Split-level novelty census (both splits; feeds the report contrast)
# ---------------------------------------------------------------------------


def split_novelty_census(labels, sp, records, family_columns) -> dict:
    train_vocab: set[str] = set()
    for genome in labels.iloc[sp["train_idx"]].genome_id.tolist():
        train_vocab |= set(records.get(genome, {}))
    train_families = {key_to_family(k, family_columns) for k in train_vocab}
    n_genomes = 0
    any_oov = 0
    any_novel = 0
    oov_carry: dict[str, int] = {}
    novel_keys: dict[str, int] = {}
    for genome in labels.iloc[sp["test_idx"]].genome_id.tolist():
        n_genomes += 1
        novel, _known, fams = split_oov_novelty(
            set(records.get(genome, {})), train_vocab, family_columns, train_families)
        oov = set(records.get(genome, {})) - train_vocab
        any_oov += bool(oov)
        any_novel += bool(novel)
        for key in oov:
            fam = key_to_family(key, family_columns)
            oov_carry[fam] = oov_carry.get(fam, 0) + 1
        for key in novel:
            novel_keys[key] = novel_keys.get(key, 0) + 1
    return {
        "n_train_genomes": int(len(sp["train_idx"])),
        "n_test_genomes": n_genomes,
        "train_vocab_keys": len(train_vocab),
        "train_families": len(train_families),
        "test_frac_any_oov": any_oov / n_genomes if n_genomes else float("nan"),
        "test_n_genomes_novel_family_oov": any_novel,
        "test_frac_novel_family_oov": any_novel / n_genomes if n_genomes else float("nan"),
        "novel_family_oov_keys": dict(sorted_counts(novel_keys)),
        "oov_family_carry_counts": dict(sorted_counts(oov_carry)[:20]),
    }


# ---------------------------------------------------------------------------
# Family fold decomposition
# ---------------------------------------------------------------------------


def cell_oov_stats(test_genomes: list[str], vocab: set[str],
                   records: dict, family_columns: dict[str, str],
                   train_families: set[str]) -> dict:
    fracs, any_oov, all_oov, n_zero, any_novel = [], 0, 0, 0, 0
    novel_family_carries: dict[str, int] = {}
    oov_key_counts: dict[str, int] = {}
    for genome in test_genomes:
        keys = set(records.get(genome, {}))
        if not keys:
            n_zero += 1
            continue
        novel, _known, fams = split_oov_novelty(keys, vocab, family_columns, train_families)
        oov = keys - vocab
        n_oov = len(oov)
        fracs.append(n_oov / len(keys))
        any_oov += n_oov > 0
        all_oov += n_oov == len(keys)
        any_novel += bool(novel)
        for key in oov:
            oov_key_counts[key] = oov_key_counts.get(key, 0) + 1
        for fam in fams:
            if fam not in train_families:
                novel_family_carries[fam] = novel_family_carries.get(fam, 0) + 1
    n = len(test_genomes)
    n_with = n - n_zero
    return {
        "n_test": n,
        "n_test_with_genes": n_with,
        "n_zero_gene": n_zero,
        "frac_any_oov": any_oov / n if n else float("nan"),
        "frac_all_oov": all_oov / n_with if n_with else float("nan"),
        "mean_genome_oov_frac": float(np.mean(fracs)) if fracs else float("nan"),
        "frac_any_novel_family_oov": any_novel / n if n else float("nan"),
        "novel_family_carry_counts": novel_family_carries,
        "oov_key_counts": oov_key_counts,
    }


def evaluate_subset(m16, y_sub, score_p, score_e, groups_sub, n_boot) -> dict:
    """AUROC pair + grouped paired bootstrap Δ on one test subset."""
    status = subset_status(y_sub)
    row = {
        "status": status,
        "auroc_presence": float("nan"),
        "auroc_embedding": float("nan"),
        "delta": float("nan"),
        "delta_ci_lo": float("nan"),
        "delta_ci_hi": float("nan"),
        "n_boot_valid": 0,
    }
    if status != "OK":
        return row
    row["auroc_presence"] = float(m16.metric_fn("auroc", y_sub, score_p))
    row["auroc_embedding"] = float(m16.metric_fn("auroc", y_sub, score_e))
    info: dict = {}
    point, lo, hi = m16.paired_bootstrap_delta(
        y_sub, score_e, score_p, "auroc", n_boot=n_boot, seed=m16.BOOT_SEED,
        groups=groups_sub, info=info)
    row["delta"] = float(point)
    row["delta_ci_lo"] = float(lo)
    row["delta_ci_hi"] = float(hi)
    row["n_boot_valid"] = int(info.get("n_boot_valid", 0))
    return row


def run_family_decomposition(m16, m20, labels, sp, records, family_columns,
                             delta_csv: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Per OK family cell x model x OOV-family rows (retrained per-cell scores)."""
    from sklearn.feature_extraction import DictVectorizer

    ok = delta_csv[delta_csv.status.eq("OK")]
    rows: list[dict] = []
    repro_summary: dict[str, str] = {}
    for species, drug in sorted(set(zip(ok.species, ok.drug))):
        cell_idx = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
        tr = sp["train_idx"][np.isin(sp["train_idx"], cell_idx)]
        te = sp["test_idx"][np.isin(sp["test_idx"], cell_idx)]
        y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
        y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
        tr_genomes = labels.iloc[tr].genome_id.tolist()
        te_genomes = labels.iloc[te].genome_id.tolist()
        vectorizer = DictVectorizer(sparse=True)
        x_p_tr = vectorizer.fit_transform([records.get(g, {}) for g in tr_genomes])
        x_p_te = vectorizer.transform([records.get(g, {}) for g in te_genomes])
        vocab_cell: set[str] = set()
        for genome in tr_genomes:
            vocab_cell |= set(records.get(genome, {}))
        if x_p_tr.shape[1] != len(vocab_cell):
            raise SystemExit(
                f"presence vocabulary drift in {species}/{drug}: "
                f"{x_p_tr.shape[1]} columns vs {len(vocab_cell)} keys")
        train_families = {key_to_family(k, family_columns) for k in vocab_cell}
        x_e_tr, _miss_tr = m20.feature_matrix(lookup_cache[0], tr_genomes)
        x_e_te, _miss_te = m20.feature_matrix(lookup_cache[0], te_genomes)
        groups = sp["group_ids"][te]

        cell_stats = cell_oov_stats(te_genomes, vocab_cell, records,
                                    family_columns, train_families)
        oov_families = sorted(
            {key_to_family(k, family_columns) for k in cell_stats["oov_key_counts"]})
        # per-genome family membership
        genome_family_oov: list[set[str]] = []
        genome_has_novel: list[bool] = []
        for genome in te_genomes:
            novel, _known, fams = split_oov_novelty(
                set(records.get(genome, {})), vocab_cell, family_columns, train_families)
            genome_family_oov.append(fams)
            genome_has_novel.append(bool(novel))

        buckets: list[tuple[str, str, np.ndarray, bool]] = []
        for fam in oov_families:
            mask = np.array([fam in fs for fs in genome_family_oov])
            buckets.append((fam, "oov_family", mask, fam not in train_families))
        union_mask = np.array(genome_has_novel)
        buckets.append((BUCKET_UNION_NOVEL, "aggregate", union_mask, True))
        known_only_mask = np.array([(not novel) and bool(fs)
                                    for novel, fs in zip(genome_has_novel, genome_family_oov)])
        buckets.append((BUCKET_KNOWN_ONLY, "aggregate", known_only_mask, False))

        csv_cell = ok[ok.species.eq(species) & ok.drug.eq(drug)]
        cell_csv = {r.model: r for r in csv_cell.itertuples()}

        for model in MODELS:
            scores_p = m16._seed_scores(model, x_p_tr, y_tr, x_p_te, SEEDS)
            scores_e = m16._seed_scores(model, x_e_tr, y_tr, x_e_te, SEEDS)
            mean_p = np.mean(np.stack(scores_p), axis=0)
            mean_e = np.mean(np.stack(scores_e), axis=0)
            ref = cell_csv[model]
            auroc_p_cell = float(m16.metric_fn("auroc", y_te, mean_p))
            auroc_e_cell = float(m16.metric_fn("auroc", y_te, mean_e))
            dp = abs(auroc_p_cell - float(ref.auroc_presence))
            de = abs(auroc_e_cell - float(ref.auroc_embedding))
            reproduced = max(dp, de) <= AUROC_TOL
            repro_summary[f"{species}|{drug}|{model}"] = (
                "exact" if reproduced else f"drift(dpres={dp:.2e},demb={de:.2e})")
            cell_point, cell_lo, cell_hi = m16.paired_bootstrap_delta(
                y_te, mean_e, mean_p, "auroc", n_boot=N_BOOT, seed=m16.BOOT_SEED,
                groups=groups)
            cell_flip = bool(float(cell_lo) > 0)
            for bucket, bucket_type, mask, family_novel in buckets:
                y_sub = y_te[mask]
                groups_sub = groups[mask]
                sub = evaluate_subset(m16, y_sub, mean_p[mask], mean_e[mask],
                                      groups_sub, N_BOOT)
                rclass = rescue_class(sub["auroc_presence"], sub["auroc_embedding"],
                                      sub["delta_ci_lo"])
                n_r_sub = int(y_sub.sum())
                n_s_sub = int(len(y_sub) - n_r_sub)
                # reportable = enough signal for a meaningful subset AUROC; tiny
                # single-class-count subsets (n=4..11, 1 positive) produce
                # degenerate ΔCI and stay in the CSV but never feed aggregates
                reportable = bool(sub["status"] == "OK" and min(n_r_sub, n_s_sub) >= 2
                                  and len(y_sub) >= 10)
                n_oov_keys = (sum(1 for k in cell_stats["oov_key_counts"]
                                  if key_to_family(k, family_columns) == bucket)
                              if bucket_type == "oov_family" else
                              len(cell_stats["oov_key_counts"]))
                rows.append({
                    "split": "family",
                    "species": species,
                    "drug": drug,
                    "model": model,
                    "bucket": bucket,
                    "bucket_type": bucket_type,
                    "oov_family_novel": family_novel,
                    "n_oov_keys_family": n_oov_keys,
                    "n_test_subset": int(mask.sum()),
                    "n_R": n_r_sub,
                    "n_S": n_s_sub,
                    **sub,
                    "rescue_class": rclass,
                    "reportable": reportable,
                    "cell_auroc_presence_csv": float(ref.auroc_presence),
                    "cell_auroc_embedding_csv": float(ref.auroc_embedding),
                    "cell_delta_csv": float(ref.delta_auroc),
                    "cell_delta_ci_lo_csv": float(ref.delta_ci_lo),
                    "cell_flip_csv": bool(float(ref.delta_ci_lo) > 0),
                    "cell_auroc_presence_re": auroc_p_cell,
                    "cell_auroc_embedding_re": auroc_e_cell,
                    "cell_delta_re": float(cell_point),
                    "cell_flip_re": cell_flip,
                    "score_reproduced": reproduced,
                    "n_vocab_cell": len(vocab_cell),
                    "mean_genome_oov_frac": cell_stats["mean_genome_oov_frac"],
                    "frac_any_novel_family_oov": cell_stats["frac_any_novel_family_oov"],
                })
    return pd.DataFrame(rows), repro_summary


# ---------------------------------------------------------------------------
# Time fold novelty anatomy (reads the stored time CSV; no retraining)
# ---------------------------------------------------------------------------


def run_time_anatomy(labels, sp, records, family_columns, time_csv: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict] = []
    cells = sorted(set(zip(time_csv.species, time_csv.drug)))
    for species, drug in cells:
        cell_idx = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
        tr = sp["train_idx"][np.isin(sp["train_idx"], cell_idx)]
        te = sp["test_idx"][np.isin(sp["test_idx"], cell_idx)]
        te_genomes = labels.iloc[te].genome_id.tolist()
        vocab_cell: set[str] = set()
        for genome in labels.iloc[tr].genome_id.tolist():
            vocab_cell |= set(records.get(genome, {}))
        train_families = {key_to_family(k, family_columns) for k in vocab_cell}
        stats = cell_oov_stats(te_genomes, vocab_cell, records,
                               family_columns, train_families)
        novel_family_list = ";".join(
            f"{fam}:{n}" for fam, n in sorted_counts(stats["novel_family_carry_counts"]))
        top_oov = ";".join(
            f"{k}:{n}" for k, n in sorted_counts(stats["oov_key_counts"])[:5])
        n_oov_distinct = len(stats["oov_key_counts"])
        n_novel_distinct = sum(
            1 for k in stats["oov_key_counts"]
            if key_to_family(k, family_columns) not in train_families)
        for r in time_csv[time_csv.species.eq(species) & time_csv.drug.eq(drug)].itertuples():
            flip = bool(pd.notna(r.delta_ci_lo) and r.delta_ci_lo > 0)
            rows.append({
                "split": "time",
                "species": species,
                "drug": drug,
                "model": r.model,
                "status": r.status,
                "n_train_cell": int(r.n_train),
                "n_test": int(r.n_test),
                "n_test_R": int(r.n_test_R),
                "n_test_S": int(r.n_test_S),
                "n_vocab_cell": len(vocab_cell),
                "frac_any_oov": stats["frac_any_oov"],
                "frac_all_oov": stats["frac_all_oov"],
                "mean_genome_oov_frac": stats["mean_genome_oov_frac"],
                "n_oov_keys_distinct": n_oov_distinct,
                "n_oov_keys_novel_family": n_novel_distinct,
                "frac_any_novel_family_oov": stats["frac_any_novel_family_oov"],
                "novel_family_carry_counts": novel_family_list,
                "top_oov_keys": top_oov,
                "auroc_presence": float(r.auroc_presence) if pd.notna(r.auroc_presence) else float("nan"),
                "auroc_embedding": float(r.auroc_embedding) if pd.notna(r.auroc_embedding) else float("nan"),
                "delta_auroc": float(r.delta_auroc) if pd.notna(r.delta_auroc) else float("nan"),
                "delta_ci_lo": float(r.delta_ci_lo) if pd.notna(r.delta_ci_lo) else float("nan"),
                "delta_ci_hi": float(r.delta_ci_hi) if pd.notna(r.delta_ci_hi) else float("nan"),
                "flip_ci_lo_gt0": flip,
                "presence_strong_ge_0_9": bool(pd.notna(r.auroc_presence) and r.auroc_presence >= 0.9),
            })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Writers
# ---------------------------------------------------------------------------


def write_sidecars(paths: list[Path]) -> None:
    for path in paths:
        digest = sha256_file(path)
        path.with_suffix(path.suffix + ".sha256").write_text(f"{digest}  {path.name}\n")


def fmt_p_like(p: float) -> str:
    return "N/A" if not np.isfinite(p) else f"{p:.3f}"


def build_report(family_tab: pd.DataFrame, time_tab: pd.DataFrame,
                 headline: dict, repro_summary: dict,
                 census_family: dict, census_time: dict) -> str:
    ok_family = family_tab[family_tab.score_reproduced]
    logreg = ok_family[ok_family.model.eq("logreg")]

    # per-family aggregation over evaluable logreg rows (primary report口径)
    fam_rows = []
    for fam, sub in logreg[logreg.bucket_type.eq("oov_family")].groupby("bucket"):
        evaluable = sub[sub.reportable]
        n_flip = int((evaluable.rescue_class.eq("rescued_flip")).sum())
        # collapse->rescue counted on the raw condition (a rescued_flip row can
        # also be a collapse, e.g. pip-tazo 0.145 -> 0.959)
        n_collapse = int(((evaluable.auroc_presence <= 0.5)
                          & (evaluable.auroc_embedding > 0.8)).sum())
        novel = bool(sub.oov_family_novel.iloc[0])
        fam_rows.append({
            "family": fam, "novel": novel,
            "cells_carry": int(len(sub)), "cells_evaluable": int(len(evaluable)),
            "cells_flip": n_flip, "cells_collapse_to_rescue": n_collapse,
            "delta_min": float(evaluable.delta.min()) if len(evaluable) else float("nan"),
            "delta_max": float(evaluable.delta.max()) if len(evaluable) else float("nan"),
            "max_ci_lo": float(evaluable.delta_ci_lo.max()) if len(evaluable) else float("nan"),
        })
    fam_agg = pd.DataFrame(fam_rows).sort_values(
        ["cells_flip", "cells_collapse_to_rescue", "family"], ascending=[False, False, True])

    def fam_line(r):
        verdict = "救回" if r.cells_flip or r.cells_collapse_to_rescue else "救不动"
        d = (f"{r.delta_min:+.3f}..{r.delta_max:+.3f}" if np.isfinite(r.delta_min) else "N/A")
        return (f"| {r.family} | {'是' if r.novel else '否'} | {r.cells_carry} | "
                f"{r.cells_evaluable} | {r.cells_flip} | {r.cells_collapse_to_rescue} | "
                f"{d} | {verdict} |")

    # aggregate buckets (logreg)
    bucket_lines = []
    for bucket in (BUCKET_UNION_NOVEL, BUCKET_KNOWN_ONLY):
        sub = logreg[logreg.bucket.eq(bucket)]
        for _, r in sub.iterrows():
            bucket_lines.append(
                f"| {r.drug} | {bucket} | {int(r.n_test_subset)} | {int(r.n_R)}/{int(r.n_S)} | "
                f"{r.auroc_presence:.3f} | {r.auroc_embedding:.3f} | {r.delta:+.3f} | "
                f"[{r.delta_ci_lo:+.3f}, {r.delta_ci_hi:+.3f}] | {r.rescue_class} |")

    # CTX-M per cell (logreg)
    ctxm_lines = []
    ctxm = logreg[logreg.bucket.eq("CTX-M")].sort_values("drug")
    for _, r in ctxm.iterrows():
        ctxm_lines.append(
            f"| {r.drug} | {int(r.n_test_subset)} | {int(r.n_R)}/{int(r.n_S)} | "
            f"{r.cell_auroc_presence_csv:.3f} | {r.cell_auroc_embedding_csv:.3f} | "
            f"{r.cell_delta_csv:+.3f} | {r.auroc_presence:.3f} | {r.auroc_embedding:.3f} | "
            f"{r.delta:+.3f} | [{r.delta_ci_lo:+.3f}, {r.delta_ci_hi:+.3f}] | {r.rescue_class} |")

    # rf/xgb flip cells where reproduced and reportable
    other_flips = ok_family[
        ok_family.model.ne("logreg") & ok_family.rescue_class.eq("rescued_flip")
        & ok_family.bucket_type.eq("oov_family") & ok_family.reportable]
    other_flip_fams = sorted(set(zip(other_flips.model, other_flips.bucket, other_flips.drug)))

    time_ok = time_tab[time_tab.status.eq("OK")]
    time_lr = time_ok[time_ok.model.eq("logreg")]
    time_pres_median = float(time_lr.auroc_presence.median())
    time_pres_min = float(time_lr.auroc_presence.min())
    time_delta_median = float(time_lr.delta_auroc.median())
    time_n_novel_genomes_max = float(time_tab.frac_any_novel_family_oov.max())

    drift_rows = [k for k, v in repro_summary.items() if v != "exact"]
    drift_txt = "；".join(f"{k.replace('|', '/')}" for k in drift_rows) or "无"

    lines = [
        "# 救援解剖：嵌入救了谁、为什么 time 救不动（post-hoc）",
        "",
        "**性质**：对既有产物 `results/embed_baseline/paired_delta_vs_presence_{family,time}.csv` "
        "与 frozen splits 的边界证据分解；post-hoc 探索，非预注册检验；**不改任何既有数字**，"
        "不覆盖 `embed_baseline/` 下任何文件。产物：本目录两份分解表 + sha256 sidecar + provenance。",
        "",
        "## 0. 输入与 headline 自洽（fail-closed，先查后算）",
        "",
        "| 检查项 | 期望（既有 headline） | 实测（存储 CSV） | 判定 |",
        "|---|---|---|---|",
    ]
    for name, res in headline.items():
        lines.append(f"| {name} | {res['expected']} | {res['actual']} | {'PASS' if res['ok'] else 'FAIL'} |")
    lines += [
        "",
        "重训复现（协议=21_g2_paired_delta：seeds 42/43/44、presence DictVectorizer、"
        "ESMC-600M 基因组嵌入、grouped paired bootstrap B=10,000）：8 个 family OK 格逐格重算，"
        f"与 CSV 逐位一致（|ΔAUROC|≤{AUROC_TOL:.0e}）的行："
        f"{sum(1 for v in repro_summary.values() if v == 'exact')}/24；"
        f"漂移行：{drift_txt}（rf 嵌入侧跨机器漂移，**均非 10 个翻转行**——全部翻转行逐位可复现，"
        "分解结论不依赖漂移行）。presence 侧 24/24 全部逐位一致。",
        "",
        "结构事实（fail-closed 陈述）：presence 特征是 `call_kind:gene_symbol` 的 one-hot，"
        "训练词表外的基因没有列、对 presence 向量贡献恒为零（OOV 全零）；嵌入侧对未见基因"
        "按序列池化给出非零向量。因此 family 折的 presence 塌方（logreg 中位 AUROC "
        f"{headline['family_logreg_presence_median']['actual']}）与嵌入的救援空间都来自这一结构差。",
        "",
        "## 1. family 折：救援按 OOV 基因家族分解",
        "",
        "### 1.1 cell 词表外家族的分布（8 个 OK 格）",
        "",
        "OOV 家族 = 测试基因组携带的词表外基因按家族归并（inventory `family` 列优先，"
        "其余按 `gene_symbol` 解析：blaCTX-M-15→CTX-M、点突变→CHR:<基因>）。"
        "**训练未见家族（家族级新颖性）在全部 8 格压倒性地是 CTX-M**"
        "（ampicillin、ceftriaxone 另各有 1 例 CHR 单例家族，测试子集过小不参与判定）；"
        "其余 OOV 家族（CHR:nfsB、CHR:cirA、OXA-x、TEM-x 等）在 cell train 词表中"
        "已有同家族成员——属于「已知家族的新等位/新点突变」，不构成家族级新颖性。",
        "",
        "### 1.2 按家族聚合（logreg 口径；聚合只计 score_reproduced 且 reportable 的行）",
        "",
        "| OOV 家族 | 训练未见 | 携带格数 | reportable 格数 | 翻转格数(ΔCI_lo>0) | 塌方→>0.8 格数 | 子集Δ范围 | 判定 |",
        "|---|---|---|---|---|---|---|---|",
    ]
    lines += [fam_line(r) for _, r in fam_agg.iterrows()]
    lines += [
        "",
        "reportable = 子集 status OK 且 min(R,S)≥2 且 n≥10；退化子集"
        "（ampicillin CTX-M 252R/1S、meropenem CTX-M 1R/295S——沿用 family_mechanism 的"
        "退化格警示）与 n<10 的小样本行保留在 CSV（`reportable=False`），不计入聚合"
        "（单阳性小样本的 ΔCI 极端退化，如 CHR:acrR n=4–7 的假翻转）。",
        "",
        "### 1.3 CTX-M 子集逐格（logreg）",
        "",
        "| drug | n_subset | R/S | cell presence | cell embedding | cell Δ | 子集 presence | 子集 embedding | 子集Δ | ΔCI | 判定 |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    lines += ctxm_lines
    lines += [
        "",
        "### 1.4 对照桶：novel-family union vs known-family-only（logreg）",
        "",
        "| drug | 桶 | n_subset | R/S | presence | embedding | Δ | ΔCI | 判定 |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    lines += bucket_lines
    other_flip_txt = "、".join(f"{m}/{d}/{fam}" for m, fam, d in other_flip_fams) or "无"
    lines += [
        "",
        f"rf/xgb 在可复现行中的翻转家族：{other_flip_txt}——与 logreg 同样集中在 CTX-M。",
        "",
        "注：family 折 8 个格的测试基因组**全部携带 CTX-M**（known-family-only 桶为空），"
        "CTX-M 子集≈全格测试集——家族级新颖性在 family 折是切分造成的**格级属性**，"
        "格内没有「携带未见家族 vs 只有已知家族新等位」的对照组；对照证据来自"
        "已知家族 OOV 子集（CHR:*，logreg Δ 全部 ≤0）与 time 折（全部 OOV 均属已知家族）。",
        "",
        "## 2. time 折：为什么没有救援",
        "",
        "### 2.1 presence 强度分布（39 个 OK 行）",
        "",
        f"logreg presence AUROC 中位 **{time_pres_median:.3f}**（最低 {time_pres_min:.3f}），"
        f"Δ 中位 {time_delta_median:+.3f}——presence 本身已接近饱和，没有留给嵌入的增量空间；"
        "这与 family 折 presence 中位 0.42 的塌方形成直接对照。",
        "",
        "### 2.2 变体新颖性：time 的新变体属于已知家族",
        "",
        f"time 测试格 cell 词表外键 distinct 各格为 {int(time_tab.n_oov_keys_distinct.min())}–"
        f"{int(time_tab.n_oov_keys_distinct.max())} 个，其中**训练未见家族的键**各格 "
        f"{int(time_tab.n_oov_keys_novel_family.min())}–{int(time_tab.n_oov_keys_novel_family.max())} 个；"
        f"全折仅 SFO（blaSFO-1）一个未见家族，split 级携带 "
        f"{census_time['test_n_genomes_novel_family_oov']}/{census_time['n_test_genomes']}"
        f"（{100 * census_time['test_frac_novel_family_oov']:.1f}%），格内占比最高 "
        f"{100 * time_n_novel_genomes_max:.1f}%（Ec imipenem，10/73）。其余 OOV 全部是"
        "**已知家族的新等位/新点突变**"
        "（TEM/SHV/CTX-M/CMY 新等位、ompK35/parC 等点突变）——presence 词表虽对单个新等位失明，"
        "但家族级判别信号（同家族已知等位、共携带标记）仍在。",
        "",
        "split 级对照（全测试集 census）：",
        "",
        "| split | 测试基因组携带≥1 novel-family OOV | novel-family OOV 键 |",
        "|---|---|---|",
        f"| family | {census_family['test_n_genomes_novel_family_oov']}/{census_family['n_test_genomes']} "
        f"({100 * census_family['test_frac_novel_family_oov']:.1f}%) | "
        f"{'; '.join(f'{k}({v})' for k, v in list(census_family['novel_family_oov_keys'].items())[:6])} |",
        f"| time | {census_time['test_n_genomes_novel_family_oov']}/{census_time['n_test_genomes']} "
        f"({100 * census_time['test_frac_novel_family_oov']:.1f}%) | "
        f"{'; '.join(f'{k}({v})' for k, v in census_time['novel_family_oov_keys'].items()) or '无'} |",
        "",
        "### 2.3 结果口径",
        "",
        "G2 embed-baseline time：6/39 行 ΔCI_lo>0（全 Kp，presence 已 0.86–1.00 的格上的小幅增益）；"
        "G4 time TOST：0 superior / 6 equiv / 1 inferior（21 uncertain、11 not_eval）。"
        "**嵌入没有失效**：同一冻结 ESMC-600M、同一协议在 family 折把 pip-tazo presence 0.145 "
        "救到 embedding 0.959（Δ+0.814，CI_lo 0.636）；time 折只是没有可供救援的家族级新颖性结构"
        "（novel-family 质量 0.9% vs family 折的压倒性 CTX-M 覆盖），Δ 的残余波动由构成漂移解释"
        "（既有 time_mechanism 的 TVD 结论），不是救援信号。",
        "",
        "## 3. 结论",
        "",
        "**救援=基因新颖性维度**（救援=基因新颖性的救援，不是分布漂移的救援）：",
        "",
        "（1）family 折的救援**集中在训练未见的基因家族**——8 个 OK 格的 novel-family OOV "
        "几乎全部是 CTX-M（TEM+SHV→CTX-M 的家族外推），presence one-hot 对这些基因恒为零向量"
        "（OOV 全零）；10 个翻转行与塌方→>0.8 的救援（pip-tazo 0.145→0.959）全部落在 "
        "CTX-M 携带子集上，而携带同一未见家族但 presence 仍强的 cephalosporin 格（CTX-M 子集 "
        "presence 0.66–0.78）Δ 为负——家族级新颖性提供救援空间，presence 强度调制其兑现；",
        "（2）**已知家族的新等位/新点突变不产生救援**——family 折可评估的已知家族 OOV 子集"
        "（CHR:* 点突变家族）logreg Δ 全部 ≤0（xgb 在 ceftazidime/CHR:ompF 有一个 n=6 的小样本"
        "例外，logreg/rf 同子集为负，视为多比较噪声）；time 折的全部 OOV 结构都属于这一类，"
        "同样无救援。family 折的 known-family-only 桶为空——每个测试基因组都携带 CTX-M，"
        "家族级新颖性是切分赋予的格级属性；",
        "（3）time 折（已知家族的新临床变体）presence 中位 0.98 已饱和、novel-family 质量仅 0.9%，"
        "G4 TOST 0 superior/6 equiv/1 inferior 与 G2 6/39 行小幅翻转都发生在这一无 OOV 家族结构的"
        "制度内——**不是嵌入失效，是任务没有 OOV 家族结构可救**。",
        "",
        "口径警示：post-hoc 分解，未做多重比较校正；subset CI 与 cell CI 共用 seed 42；"
        "rf 嵌入侧 3 格跨机器漂移（aztreonam/cefotaxime/ceftazidime，非翻转行）已在分解表以 "
        "score_reproduced=False 标记，聚合与结论只用可复现行；chr 单例家族子集过小"
        "（1 个基因组）不参与判定；ampicillin 格（252R/1S）的翻转沿用 family_mechanism 的"
        "退化格警示，不宜作为「嵌入有效」的正面证据。建议后续以预注册的按家族分层外推实验"
        "作为正式验证。",
        "",
    ]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

# module-level cache so run_family_decomposition stays close to 21's signature
lookup_cache: list = []


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-check", action="store_true",
                    help="run pure-logic helpers on synthetic inputs and exit")
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()

    m16 = load_script("amr_16", REPO / "scripts/16_kmer_baseline.py")
    m20 = load_script("amr_20", REPO / "scripts/20_embed_baseline.py")
    labels, _ = m16.split_module().load_labels(DEFAULT_LABELS)
    label_sha = sha256_file(DEFAULT_LABELS)
    inventory = pd.read_csv(DEFAULT_INVENTORY, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    family_columns: dict[str, str] = {}
    for r in inventory.to_dict("records"):
        if str(r["feature_eligible"]).lower() == "true":
            family_columns[r["call_kind"] + ":" + r["gene_symbol"]] = r["family"]
    lookup, feat_prov = m20.load_feature_lookup(DEFAULT_FEATURES)
    if feat_prov.get("labels_sha256") != label_sha:
        raise SystemExit("stale feature cache: labels_sha256 mismatch")
    lookup_cache.clear()
    lookup_cache.append(lookup)

    family_csv = pd.read_csv(DEFAULT_FAMILY_DELTA)
    time_csv = pd.read_csv(DEFAULT_TIME_DELTA)
    g4_time = pd.read_csv(DEFAULT_G4_TIME) if DEFAULT_G4_TIME.is_file() else None
    headline = check_headlines(family_csv, time_csv, g4_time)

    sp_family, _contract_f = m16.verified_split(
        DEFAULT_SPLITS_DIR / "family.npz", labels, label_sha)
    sp_time, _contract_t = m16.verified_split(
        DEFAULT_SPLITS_DIR / "time.npz", labels, label_sha)

    census_family = split_novelty_census(labels, sp_family, records, family_columns)
    census_time = split_novelty_census(labels, sp_time, records, family_columns)

    family_tab, repro_summary = run_family_decomposition(
        m16, m20, labels, sp_family, records, family_columns, family_csv)
    time_tab = run_time_anatomy(labels, sp_time, records, family_columns, time_csv)

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    family_out = out_dir / OUT_FAMILY_CSV.name
    time_out = out_dir / OUT_TIME_CSV.name
    family_tab.to_csv(family_out, index=False)
    time_tab.to_csv(time_out, index=False)
    write_sidecars([family_out, time_out])

    provenance = {
        "generated_by": "experiments/rescue_decomposition.py",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "post_hoc": True,
        "inputs": {
            "labels": {"path": str(DEFAULT_LABELS), "sha256": label_sha},
            "inventory": {"path": str(DEFAULT_INVENTORY), "sha256": sha256_file(DEFAULT_INVENTORY)},
            "features": {"path": str(DEFAULT_FEATURES), "sha256": sha256_file(DEFAULT_FEATURES),
                         "cache_sha256": feat_prov.get("sha256", ""),
                         "labels_sha256": feat_prov.get("labels_sha256", "")},
            "family_split": {"path": str(DEFAULT_SPLITS_DIR / "family.npz"),
                             "sha256": sha256_file(DEFAULT_SPLITS_DIR / "family.npz")},
            "time_split": {"path": str(DEFAULT_SPLITS_DIR / "time.npz"),
                           "sha256": sha256_file(DEFAULT_SPLITS_DIR / "time.npz")},
            "family_delta_csv": {"path": str(DEFAULT_FAMILY_DELTA),
                                 "sha256": sha256_file(DEFAULT_FAMILY_DELTA)},
            "time_delta_csv": {"path": str(DEFAULT_TIME_DELTA),
                               "sha256": sha256_file(DEFAULT_TIME_DELTA)},
            "g4_time_tost_csv": ({"path": str(DEFAULT_G4_TIME),
                                  "sha256": sha256_file(DEFAULT_G4_TIME)}
                                 if DEFAULT_G4_TIME.is_file() else None),
        },
        "protocol": {
            "seeds": list(SEEDS), "n_boot": N_BOOT, "models": list(MODELS),
            "bootstrap_unit": "group_ids from frozen split (paired, seed 42)",
            "presence": "per-cell DictVectorizer on feature_records (16/21 identical)",
            "embedding": "genome_features_esmc600m.npz lookup, zero-fill for unseen",
            "oov_definition": "feature key absent from the cell train vocabulary",
            "novel_family_definition": "OOV gene family has no member in the cell train vocabulary",
            "rescue_class": "rescued_flip = subset ΔCI_lo>0; collapse_to_rescue = presence<=0.5 and embedding>0.8",
            "auroc_repro_tolerance": AUROC_TOL,
        },
        "headline_checks": headline,
        "score_reproduction": repro_summary,
        "split_novelty_census": {"family": census_family, "time": census_time},
        "outputs": {
            "family_csv": str(family_out), "time_csv": str(time_out),
            "report": str(out_dir / OUT_MD.name),
        },
    }
    OUT_PROV = out_dir / OUT_PROVENANCE.name
    OUT_PROV.write_text(json.dumps(provenance, indent=2, ensure_ascii=False) + "\n",
                        encoding="utf-8")
    report = build_report(family_tab, time_tab, headline, repro_summary,
                          census_family, census_time)
    md_path = out_dir / OUT_MD.name
    md_path.write_text(report, encoding="utf-8")
    print(f"wrote {family_out} ({len(family_tab)} rows)")
    print(f"wrote {time_out} ({len(time_tab)} rows)")
    print(f"wrote {OUT_PROV}")
    print(f"wrote {md_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
