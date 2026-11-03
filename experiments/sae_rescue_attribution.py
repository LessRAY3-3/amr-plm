#!/usr/bin/env python3
"""H4: mechanistic attribution of family-fold rescue via SAE latents.

Question (mechanism chapter, last piece): frozen ESMC-600M embeddings rescue
collapsed family-fold cells (e.g. piperacillin/tazobactam 0.145 -> 0.959), and
rescue mass concentrates on ESBL/IRT near-WT lineages
(results/rescue_lineage/). WHICH latent features of the embedding space carry
the rescue signal?

Design (no existing number is rewritten; everything below is new output under
results/sae_rescue_attribution/):

  Spaces / tiers (8 dictionaries total):
    L18  = the four existing Stage-8 SAE tiers (scripts/25_sae.py, trained
           2026-10-19 on the 342 unique allele sequences embedded at ESMC-600M
           hidden layer 18, mean-residue pooling). REUSED as-is from
           results/sae/dict*/; their gates all failed (cos ~0.997, L0 217-3419
           > 200) — this analysis does not relitigate that verdict.
    LAST = four retrained tiers with the IDENTICAL recipes (dict4096/32768
           l1=0.02, dict1024 l1=0.1/0.3, 50 epochs, seed 42, batch=full 342)
           on the SAME 342 sequences embedded at the LAST ESMC-600M layer —
           the space in which the rescue classifier actually runs
           (embed_02_genome_pool: genome feature = mean of carried bla allele
           embeddings from results/embeddings/esmc600m_allele.npz).
           Weights: results/sae_rescue_attribution/sae_last_*/ (trained on
           m3max CPU with scripts/25_sae.py train; sha-pinned via meta.json).

  Fail-closed gates (abort before any table is written on mismatch):
    G1 input file shas == the rescue_lineage provenance anchors; every tier's
       sae_weights.npz sha == its meta.json weights_sha256; meta consistency
       (n_train=342, dim=1152).
    G2 genome-feature replication: re-pool allele embeddings exactly as
       embed_02_genome_pool and require bitwise agreement with the stored
       results/embeddings/genome_features_esmc600m.npz (also yields the
       per-genome *used allele list* used everywhere below).
    G3 per-genome score replication: refit logreg (seeds 42/43/44,
       16_kmer_baseline.get_model) on every stored-OK cell and require
       |mean predict_proba - stored score_embedding| <= 1e-9; the refit
       coefficients are then legitimate for the w-times-dictionary
       decomposition (T3).
    G4 headline anchors: stored-delta flip/OK counts and the pip-tazo
       0.145/0.959 pair, same checks as rescue_lineage_catalog.

  Analyses:
    T1 rescue-cell vs non-rescue-cell latent usage (per arm x tier):
       Mann-Whitney on genome-level latent activations for rows in flip cells
       (stored delta_ci_lo > 0, logreg, status OK) vs other OK cells;
       sensitivities: E. coli only, rescue_contrib>0 split, Spearman vs
       rescue_contrib. BH within (arm,test) and pooled BH over all
       (arm,test) x latent hypotheses per tier — the pooled family x latent
       convention from the 2026-10-27 sae_pooledbh closure, not min-q.
       Train-side sharing: median activation of hit latents on arm train
       genomes vs test rescue/non-rescue rows.
    T2 logreg-on-latents surrogate: same cell protocol as G3 but fitted on
       latent activations; AUROC (per-seed mean + mean-score) vs stored
       embedding/presence AUROCs (stored numbers read, never recomputed).
       Top |coef| latents with T1/T3 overlap flags.
    T3 w x dictionary decomposition (LAST tiers only): the frozen classifier
       margin w.x + b with x = mean allele embedding equals sum_j f_j(x) *
       (w.d_j) + w.b_dec + w.r(x); report the residual honestly, then rank
       latents by their mean positive contribution to R-genome margins in
       flip cells.
    T4/T5 allele-level views: per hit latent the top-activating library
       alleles (family / AMRFinder functional class / n_mut vs family WT) and
       a lineage-contrast join against rescue_lineage_catalog top carriers
       (CTX-M-14/27, SHV-12, TEM-30/33/40 ...) — does the rescue-carrying
       near-WT lineage set light the attributed latents?

Descriptive/boundary evidence only: no new confirmatory test, no causal claim,
no gate overturn. Negative results are reported as such.

Pure-logic helpers are exercised via ``--self-check`` (subprocess test file
tests/test_sae_rescue_attribution.py; no artifact reads in self-check).

Usage (repo root):
  .venv/bin/python experiments/sae_rescue_attribution.py --self-check
  .venv/bin/python experiments/sae_rescue_attribution.py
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

from amr_contract import read_fasta, sha256_file  # noqa: E402

# --------------------------------------------------------------------- paths
DEFAULT_PER_GENOME = REPO / "results/rescue_dose_response/per_genome_scores.csv"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_ALLELE_LABELS = REPO / "data/processed/bla_variant_labels.csv"
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_VARIANTS = REPO / "data/processed/amrfinder_variants.csv"
DEFAULT_FASTA = REPO / "data/processed/allele_seqs.fa"
DEFAULT_GENOME_FEAT = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_EMB_LAST = REPO / "results/embeddings/esmc600m_allele.npz"
DEFAULT_EMB_L18 = REPO / "results/embeddings/esmc600m_allele_L18.npz"
DEFAULT_EMB_LAST_DEDUP = REPO / "results/embeddings/esmc600m_allele_last_dedup342.npz"
DEFAULT_CATALOG = REPO / "results/rescue_lineage/rescue_lineage_catalog.csv"
SAE_L18_DIR = REPO / "results/sae"
OUT_DIR = REPO / "results/sae_rescue_attribution"

DELTA_CSVS: dict[str, tuple[Path, str]] = {
    "family": (
        REPO / "results/embed_baseline/paired_delta_vs_presence_family.csv",
        "family",
    ),
    "family_era_matched": (
        REPO / "results/era_matched/paired_delta_era_matched.csv",
        "family_era_matched",
    ),
    "family_era_matched_shv": (
        REPO / "results/multi_family_holdout/paired_delta_multi_family.csv",
        "family_era_matched_shv",
    ),
    "family_era_matched_tem": (
        REPO / "results/multi_family_holdout/paired_delta_multi_family.csv",
        "family_era_matched_tem",
    ),
}
ARM_SPLIT: dict[str, Path] = {
    "family": REPO / "data/processed/splits/family.npz",
    "family_era_matched":
        REPO / "data/processed/splits_era_matched/family_era_matched.npz",
    "family_era_matched_shv":
        REPO / "results/multi_family_holdout/splits/family_era_matched_shv.npz",
    "family_era_matched_tem":
        REPO / "results/multi_family_holdout/splits/family_era_matched_tem.npz",
}
ARM_LABEL = {
    "family": "family (era-unmatched control)",
    "family_era_matched": "CTX-M (era-matched)",
    "family_era_matched_shv": "SHV (era-matched)",
    "family_era_matched_tem": "TEM (era-matched)",
}

TIERS: list[dict] = [
    {"space": "L18", "name": "dict4096", "dir": SAE_L18_DIR / "dict4096"},
    {"space": "L18", "name": "dict32768", "dir": SAE_L18_DIR / "dict32768"},
    {"space": "L18", "name": "dict1024_l1x5", "dir": SAE_L18_DIR / "dict1024_l1x5"},
    {"space": "L18", "name": "dict1024_l1x15", "dir": SAE_L18_DIR / "dict1024_l1x15"},
    {"space": "LAST", "name": "sae_last_dict4096", "dir": OUT_DIR / "sae_last_dict4096"},
    {"space": "LAST", "name": "sae_last_dict32768",
     "dir": OUT_DIR / "sae_last_dict32768"},
    {"space": "LAST", "name": "sae_last_dict1024_l1x5",
     "dir": OUT_DIR / "sae_last_dict1024_l1x5"},
    {"space": "LAST", "name": "sae_last_dict1024_l1x15",
     "dir": OUT_DIR / "sae_last_dict1024_l1x15"},
]

PRIMARY_MODEL = "logreg"
SEEDS = (42, 43, 44)
SCORE_TOL = 1e-9
Q_THRESHOLD = 0.05
TOP_HITS_PER = 50
TOP_CARRIER_RANKS = 10
TOP_ROUTES = 200

# Fail-closed anchors copied from results/rescue_lineage/provenance.json
# (inputs) and the lineage/dose headline checks (counts). Never recomputed.
EXPECTED_SHA = {
    "per_genome": ("results/rescue_dose_response/per_genome_scores.csv",
                   "6a92a215194b191e3b6dfddbeb89cfc5f4c4e37b458ce23b31d8b545d1e1688e"),
    "inventory": ("data/processed/audit_v3/gene_inventory.csv",
                  "0b8a4f4b9a09735cc2b5373e56d5d5fb45a4821734e622404d54167df5cdec3b"),
    "allele_labels": ("data/processed/bla_variant_labels.csv",
                      "a3de01d340172eb3dde530d07c9bc3c38dab00e324c1e12a0466bce216fa1b7d"),
    "labels": ("data/processed/audit_v3/labels_genome_drug.csv",
               "38a5a4f6ea59016c4538b13d1445093f259739ebfa1dca0c09a5813bf68ffa2e"),
    "emb_l18": ("results/embeddings/esmc600m_allele_L18.npz",
                "cd96bb491dae1d35e1179201f2b1562afa761db439986b55ac758ec90fb71d7b"),
    "emb_last_dedup": ("results/embeddings/esmc600m_allele_last_dedup342.npz",
                       "768fe2e1b6f3337144cf4be51a9625380fbadcfe1980838ba3a68e655e4e97f5"),
}
HEADLINES_ALL_MODELS = [("family_ok_rows", 24), ("family_flips", 10)]
HEADLINES_LOGREG = [
    ("era_ok_rows", 7, "family_era_matched"),
    ("era_flips", 2, "family_era_matched"),
    ("shv_ok_rows", 9, "family_era_matched_shv"),
    ("tem_ok_rows", 9, "family_era_matched_tem"),
]
PIP_ANCHOR = (0.145, 0.959)

_SCRIPTS: dict[str, object] = {}


def load_script(tag: str, path: Path):
    spec = importlib.util.spec_from_file_location(tag, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    _SCRIPTS[tag] = mod
    return mod


def scripts():
    """Lazy script loads (pandas-free pure helpers stay testable without them)."""
    for key, path in (
        ("m16", REPO / "scripts/16_kmer_baseline.py"),
        ("m20", REPO / "scripts/20_embed_baseline.py"),
        ("m25", REPO / "scripts/25_sae.py"),
        ("m02", REPO / "scripts/embed_02_genome_pool.py"),
        ("m17", REPO / "scripts/17b_embed_alleles.py"),
    ):
        if key not in _SCRIPTS:
            load_script(key, path)
    return _SCRIPTS


# ---------------------------------------------------------------- pure logic

def strip_bla(symbol: str) -> str:
    s = str(symbol)
    return s[3:] if s.startswith("bla") else s


def classify_functional(allele_name: str) -> str:
    """Same coarse AMRFinder-name parse as rescue_lineage_catalog (kept local
    so the catalog's script_sha is not depended upon for a write path)."""
    n = str(allele_name or "").lower()
    if not n or n == "nan":
        return "unclassified"
    if "inhibitor-resistant" in n:
        return "IRT"
    if "carbapenem" in n and "hydrolyz" in n:
        return "carbapenemase"
    if "metallobeta" in n or "subclass b" in n:
        return "MBL"
    if "extended-spectrum class c" in n or (
        "class c" in n and "extended-spectrum" in n
    ):
        return "AmpC_ESBL_like"
    if "class c" in n or "cephalosporin-hydrolyzing" in n or "ampc" in n:
        return "AmpC"
    if "extended-spectrum" in n:
        return "ESBL"
    if "broad-spectrum" in n:
        return "broad_spectrum"
    return "other"


def rescue_class_map(ok: pd.DataFrame, flips: dict[str, set[tuple[str, str]]]) -> np.ndarray:
    """1 = row belongs to a flip (rescue) cell, 0 = other stored-OK cell row."""
    out = np.zeros(len(ok), dtype=bool)
    for i, r in enumerate(ok.itertuples()):
        out[i] = (r.species, r.drug) in flips.get(r.arm, set())
    return out


def dedupe_first_wins(ids: list[str], seq_of_id: dict[str, str]) -> list[str]:
    """fasta-order first-wins unique-sequence ids (25_sae.dedupe_sequences rule)."""
    seen: set[str] = set()
    keep: list[str] = []
    for i in ids:
        s = seq_of_id[i]
        if s not in seen:
            seen.add(s)
            keep.append(i)
    return keep


def allele_to_l18_rows(fasta_ids: list[str], l18_ids: list[str],
                       seq_of_id: dict[str, str]) -> dict[str, int]:
    """Every library allele id -> row index in the L18 (deduped) cache.

    A dropped duplicate maps to the kept first-wins id's row (identical
    sequence, identical embedding by construction of extract)."""
    kept = dedupe_first_wins(fasta_ids, seq_of_id)
    if kept != list(l18_ids):
        raise ValueError("L18 cache ids do not match the fasta-order dedup set")
    row = {a: i for i, a in enumerate(kept)}
    out: dict[str, int] = {}
    for a in fasta_ids:
        rep = next(b for b in kept if seq_of_id[b] == seq_of_id[a])
        out[a] = row[rep]
    return out


def wd_identity_check(W_enc: np.ndarray, b_enc: np.ndarray, W_dec: np.ndarray,
                      b_dec: np.ndarray, X: np.ndarray, w: np.ndarray,
                      b0: float) -> dict:
    """Exact algebra check: sum_j f_j (w.d_j) + w.b_dec + b0 == w.(f@W_dec+b_dec)+b0.

    Returns max abs error of the *identity* (not the SAE reconstruction
    residual — the residual vs the true margin is measured separately)."""
    torch_free = np.maximum(X @ W_enc + b_enc, 0.0)
    c = W_dec @ w
    lhs = torch_free @ c + w @ b_dec + b0
    rhs = (torch_free @ W_dec + b_dec) @ w + b0
    return {
        "identity_max_abs_err": float(np.abs(lhs - rhs).max()),
        "margin_scale": float(np.abs(rhs).max()),
    }


def contribution_share(values: np.ndarray) -> tuple[float, float, float]:
    """(sum of positive values, share of positives over positive total, mean of positives)."""
    v = np.asarray(values, dtype=float)
    pos = v[v > 0]
    total = float(pos.sum())
    share = float(len(pos)) / float(len(v)) if len(v) else 0.0
    return total, share, float(pos.mean()) if pos.size else 0.0


# --------------------------------------------------------------------- gates

def gate_inputs(m25) -> list[dict]:
    checks: list[dict] = []
    for name, (rel, want) in EXPECTED_SHA.items():
        p = REPO / rel
        got = sha256_file(p) if p.is_file() else None
        checks.append({"gate": "G1_sha", "input": name, "path": rel,
                       "expected": want, "actual": got,
                       "pass": got == want})
    fasta_sha = sha256_file(DEFAULT_FASTA)
    for rel, role in ((DEFAULT_EMB_LAST, "last"), (DEFAULT_EMB_L18, "L18")):
        with np.load(rel, allow_pickle=False) as d:
            ok = (str(d["sha256"]) == fasta_sha
                  and str(d["model"]) == "biohub/ESMC-600M"
                  and str(d["pooling"]) == "mean_residue")
        checks.append({"gate": "G1_emb_keys", "path": str(rel.relative_to(REPO)),
                       "role": role, "fasta_sha_match": bool(ok), "pass": bool(ok)})
    return checks


def gate_tiers(m25) -> tuple[list[dict], dict]:
    checks: list[dict] = []
    loaded: dict[str, dict] = {}
    for spec in TIERS:
        d = spec["dir"]
        meta_path, w_path = d / "meta.json", d / "sae_weights.npz"
        if not meta_path.is_file() or not w_path.is_file():
            checks.append({"gate": "G1_tier", "tier": spec["name"],
                           "pass": False, "error": "missing weights/meta"})
            continue
        meta = json.loads(meta_path.read_text())
        got = sha256_file(w_path)
        ok = (got == meta["weights_sha256"] and int(meta["n_train"]) == 342
              and int(meta["dim"]) == 1152 and int(meta["dict_size"])
              == {"dict4096": 4096, "dict32768": 32768, "dict1024_l1x5": 1024,
                  "dict1024_l1x15": 1024,
                  "sae_last_dict4096": 4096, "sae_last_dict32768": 32768,
                  "sae_last_dict1024_l1x5": 1024,
                  "sae_last_dict1024_l1x15": 1024}[spec["name"]])
        expect_layer = 18 if spec["space"] == "L18" else 36
        if meta.get("layer") is not None:
            ok = ok and int(meta["layer"]) == expect_layer
        checks.append({"gate": "G1_tier", "tier": spec["name"], "space": spec["space"],
                       "weights_sha_match": got == meta["weights_sha256"],
                       "cosine": float(meta["final"]["cosine"]),
                       "l0": float(meta["final"]["l0"]),
                       "gate_passed_recorded": bool(meta["gate"]["passed"]),
                       "l1": float(meta["l1"]), "epochs": int(meta["epochs"]),
                       "seed": int(meta["seed"]), "device": str(meta["device"]),
                       "created_utc": str(meta["created_utc"]),
                       "npz_sha256": str(meta["npz_sha256"]), "pass": bool(ok)})
        with np.load(w_path, allow_pickle=False) as wd:
            loaded[spec["name"]] = {
                "name": spec["name"],
                "space": spec["space"],
                "meta": meta,
                "W_enc": wd["W_enc"].astype(np.float32),
                "b_enc": wd["b_enc"].astype(np.float32),
                "W_dec": wd["W_dec"].astype(np.float32),
                "b_dec": wd["b_dec"].astype(np.float32),
            }
    return checks, loaded


def gate_features(m02, m25) -> tuple[list[dict], dict]:
    """G2: re-pool genome features; require bitwise equality with stored npz.

    Returns per-genome used-allele lists (the exact allele sets behind every
    classifier input row) for both spaces."""
    _labels = pd.read_csv(DEFAULT_LABELS, dtype=str, keep_default_na=False,
                         usecols=["genome_id"])
    variants = pd.read_csv(DEFAULT_VARIANTS, dtype=str, keep_default_na=False)
    rows = m02.allele_module().protein_allele_rows(variants)
    pairs = list(zip(rows["genome_id"].astype(str), rows["allele_id"].astype(str)))
    universe = m02.genome_universe(variants, DEFAULT_LABELS)
    ids_last, emb_last, _ = m02.load_allele_cache(DEFAULT_EMB_LAST)
    lookup_last = {a: emb_last[i] for i, a in enumerate(ids_last)}

    present: dict[str, set[str]] = {g: set() for g in universe}
    for g, a in pairs:
        if g in present:
            present[g].add(a)
    used: dict[str, list[str]] = {}
    for g, alleles in present.items():
        if not alleles:
            continue
        keep = [a for a in sorted(alleles) if a in lookup_last]
        if keep:
            used[g] = keep
    idx = {g: i for i, g in enumerate(universe)}
    feats = np.zeros((len(universe), emb_last.shape[1]), dtype=np.float32)
    for g, keep in used.items():
        feats[idx[g]] = np.mean(np.stack([lookup_last[a] for a in keep]), axis=0)

    with np.load(DEFAULT_GENOME_FEAT, allow_pickle=False) as stored:
        sg = stored["genome_ids"].astype(str).tolist()
        sf = stored["features"]
    if sg != universe:
        # stored universe order (sorted union) must equal recomputed order
        sg_pos = {g: i for i, g in enumerate(sg)}
        mismatch = sum(1 for g in universe
                       if not np.array_equal(feats[idx[g]], sf[sg_pos[g]]))
        n_genomes = len(sg)
    else:
        mismatch = int((~np.all(feats == sf, axis=1)).sum())
        n_genomes = len(sg)
    zero_bla = int(sum(1 for g, alleles in present.items()
                       if alleles and g not in used))
    checks = [{"gate": "G2_feature_replication", "n_genomes": n_genomes,
               "mismatching_genomes": mismatch,
               "genomes_with_bla_calls_none_in_cache": zero_bla,
               "pass": mismatch == 0}]

    # L18 space pooled features on the SAME used sets
    with np.load(DEFAULT_EMB_L18, allow_pickle=False) as d18:
        l18_ids = d18["ids"].astype(str).tolist()
        l18_emb = d18["embedding"]
    fasta = read_fasta(DEFAULT_FASTA)
    row_of = allele_to_l18_rows(list(fasta), l18_ids, fasta)
    feats18 = np.zeros_like(feats)
    missing18 = 0
    for g, keep in used.items():
        vecs = []
        for a in keep:
            if a not in row_of:
                missing18 += 1
                continue
            vecs.append(l18_emb[row_of[a]])
        if vecs:
            feats18[idx[g]] = np.mean(np.stack(vecs), axis=0)
    checks.append({"gate": "G2_l18_coverage", "alleles_missing_l18_rows": missing18,
                   "pass": missing18 == 0})
    return checks, {"universe": universe, "index": idx, "used": used,
                    "feats_last": feats, "feats_l18": feats18,
                    "present": present, "lookup_last": lookup_last,
                    "l18_ids": l18_ids, "l18_emb": l18_emb, "row_of": row_of,
                    "fasta": fasta}


def gate_headlines(stored: dict[str, pd.DataFrame]) -> list[dict]:
    checks = []
    fam = stored["family"]
    sub = fam[fam.status == "OK"]
    checks.append({"gate": "G4", "check": "family_ok_rows",
                   "expected": 24, "actual": int(len(sub)),
                   "pass": int(len(sub)) == 24})
    checks.append({"gate": "G4", "check": "family_flips_all_models",
                   "expected": 10,
                   "actual": int((sub.delta_ci_lo > 0).sum()),
                   "pass": int((sub.delta_ci_lo > 0).sum()) == 10})
    for name, exp, arm in HEADLINES_LOGREG:
        lg = stored[arm]
        s = lg[(lg.model == PRIMARY_MODEL) & (lg.status == "OK")]
        actual = int((s.delta_ci_lo > 0).sum()) if name.endswith("flips") else int(len(s))
        checks.append({"gate": "G4", "check": name, "expected": exp,
                       "actual": actual, "pass": actual == exp})
    row = stored["family"]
    row = row[(row.drug == "piperacillin/tazobactam") & (row.model == PRIMARY_MODEL)
              & (row.status == "OK")]
    if len(row) == 1:
        p, e = float(row.iloc[0].auroc_presence), float(row.iloc[0].auroc_embedding)
        checks.append({"gate": "G4", "check": "pip_tazo_presence",
                       "expected": PIP_ANCHOR[0], "actual": round(p, 3),
                       "pass": abs(round(p, 3) - PIP_ANCHOR[0]) < 5e-4})
        checks.append({"gate": "G4", "check": "pip_tazo_embedding",
                       "expected": PIP_ANCHOR[1], "actual": round(e, 3),
                       "pass": abs(round(e, 3) - PIP_ANCHOR[1]) < 5e-4})
    else:
        checks.append({"gate": "G4", "check": "pip_tazo_rows", "expected": 1,
                       "actual": int(len(row)), "pass": False})
    return checks


def load_stored_deltas() -> dict[str, pd.DataFrame]:
    out: dict[str, pd.DataFrame] = {}
    for arm, (csv, split_name) in DELTA_CSVS.items():
        if not csv.is_file():
            raise FileNotFoundError(f"missing stored delta CSV for {arm}: {csv}")
        df = pd.read_csv(csv)
        out[arm] = df[df["split"] == split_name].copy()
    return out

# ---------------------------------------------------------------- data prep

def arm_frames(m16, m20, stored: dict[str, pd.DataFrame]) -> dict:
    """Cells, flip classes, per-genome rows and split index sets per arm."""
    labels, _ = m16.split_module().load_labels(DEFAULT_LABELS)
    label_sha = sha256_file(DEFAULT_LABELS)
    # genome_id must stay verbatim text: labels load with dtype=str, and these
    # ids are numeric-looking strings whose trailing zeros die under float
    # inference ('562.140860' -> 562.14086 -> '562.14086'), which silently
    # mis-aligns stored rows against split test rows.
    per_genome = pd.read_csv(DEFAULT_PER_GENOME, dtype={"genome_id": str})
    ok = per_genome[(per_genome.model == PRIMARY_MODEL)
                    & (per_genome.status == "OK")].copy()
    flips: dict[str, set[tuple[str, str]]] = {}
    for arm, df in stored.items():
        lg = df[(df.model == PRIMARY_MODEL) & (df.status == "OK")]
        flips[arm] = {(r.species, r.drug) for r in lg.itertuples()
                      if r.delta_ci_lo > 0}
    cls = rescue_class_map(ok, flips)
    ok["is_rescue_cell"] = cls.astype(int)
    # membership sanity: every OK row's cell must be OK in stored deltas
    miss = []
    for arm, sub in ok.groupby("arm", sort=True):
        keys = {(r.species, r.drug) for r in sub.itertuples()}
        s = stored[str(arm)]
        s = s[(s.model == PRIMARY_MODEL) & (s.status == "OK")]
        skeys = {(r.species, r.drug) for r in s.itertuples()}
        diff = keys - skeys
        if diff:
            miss.append({"arm": str(arm), "missing_in_stored": sorted(map(str, diff))})
    sp_by_arm = {}
    for arm, path in ARM_SPLIT.items():
        sp, contract = m16.verified_split(path, labels, label_sha)
        sp_by_arm[arm] = (sp, contract)
    lookup, _prov = m20.load_feature_lookup(DEFAULT_GENOME_FEAT)
    return {"labels": labels, "label_sha": label_sha, "ok": ok, "flips": flips,
            "sp_by_arm": sp_by_arm, "lookup": lookup, "cell_membership_issues": miss}


def gate_scores(frames: dict) -> tuple[list[dict], dict]:
    """G3: refit logreg per stored-OK cell; scores must reproduce stored values.

    Returns (gate rows, per-cell fitted coefficients)."""
    s = scripts()
    m16, m20 = s["m16"], s["m20"]
    labels = frames["labels"]
    lookup = frames["lookup"]
    rows: list[dict] = []
    coefs: dict[tuple, list] = {}
    ok = frames["ok"]
    for (arm, species, drug), sub in ok.groupby(
            ["arm", "species", "drug"], sort=True):
        arm = str(arm)
        sp, _contract = frames["sp_by_arm"][arm]
        cells = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
        tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
        te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
        y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
        y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
        te_genomes = labels.iloc[te].genome_id.tolist()
        if len(tr) == 0 or len(te) == 0 or len(set(y_tr)) < 2 or len(set(y_te)) < 2:
            rows.append({"gate": "G3", "arm": arm, "species": species, "drug": drug,
                         "pass": False, "note": "cell not reproducible as OK"})
            continue
        X_tr, miss_tr = m20.feature_matrix(lookup, [labels.iloc[i].genome_id for i in tr])
        X_te, miss_te = m20.feature_matrix(lookup, te_genomes)
        seed_scores, seed_w = [], []
        for seed in SEEDS:
            clf = m16.get_model(PRIMARY_MODEL, seed)
            clf.fit(X_tr, y_tr)
            seed_scores.append(clf.predict_proba(X_te)[:, 1].astype(np.float64))
            seed_w.append((clf.coef_[0].astype(np.float64), float(clf.intercept_[0])))
        mean_e = np.mean(np.stack(seed_scores), axis=0)
        stored_map = dict(zip(sub.genome_id.astype(str),
                              sub.score_embedding.astype(float)))
        diffs = [abs(float(mean_e[i]) - stored_map[str(g)])
                 for i, g in enumerate(te_genomes) if str(g) in stored_map]
        max_d = max(diffs) if diffs else float("nan")
        aligned = len(diffs)
        okc = (aligned == len(te_genomes) == len(sub)
               and np.isfinite(max_d) and max_d <= SCORE_TOL)
        rows.append({"gate": "G3", "arm": arm, "species": species, "drug": drug,
                     "n_tr": int(len(tr)), "n_te": int(len(te)),
                     "n_stored_rows": int(len(sub)), "n_aligned": int(aligned),
                     "max_abs_score_diff": float(max_d) if diffs else None,
                     "zero_filled_features": int(miss_tr + miss_te),
                     "rescue_flip_cell": bool((species, drug) in frames["flips"][arm]),
                     "pass": bool(okc)})
        if okc:
            coefs[(arm, species, drug)] = seed_w
    return rows, coefs


# ------------------------------------------------------------------ latents

def latent_rows(X: np.ndarray, tier: dict) -> np.ndarray:
    """f = relu(X @ W_enc + b_enc) in float32, row-aligned with X."""
    return np.maximum(X.astype(np.float32) @ tier["W_enc"] + tier["b_enc"], 0.0,
                      dtype=np.float32)


def genome_latent_matrices(prepared: dict, frames: dict) -> dict:
    """Per space: test-row F and train-genome F for every arm (row order kept)."""
    ok = frames["ok"]
    feats = prepared["feats_last"]
    feats18 = prepared["feats_l18"]
    idx = prepared["index"]
    per_space = {"LAST": feats, "L18": feats18}
    out: dict[str, dict] = {}
    for space, X in per_space.items():
        te_genomes = ok.genome_id.astype(str).tolist()
        Xte = X[[idx[g] for g in te_genomes]]
        train_ids: dict[str, list[str]] = {}
        labels = frames["labels"]
        for arm, (sp, _c) in frames["sp_by_arm"].items():
            tr = sp["train_idx"]
            ids = sorted(set(str(g) for g in labels.iloc[tr].genome_id.tolist()))
            train_ids[arm] = ids
        Xtr = {}
        for arm, ids in train_ids.items():
            if ids:
                Xtr[arm] = X[[idx[g] for g in ids]]
            else:
                Xtr[arm] = np.zeros((0, X.shape[1]), dtype=X.dtype)
        out[space] = {"Xte": Xte, "Xtr": Xtr, "te_genomes": te_genomes,
                      "train_ids": train_ids}
    return out


# ----------------------------------------------------------------------- T1

def t1_all(tier: dict, space_rows: dict, frames: dict, m25) -> dict:
    """Per-arm latent tests: rescue rows vs non-rescue rows (+ sensitivities)."""
    ok = frames["ok"]
    F = latent_rows(space_rows["Xte"], tier)
    out: dict[str, dict[str, tuple[np.ndarray, np.ndarray]]] = {}
    counts: dict[str, dict] = {}
    # class sizes actually used by each (arm, test); the tests differ in their
    # contrast definition so the summary must not reuse one set of numbers.
    sizes: dict[str, tuple[int, int]] = {}
    fams: dict[str, tuple[np.ndarray, np.ndarray, int]] = {}
    for arm, sub in ok.groupby("arm", sort=True):
        arm = str(arm)
        mask = (ok.arm.astype(str) == arm).to_numpy()
        Fa = F[mask]
        cls = ok.loc[mask, "is_rescue_cell"].to_numpy(dtype=bool)
        contrib = ok.loc[mask, "rescue_contrib"].to_numpy(dtype=float)
        species = ok.loc[mask, "species"].to_numpy(dtype=str)
        genomes = ok.loc[mask, "genome_id"].astype(str).to_numpy()
        stats: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        counts.setdefault(arm, {})
        if cls.sum() >= 1 and (~cls).sum() >= 1:
            eff, p = m25.mwu_label_test(Fa, cls)
            stats["mwu_rescue_rows"] = (eff, p)
            sizes[f"{arm}|mwu_rescue_rows"] = (int(cls.sum()), int((~cls).sum()))
            counts[arm]["n_rescue_rows"] = int(cls.sum())
            counts[arm]["n_nonrescue_rows"] = int((~cls).sum())
        em = species == "Escherichia coli"
        if ((cls & em).sum() >= 10 and (~cls & em).sum() >= 10):
            eff, p = m25.mwu_label_test(Fa[em], cls[em])
            stats["mwu_ecoli"] = (eff, p)
            sizes[f"{arm}|mwu_ecoli"] = (int((cls & em).sum()),
                                         int((~cls & em).sum()))
            counts[arm]["n_ecoli_rescue"] = int((cls & em).sum())
            counts[arm]["n_ecoli_nonrescue"] = int((~cls & em).sum())
        posc = contrib > 0
        if posc.sum() >= 10 and (~posc).sum() >= 10:
            eff, p = m25.mwu_label_test(Fa, posc)
            stats["mwu_positive_contrib"] = (eff, p)
            sizes[f"{arm}|mwu_positive_contrib"] = (int(posc.sum()),
                                                    int((~posc).sum()))
        if len(contrib) >= 3:
            rho, p = m25.spearman_columns(Fa, contrib)
            stats["spearman_contrib"] = (rho, p)
            sizes[f"{arm}|spearman_contrib"] = (len(contrib), 0)
        # genome-level de-duplication (drop ambiguous-genome rows)
        ded = pd.DataFrame({"genome": genomes, "rescue": cls.astype(int),
                            "y": contrib}).groupby("genome", sort=True).agg(
            rescue=("rescue", "max"), nonres=("rescue", "min"),
            contrib=("y", "mean")).reset_index()
        amb = ded[(ded.rescue == 1) & (ded.nonres == 0)]
        keep = ded[~ded.genome.isin(amb.genome)]
        kmask = np.isin(genomes, keep.genome.to_numpy())
        y2 = (cls[kmask].astype(bool))
        # if a genome appears once in a rescue class, its rows share the class
        if y2.sum() >= 10 and (~y2).sum() >= 10:
            eff, p = m25.mwu_label_test(Fa[kmask], y2)
            stats["mwu_genomelevel"] = (eff, p)
            sizes[f"{arm}|mwu_genomelevel"] = (int(y2.sum()), int((~y2).sum()))
            counts[arm]["n_genomes_rescue"] = int(keep.rescue.sum())
            counts[arm]["n_genomes_nonrescue"] = int((1 - keep.rescue).sum())
            counts[arm]["n_genomes_ambiguous_dropped"] = int(len(amb))
        for fam, (eff, p) in stats.items():
            fams[f"{arm}|{fam}"] = (eff, p, int(Fa.shape[0]))
        out[arm] = stats
    q_by_fam = {fam: m25.bh_fdr(p) for fam, (_e, p, _n) in fams.items()}
    q_pooled = m25.pooled_bh_fdr({fam: p for fam, (_e, p, _n) in fams.items()})
    return {"per_arm": out, "counts": counts, "sizes": sizes, "q_fam": q_by_fam,
            "q_pooled": q_pooled, "F": F}


def t1b_train_medians(tier: dict, space_rows: dict, frames: dict,
                      hits: dict[str, list[int]]) -> list[list]:
    rows: list[list] = []
    ok = frames["ok"]
    F = latent_rows(space_rows["Xte"], tier)
    for arm, hlist in sorted(hits.items()):
        if not hlist:
            continue
        ids = space_rows["train_ids"].get(arm, [])
        if not ids:
            continue
        Xtr = space_rows["Xtr"][arm]
        mask = (ok.arm.astype(str) == arm).to_numpy()
        cls_rows = ok.loc[mask, "is_rescue_cell"].to_numpy(dtype=bool)
        Fa = F[mask]
        med_res = (np.median(Fa[cls_rows], axis=0) if cls_rows.any()
                   else np.full(F.shape[1], np.nan))
        med_non = (np.median(Fa[~cls_rows], axis=0) if (~cls_rows).any()
                   else np.full(F.shape[1], np.nan))
        for block in range(0, len(hlist), 512):
            cols = np.asarray(hlist[block:block + 512], dtype=np.int64)
            fb = np.maximum(Xtr @ tier["W_enc"][:, cols] + tier["b_enc"][cols],
                            0.0)
            med_tr = np.median(fb, axis=0)
            l0_tr = float((fb > 0).sum(axis=1).mean())
            for k, j in enumerate(cols):
                rows.append([tier.get("name", ""), arm, int(j),
                             f"{float(med_res[j]):.6g}",
                             f"{float(med_non[j]):.6g}",
                             f"{float(med_tr[k]):.6g}", f"{l0_tr:.6g}"])
    return rows


# ----------------------------------------------------------------------- T2

def t2_surrogate(tier: dict, prepared: dict, frames: dict, space: str,
                 m16, hits_by_arm: dict[str, set[int]]) -> tuple[list[dict], list[dict]]:
    from sklearn.metrics import roc_auc_score

    labels = frames["labels"]
    stored = frames["stored"]
    idx = prepared["index"]
    X_space = prepared["feats_last"] if space == "LAST" else prepared["feats_l18"]
    rows: list[dict] = []
    top_rows: list[dict] = []
    for arm in ARM_SPLIT:
        flip_cells = sorted(frames["flips"][arm])
        for species, drug in flip_cells:
            sp, _c = frames["sp_by_arm"][arm]
            cells_ix = np.flatnonzero(labels.species.eq(species)
                                      & labels.drug.eq(drug))
            tr = sp["train_idx"][np.isin(sp["train_idx"], cells_ix)]
            te = sp["test_idx"][np.isin(sp["test_idx"], cells_ix)]
            y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
            y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
            if len(tr) < 20 or len(te) < 10 or len(set(y_tr)) < 2 or len(set(y_te)) < 2:
                continue
            Xtr = X_space[[idx[str(labels.iloc[i].genome_id)] for i in tr]]
            Ftr = latent_rows(Xtr, tier)
            te_g = [str(labels.iloc[i].genome_id) for i in te]
            Xte = X_space[[idx[g] for g in te_g]]
            Fte = latent_rows(Xte, tier)
            seed_scores, coef_acc = [], np.zeros(Ftr.shape[1])
            aurocs = []
            for seed in SEEDS:
                clf = m16.get_model(PRIMARY_MODEL, seed)
                clf.fit(Ftr, y_tr)
                s = clf.predict_proba(Fte)[:, 1].astype(np.float64)
                seed_scores.append(s)
                coef_acc += np.abs(clf.coef_[0])
                aurocs.append(float(roc_auc_score(y_te, s)))
            mean_s = np.mean(np.stack(seed_scores), axis=0)
            auroc_mean_score = float(roc_auc_score(y_te, mean_s))
            st = stored[arm]
            strow = st[(st.model == PRIMARY_MODEL) & (st.species == species)
                       & (st.drug == drug)]
            stored_emb = float(strow.iloc[0].auroc_embedding) if len(strow) else math.nan
            stored_pres = float(strow.iloc[0].auroc_presence) if len(strow) else math.nan
            rows.append([tier["name"], arm, species, drug, len(tr), len(te),
                         f"{np.mean(aurocs):.6g}", f"{np.std(aurocs, ddof=1):.6g}",
                         f"{auroc_mean_score:.6g}", f"{stored_emb:.6g}",
                         f"{stored_pres:.6g}",
                         f"{np.mean(aurocs) - stored_pres:.6g}",
                         f"{stored_emb - stored_pres:.6g}"])
            coef = coef_acc / len(SEEDS)
            order = np.argsort(coef)[::-1][:20]
            hitset = hits_by_arm.get(arm, set())
            for rank, j in enumerate(order, start=1):
                top_rows.append([tier["name"], arm, species, drug, int(j), rank,
                                 f"{float(coef[j]):.6g}",
                                 int(j in hitset)])
    return rows, top_rows


# ----------------------------------------------------------------------- T3

def t3_wd(tier: dict, frames: dict, coefs: dict,
          hits_by_arm: dict[str, set[int]],
          t2_top: set[tuple[str, int]]) -> tuple[list[dict], list[dict]]:
    """Classifier-weight x dictionary attribution for flip cells (LAST tiers)."""
    ok = frames["ok"]
    idx = frames["index"]
    feats = frames["feats_last"]
    res_rows: list[dict] = []
    top_rows: list[dict] = []
    W_dec, b_dec = tier["W_dec"].astype(np.float64), tier["b_dec"].astype(np.float64)
    W_enc, b_enc = tier["W_enc"], tier["b_enc"]
    for (arm, species, drug), seed_w in sorted(coefs.items(), key=str):
        if (species, drug) not in frames["flips"].get(arm, set()):
            continue
        sub = ok[(ok.arm.astype(str) == arm) & (ok.species == species)
                 & (ok.drug == drug)]
        genomes = sub.genome_id.astype(str).tolist()
        y = sub.y.to_numpy(dtype=int)
        Xte = feats[[idx[g] for g in genomes]].astype(np.float64)
        n, D = Xte.shape[0], tier["W_dec"].shape[0]
        ws = np.stack([w for w, _b in seed_w])          # (3, 1152)
        bs = np.array([b for _w, b in seed_w])          # (3,)
        wbar = ws.mean(axis=0)
        cbar = W_dec @ wbar
        # per-genome true mean margin and reconstruction via latents
        true_m = Xte @ wbar.T + bs.mean()
        recon = np.zeros(n)
        # x_hat tracking (n x D x 1152 work) is kept for the small dictionaries
        # only; for dict32768 it is skipped and the column left blank.
        track_x = D <= 4096
        xhat = np.zeros((n, 1152))
        contrib_pos = np.zeros(D)
        contrib_neg = np.zeros(D)
        chunk = 512
        for c0 in range(0, D, chunk):
            c1 = min(c0 + chunk, D)
            cblk = W_dec[c0:c1]                          # (B,1152)
            fblk = np.maximum(Xte.astype(np.float32) @ W_enc[:, c0:c1]
                              + b_enc[c0:c1], 0.0).astype(np.float64)
            cb = cblk @ wbar                             # (B,)
            recon += fblk @ cb
            if track_x:
                xhat += fblk @ cblk
            contrib_pos[c0:c1] = fblk[y == 1].sum(axis=0) * cb
            contrib_neg[c0:c1] = fblk[y == 0].sum(axis=0) * cb
        xhat = xhat + b_dec
        recon = recon + wbar @ b_dec + bs.mean()
        resid = true_m - recon
        # recon == w . x_hat + b with x_hat the SAE reconstruction of x, so the
        # residual is the classifier's sensitivity to SAE reconstruction error.
        # (An unclipped sum_j z_j c_j reference is NOT a truncation control: an
        # overcomplete dictionary is not a tight frame, sum_j d_j d_j^T != I.)
        cos_rec = np.einsum("ij,ij->i", Xte, xhat) \
            / (np.linalg.norm(Xte, axis=1) * np.linalg.norm(xhat, axis=1) + 1e-30)
        ident = wd_identity_check(W_enc, b_enc, W_dec.astype(np.float32), b_dec,
                                  Xte[:64].astype(np.float32),
                                  ws.mean(axis=0).astype(np.float32), float(bs.mean()))
        ss_res = float(np.sum(resid ** 2))
        ss_tot = float(np.sum((true_m - true_m.mean()) ** 2)) or float("nan")
        r2 = 1.0 - ss_res / ss_tot if ss_tot and np.isfinite(ss_tot) else math.nan
        # The standard (raw) R2 is dominated by the reconstruction's systematic
        # offset, so also report the de-meaned R2: does the latent decomposition
        # track the genome-to-genome margin *variation* that separates classes?
        r2_c = (1.0 - float(np.sum((resid - resid.mean()) ** 2)) / ss_tot
                if ss_tot and np.isfinite(ss_tot) else math.nan)
        res_rows.append([tier["name"], arm, species, drug, n, D,
                         f"{float(np.abs(resid).max()):.6g}",
                         f"{float(np.median(np.abs(resid))):.6g}",
                         f"{float(np.median(np.abs(true_m))):.6g}",
                         f"{r2:.6g}", f"{r2_c:.6g}",
                         f"{float(np.std(true_m)):.6g}",
                         f"{float(np.std(resid)):.6g}",
                         f"{float(np.median(cos_rec)):.6g}" if track_x else "",
                         f"{ident['identity_max_abs_err']:.3g}"])
        pos = np.where(contrib_pos > 0)[0]
        order = pos[np.argsort(contrib_pos[pos])[::-1]][:50]
        total = float(contrib_pos[pos].sum()) or float("nan")
        for rank, j in enumerate(order, start=1):
            top_rows.append([tier["name"], arm, species, drug, int(j), rank,
                             f"{float(contrib_pos[j]):.6g}",
                             f"{float(contrib_pos[j]) / total:.6g}",
                             f"{float(cbar[j]):.6g}",
                             int(int(j) in hits_by_arm.get(arm, set())),
                             int((tier["name"], int(j)) in t2_top),
                             f"{float(contrib_neg[j]):.6g}"])
    return res_rows, top_rows


# ----------------------------------------------------------------- T4 / T5

def allele_tables(prepared: dict, tiers: dict, hits: dict[str, dict[str, list[int]]],
                  catalog: pd.DataFrame,
                  source: str = "t1_cell_class") -> tuple[list[dict], list[dict]]:
    """Allele-level views of hit latents: top-activating library alleles (T5)
    and cross-family/cross-class medians (grammar).

    ``source`` labels which latent set is being read out (cell-class hits from
    T1 versus classifier-carrier latents from the T3 w-by-dictionary split), so
    the two views can share one table without being confused.
    """
    fasta = prepared["fasta"]
    fasta_ids = list(fasta)
    with np.load(DEFAULT_EMB_LAST, allow_pickle=False) as d:
        last_ids = d["ids"].astype(str).tolist()
        last_emb = d["embedding"]
    row_last = {a: i for i, a in enumerate(last_ids)}
    l18_emb = prepared["l18_emb"]
    row18 = prepared["row_of"]
    av = pd.read_csv(DEFAULT_ALLELE_LABELS)
    gene_family = dict(zip(av["allele"].astype(str), av["gene_family"].astype(str)))
    n_mut = dict(zip(av["allele"].astype(str), av["n_variants"].astype(float)))
    inv = pd.read_csv(DEFAULT_INVENTORY, dtype=str, keep_default_na=False)
    name_by_allele: dict[str, str] = {}
    for r in inv[inv.call_kind == "bla_protein"].itertuples():
        name_by_allele.setdefault(strip_bla(r.gene_symbol), str(r.allele_name))
    arm_to_label = {"family_era_matched": "CTX-M",
                    "family_era_matched_shv": "SHV",
                    "family_era_matched_tem": "TEM"}
    carrier_rank: dict[tuple[str, str], tuple[float, float]] = {}
    for (al, allele), sub in catalog.groupby(["arm_label", "allele"], sort=True):
        r = sub.iloc[0]
        carrier_rank[(str(al), str(allele))] = (float(r.rank_positive),
                                                float(r.sum_rc_positive))

    fam_arr = np.array([gene_family.get(a, a.split("-")[0]) for a in fasta_ids])
    cls_arr = np.array([classify_functional(name_by_allele.get(a, ""))
                        for a in fasta_ids])
    lab = np.array([a in n_mut for a in fasta_ids])
    near_wt = np.array([np.isfinite(n_mut.get(a, float("nan")))
                        and n_mut.get(a, float("nan")) <= 3 for a in fasta_ids])

    top_rows: list[list] = []
    grammar_rows: list[list] = []

    def gfmt(v: float) -> str:
        return f"{float(v):.6g}" if np.isfinite(v) else ""

    for tname, tier in tiers.items():
        space = tier["space"]
        X = (np.stack([last_emb[row_last[a]] for a in fasta_ids])
             if space == "LAST"
             else np.stack([l18_emb[row18[a]] for a in fasta_ids]))
        F = latent_rows(X, tier)
        for arm, hlist in sorted(hits.get(tname, {}).items()):
            if not hlist:
                continue
            label = arm_to_label.get(arm, "")
            for j in sorted(hlist):
                act = F[:, j]
                order = np.argsort(act, kind="stable")[::-1][:10]
                fams_top: dict[str, int] = {}
                for jrank, i in enumerate(order, start=1):
                    a = fasta_ids[int(i)]
                    fam = str(fam_arr[int(i)])
                    cls = str(cls_arr[int(i)])
                    nm = float(n_mut.get(a, float("nan")))
                    rk, sr = carrier_rank.get((label, a), (float("nan"),
                                                           float("nan")))
                    fams_top[fam] = fams_top.get(fam, 0) + 1
                    top_rows.append([tname, arm, int(j), jrank, a,
                                     gfmt(act[int(i)]), fam, cls, gfmt(nm),
                                     gfmt(rk), gfmt(sr), source])
                med = {}
                for famname in ("CTX-M", "SHV", "TEM", "KPC"):
                    m = fam_arr == famname
                    med[famname] = float(np.median(act[m])) if m.any() else float("nan")
                for clsname, key in (("ESBL", "median_ESBL"),
                                     ("IRT", "median_IRT"),
                                     ("broad_spectrum", "median_broad_spectrum")):
                    m = cls_arr == clsname
                    med[key] = float(np.median(act[m])) if m.any() else float("nan")
                med["median_near_wt_nmut_le3"] = (
                    float(np.median(act[near_wt & lab]))
                    if (near_wt & lab).any() else float("nan"))
                med["median_far_nmut_gt3"] = (
                    float(np.median(act[lab & ~near_wt]))
                    if (lab & ~near_wt).any() else float("nan"))
                med["median_all_labeled"] = (
                    float(np.median(act[lab])) if lab.any() else float("nan"))
                grammar_rows.append(
                    [tname, arm, int(j), gfmt(med["CTX-M"]), gfmt(med["SHV"]),
                     gfmt(med["TEM"]), gfmt(med["KPC"]), gfmt(med["median_ESBL"]),
                     gfmt(med["median_IRT"]), gfmt(med["median_broad_spectrum"]),
                     gfmt(med["median_near_wt_nmut_le3"]),
                     gfmt(med["median_far_nmut_gt3"]),
                     gfmt(med["median_all_labeled"]),
                     ";".join(f"{k}:{v}" for k, v in sorted(fams_top.items())),
                     source])
    return top_rows, grammar_rows


def t3_carrier_hits(wd_top_rows: list[list]) -> dict[str, dict[str, set[int]]]:
    """Per tier/arm, latents in a flip cell's top-10 positive-contribution list."""
    out: dict[str, dict[str, set[int]]] = {}
    for r in wd_top_rows:
        if int(r[5]) > TOP_CARRIER_RANKS:
            continue
        out.setdefault(str(r[0]), {}).setdefault(str(r[1]), set()).add(int(r[4]))
    return out


def lineage_contrast(hit_sets: dict[str, dict[str, dict[str, set[int]]]],
                     allele_top: list[list], catalog: pd.DataFrame) -> list[list]:
    """Lineage-catalog carriers x hit-latent membership, per tier / arm / source.

    Arms with no hit latents are still emitted with n_hit_latents = 0 so a
    missing contrast reads as "nothing to attribute", not "row forgotten".
    ``in_top10`` is taken from the allele-level activation table (the strongest
    ten library alleles of each hit latent), never from the family-count string.
    """
    rows: list[list] = []
    top_by_key: dict[tuple, set[str]] = {}
    for r in allele_top:
        top_by_key.setdefault((str(r[0]), str(r[1]), str(r[-1])), set()).add(
            str(r[4]))
    for arm_label_name, key in (("CTX-M", "family_era_matched"),
                                ("SHV", "family_era_matched_shv"),
                                ("TEM", "family_era_matched_tem")):
        sub = catalog[catalog.arm_label == arm_label_name].sort_values(
            "rank_positive")
        if sub.empty:
            continue
        for source in sorted({s for t in hit_sets.values() for a in t.values()
                             for s in a}):
            for tname in sorted(hit_sets):
                cols = hit_sets[tname].get(key, {}).get(source, set())
                space = next(t["space"] for t in TIERS if t["name"] == tname)
                seen = top_by_key.get((tname, key, source), set())
                for _, r in sub.head(12).iterrows():
                    allele = str(r["allele"])
                    rows.append([tname, space, source, arm_label_name, allele,
                                 str(r["functional_class"]),
                                 float(r["n_mut"]) if pd.notna(r["n_mut"]) else "",
                                 int(r["rank_positive"]),
                                 float(r["sum_rc_positive"]), len(cols),
                                 int(allele in seen)])
    return rows


# ---------------------------------------------------------------- outputs

def write_tables(m25, tables: dict[str, list], header_map: dict[str, list[str]],
                 out_dir: Path) -> list[Path]:
    paths: list[Path] = []
    for name, header in header_map.items():
        rows = tables[name]
        bad = [i for i, r in enumerate(rows) if len(r) != len(header)]
        if bad:
            raise AssertionError(
                f"{name}: {len(bad)} row(s) with wrong column count "
                f"(first index {bad[0]}, {len(rows[bad[0]])} cols vs "
                f"{len(header)} header fields)")
        p = out_dir / f"{name}.csv"
        m25.write_csv_with_sha(p, header, rows)
        paths.append(p)
        print(f"[sae_rescue] wrote {p.name} rows={len(rows)}", flush=True)
    return paths


# ------------------------------------------------------------------ runner

def run_analysis(args) -> int:
    s = scripts()
    m16, m20, m25, m02 = s["m16"], s["m20"], s["m25"], s["m02"]
    out_dir = Path(args.out_dir)
    gates: list[dict] = []

    gates += gate_inputs(m25)
    tier_checks, tiers = gate_tiers(m25)
    gates += tier_checks
    stored = load_stored_deltas()
    gates += gate_headlines(stored)
    if not all(g["pass"] for g in gates):
        bad = [g for g in gates if not g.get("pass")]
        for g in bad:
            print(f"[sae_rescue] GATE FAIL: {g}", file=sys.stderr, flush=True)
        save_gate_fail(out_dir, gates)
        return 2

    feat_checks, prepared = gate_features(m02, m25)
    gates += feat_checks
    if not all(g["pass"] for g in feat_checks):
        for g in feat_checks:
            print(f"[sae_rescue] GATE FAIL: {g}", file=sys.stderr, flush=True)
        save_gate_fail(out_dir, gates)
        return 2

    frames = arm_frames(m16, m20, stored)
    frames["stored"] = stored
    frames["feats_last"] = prepared["feats_last"]
    frames["index"] = prepared["index"]
    if frames["cell_membership_issues"]:
        print(f"[sae_rescue] GATE FAIL cell membership: "
              f"{frames['cell_membership_issues']}", file=sys.stderr, flush=True)
        save_gate_fail(out_dir, gates)
        return 2

    score_rows, coefs = gate_scores(frames)
    gates += score_rows
    n_fail = sum(1 for r in score_rows if not r["pass"])
    if n_fail:
        print(f"[sae_rescue] GATE FAIL G3 cells={n_fail}", file=sys.stderr,
              flush=True)
        save_gate_fail(out_dir, gates, extra=score_rows)
        return 2
    print(f"[sae_rescue] G3 reproduced {len(score_rows)} cells "
          f"(max diff {max(r['max_abs_score_diff'] or 0 for r in score_rows):.2e})",
          flush=True)

    space_rows = genome_latent_matrices(prepared, frames)

    # ---- T1 over all tiers
    tier_results: dict[str, dict] = {}
    hits: dict[str, dict[str, set[int]]] = {}
    primary_rows: list[list] = []
    secondary_rows: list[list] = []
    summary_rows: list[list] = []
    t1b_rows: list[list] = []
    for spec in TIERS:
        name = spec["name"]
        if args.tiers and name not in args.tiers.split(","):
            continue
        space = spec["space"]
        tr = t1_all(tiers[name], space_rows[space], frames, m25)
        tier_results[name] = {"space": space, **tr}
        h: dict[str, set[int]] = {}
        for arm, stats in tr["per_arm"].items():
            for fam, (eff, p) in stats.items():
                qp = tr["q_pooled"][f"{arm}|{fam}"]
                full = fam == "mwu_rescue_rows"
                sig = np.nonzero(qp < Q_THRESHOLD)[0]
                order = sig[np.lexsort((-np.abs(eff[sig]), qp[sig]))]
                if full:
                    h[arm] = set(int(j) for j in order[:TOP_HITS_PER])
                    for j in np.arange(len(qp)):
                        if full:
                            primary_rows.append([name, arm, int(j),
                                                 f"{float(eff[j]):.6g}",
                                                 f"{float(p[j]):.6g}",
                                                 f"{float(tr['q_fam'][f'{arm}|{fam}'][j]):.6g}",
                                                 f"{float(qp[j]):.6g}"])
                else:
                    for j in order[:TOP_ROUTES]:
                        secondary_rows.append([name, arm, fam, int(j),
                                               f"{float(eff[j]):.6g}",
                                               f"{float(p[j]):.6g}",
                                               f"{float(tr['q_fam'][f'{arm}|{fam}'][j]):.6g}",
                                               f"{float(qp[j]):.6g}"])
                sz = tr["sizes"].get(f"{arm}|{fam}", (-1, -1))
                summary_rows.append([name, space, arm, fam,
                                     int(sz[0]), int(sz[1]),
                                     int((qp < Q_THRESHOLD).sum()),
                                     f"{float(np.min(qp)):.6g}" if len(qp) else "",
                                     f"{float(np.max(np.abs(eff[np.argsort(qp)[:1]]))):.6g}"
                                     if len(qp) else ""])
            if not stats:
                summary_rows.append([name, space, arm, "no-test-classes", -1, -1, 0, "", ""])
        hits[name] = h
        if not args.skip_t1b:
            hl = {arm: sorted(h.get(arm, set())) for arm in h}
            t1b_rows += t1b_train_medians(tiers[name], space_rows[space], frames, hl)

    # ---- T2 (cap dict32768 for memory; recorded as skipped)
    t2_rows: list[list] = []
    t2_top_rows: list[list] = []
    t2_top: set[tuple[str, int]] = set()
    for spec in TIERS:
        name = spec["name"]
        if name not in tier_results:
            continue
        if "32768" in name:
            if args.skip_t2_32768:
                continue
        t2r, t2t = t2_surrogate(tiers[name], prepared, frames, spec["space"],
                               m16, {a: v for a, v in hits[name].items()})
        t2_rows += t2r
        t2_top_rows += t2t
        for r in t2t:
            if int(r[7]) == 1 or r[4] is not None:
                t2_top.add((str(r[0]), int(r[4])))
    # ---- T3 (LAST space, functional dictionaries only)
    t3_res_rows: list[list] = []
    t3_top_rows: list[list] = []
    for spec in TIERS:
        name = spec["name"]
        if spec["space"] != "LAST" or name not in tier_results:
            continue
        meta = tiers[name]["meta"]
        if float(meta["final"]["cosine"]) < 0.9:
            print(f"[sae_rescue] T3 skips {name}: cosine "
                  f"{meta['final']['cosine']:.3f} (degenerate dictionary)",
                  flush=True)
            continue
        r1, r2 = t3_wd(tiers[name], frames, coefs, hits[name], t2_top)
        t3_res_rows += r1
        t3_top_rows += r2

    # ---- T4/T5 + lineage contrast
    # Two latent sets are read out: the T1 cell-class hits (which latent
    # separates rescue rows from non-rescue rows) and the T3 classifier
    # carriers (which latents actually move the refitted logreg margin in the
    # flip cells). Both are joined to the lineage catalog carriers.
    catalog = pd.read_csv(DEFAULT_CATALOG)
    tiers_used = {n: tiers[n] for n in tier_results}
    top_hits = {n: {a: sorted(v) for a, v in hits[n].items()}
                for n in tier_results}
    carrier_hits = t3_carrier_hits(t3_top_rows)
    carrier_sorted = {n: {a: sorted(v) for a, v in d.items()}
                      for n, d in carrier_hits.items()}
    allele_top_rows, grammar_rows = allele_tables(
        prepared, tiers_used, top_hits, catalog, "t1_cell_class")
    c_top, c_gram = allele_tables(prepared, tiers_used, carrier_sorted, catalog,
                                 "t3_classifier_carrier")
    allele_top_rows += c_top
    grammar_rows += c_gram
    hit_sets: dict[str, dict[str, dict[str, set[int]]]] = {}
    for n in tier_results:
        hit_sets.setdefault(n, {})
        for a, v in hits[n].items():
            hit_sets[n].setdefault(a, {})["t1_cell_class"] = set(v)
        for a, v in carrier_hits.get(n, {}).items():
            hit_sets[n].setdefault(a, {})["t3_classifier_carrier"] = set(v)
    lc_rows = lineage_contrast(hit_sets, allele_top_rows, catalog)

    # ---- write
    out_dir.mkdir(parents=True, exist_ok=True)
    tables = {
        "latent_cell_compare_primary": primary_rows,
        "latent_cell_compare_secondary": secondary_rows,
        "latent_test_summary": summary_rows,
        "latent_train_median": t1b_rows,
        "logreg_latents_cells": t2_rows,
        "logreg_latents_topcoef": t2_top_rows,
        "wd_residuals": t3_res_rows,
        "wd_attribution_top": t3_top_rows,
        "latent_allele_top": allele_top_rows,
        "latent_family_grammar": grammar_rows,
        "lineage_latent_contrast": lc_rows,
    }
    headers = {
        "latent_cell_compare_primary": ["tier", "arm", "latent_id", "statistic",
                                        "p", "q_within_arm", "q_pooled"],
        "latent_cell_compare_secondary": ["tier", "arm", "test", "latent_id",
                                          "statistic", "p", "q_within_arm",
                                          "q_pooled"],
        "latent_test_summary": ["tier", "space", "arm", "test", "n_class_pos_rows",
                                "n_class_neg_rows", "n_pooled_q_lt_0.05",
                                "min_q_pooled", "max_abs_effect_at_min_q"],
        "latent_train_median": ["tier", "arm", "latent_id", "median_test_rescue",
                                "median_test_nonrescue", "median_train_genomes",
                                "train_l0_mean"],
        "logreg_latents_cells": ["tier", "arm", "species", "drug", "n_train",
                                 "n_test", "auroc_latents_per_seed_mean",
                                 "auroc_latents_per_seed_std",
                                 "auroc_latents_of_mean_score",
                                 "auroc_embedding_stored", "auroc_presence_stored",
                                 "delta_latent_minus_presence_stored",
                                 "delta_embedding_minus_presence_stored"],
        "logreg_latents_topcoef": ["tier", "arm", "species", "drug", "latent_id",
                                   "rank", "mean_abs_coef", "in_t1_hits"],
        "wd_residuals": ["tier", "arm", "species", "drug", "n_test", "dict_size",
                         "max_abs_margin_minus_recon", "median_abs_residual",
                         "median_abs_margin", "recon_r2_vs_mean_margin",
                         "recon_r2_centered",
                         "std_margin", "std_relu_residual",
                         "median_cos_x_vs_sae_recon",
                         "algebra_identity_err"],
        "wd_attribution_top": ["tier", "arm", "species", "drug", "latent_id",
                               "rank", "contrib_pos_R_rows", "share_pos",
                               "mean_cbar", "in_t1_hits", "in_t2_topcoef",
                               "contrib_neg_S_rows"],
        "latent_allele_top": ["tier", "arm", "latent_id", "allele_rank", "allele",
                              "activation", "gene_family", "functional_class",
                              "n_mut_vs_family_wt", "catalog_rank_positive",
                              "catalog_sum_rc_positive", "hit_source"],
        "latent_family_grammar": ["tier", "arm", "latent_id", "median_CTX-M",
                                  "median_SHV", "median_TEM", "median_KPC",
                                  "median_ESBL", "median_IRT",
                                  "median_broad_spectrum", "median_near_wt_nmut_le3",
                                  "median_far_nmut_gt3", "median_all_labeled",
                                  "top10_family_counts", "hit_source"],
        "lineage_latent_contrast": ["tier", "space", "hit_source", "arm_label", "allele",
                                    "functional_class", "n_mut",
                                    "catalog_rank_positive",
                                    "catalog_sum_rc_positive", "n_hit_latents",
                                    "allele_in_top10_of_any_hit_latent"],
    }
    paths = write_tables(m25, tables, headers, out_dir)

    gates_path = out_dir / "gates.csv"
    gate_rows = []
    gheader = ["gate", "check", "input", "path", "role", "tier", "space",
               "expected", "actual", "pass", "weights_sha_match", "cosine", "l0",
               "gate_passed_recorded", "l1", "epochs", "seed", "device",
               "created_utc", "npz_sha256", "n_genomes", "mismatching_genomes",
               "genomes_with_bla_calls_none_in_cache", "alleles_missing_l18_rows",
               "arm", "species", "drug", "n_tr", "n_te", "n_stored_rows",
               "n_aligned", "max_abs_score_diff", "zero_filled_features",
               "rescue_flip_cell", "note", "fasta_sha_match"]
    for g in gates:
        gate_rows.append([g.get(k, "") for k in gheader])
    m25.write_csv_with_sha(gates_path, gheader, gate_rows)
    paths.append(gates_path)

    membership_rows = []
    for sub in ok_membership_counts(frames["ok"]):
        membership_rows.append(sub)
    mem_path = out_dir / "cell_membership.csv"
    m25.write_csv_with_sha(
        mem_path,
        ["arm", "species", "drug", "class", "n_rows", "n_genomes"],
        membership_rows)
    paths.append(mem_path)

    prov = build_provenance(frames, gates, tiers, args)
    prov_path = out_dir / "provenance.json"
    m25.save_json(prov_path, prov)
    Path(str(prov_path) + ".sha256").write_text(
        f"{sha256_file(prov_path)}  {prov_path.name}\n")
    print("[sae_rescue] done", flush=True)
    return 0


def ok_membership_counts(ok: pd.DataFrame) -> list[list]:
    rows = []
    for (arm, species, drug, cls), sub in ok.groupby(
            ["arm", "species", "drug", "is_rescue_cell"], sort=True):
        rows.append([str(arm), str(species), str(drug),
                     "rescue_cell" if int(cls) == 1 else "non_rescue_ok_cell",
                     int(len(sub)), int(sub.genome_id.nunique())])
    return rows


def save_gate_fail(out_dir: Path, gates: list[dict],
                   extra: list[dict] | None = None) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    payload = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "status": "FAIL_CLOSED: gates not passed, no analysis outputs written",
        "gates": gates + (extra or []),
    }
    p = out_dir / "gate_failure.json"
    p.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def build_provenance(frames, gates, tiers, args) -> dict:
    import platform
    return {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "script": "experiments/sae_rescue_attribution.py",
        "script_sha256": sha256_file(REPO / "experiments/sae_rescue_attribution.py"),
        "machine": {"node": platform.node(), "system": platform.system(),
                    "machine": platform.machine(),
                    "role": "m4air analysis; LAST-space tiers trained on m3max CPU "
                            "(scripts/25_sae.py train, device recorded in each "
                            "meta.json)"},
        "git_commit": "none (no git commit per red line)",
        "library_versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "sklearn": __import__("sklearn").__version__,
            "scipy": __import__("scipy").__version__,
        },
        "question": "which SAE latent features carry family-fold rescue "
                    "(rescue cells vs non-rescue cells; lineage carriers)",
        "relation_to_prior_sae": "does NOT relitigate the Stage-8 four-tier gate "
                                 "verdict (all four failed; reported as-is). "
                                 "L18 tiers reused; LAST-space replicas of the "
                                 "same recipes trained for classifier-space "
                                 "decomposition; gates recorded, never raised.",
        "inputs_sha256": {k: sha256_file(p) for k, p in {
            "per_genome_scores": DEFAULT_PER_GENOME,
            "gene_inventory": DEFAULT_INVENTORY,
            "bla_variant_labels": DEFAULT_ALLELE_LABELS,
            "labels_genome_drug": DEFAULT_LABELS,
            "amrfinder_variants": DEFAULT_VARIANTS,
            "allele_seqs_fasta": DEFAULT_FASTA,
            "emb_last": DEFAULT_EMB_LAST,
            "emb_l18": DEFAULT_EMB_L18,
            "emb_last_dedup342": DEFAULT_EMB_LAST_DEDUP,
            "genome_features": DEFAULT_GENOME_FEAT,
            "rescue_lineage_catalog": DEFAULT_CATALOG,
        }.items()},
        "tier_meta": {name: t["meta"] for name, t in tiers.items()},
        "arms": {a: ARM_LABEL[a] for a in ARM_SPLIT},
        "flips": {a: sorted(frames["flips"][a]) for a in frames["flips"]},
        "n_ok_rows": int(len(frames["ok"])),
        "gate_summary": {
            "n_gates": len(gates),
            "n_pass": int(sum(1 for g in gates if g.get("pass"))),
            "G3_cells": int(sum(1 for g in gates if g.get("gate") == "G3")),
            "G3_max_score_diff": max((g.get("max_abs_score_diff") or 0.0)
                                     for g in gates if g.get("gate") == "G3"),
        },
        "conventions": {
            "rescue_cell_rule": "stored paired-delta CSVs, logreg, status OK, "
                                "delta_ci_lo > 0 (rescue_lineage_catalog rule)",
            "fdr": "BH within (arm,test) plus pooled BH over all "
                   "(arm,test)x-latent hypotheses per tier (25_sae "
                   "pooled_bh_fdr); global claims use q_pooled only",
            "row_unit": "genome x cell rows (per_genome_scores); sensitivity "
                        "tests restrict to species or dedup genomes",
            "status": "exploratory/boundary evidence; descriptive; no gate "
                      "overturn, no causal claim",
        },
    }


# --------------------------------------------------------------- self check

def self_check() -> int:
    rng = np.random.default_rng(7)
    d, D, n = 6, 5, 8
    W_enc = rng.normal(size=(d, D)).astype(np.float32)
    b_enc = rng.normal(size=D).astype(np.float32)
    W_dec = rng.normal(size=(D, d)).astype(np.float32)
    b_dec = rng.normal(size=d).astype(np.float32)
    X = rng.normal(size=(n, d)).astype(np.float32)
    w = rng.normal(size=d).astype(np.float32)
    chk = wd_identity_check(W_enc, b_enc, W_dec, b_dec, X, w, 0.13)
    assert chk["identity_max_abs_err"] < 1e-4, chk

    # rescue class map
    df = pd.DataFrame({"arm": ["a", "a", "b", "b"], "species": ["x", "x", "y", "y"],
                       "drug": ["d1", "d2", "d1", "d2"]})
    flips = {"a": {("x", "d1")}, "b": set()}
    cls = rescue_class_map(df, flips)
    assert list(cls.astype(int)) == [1, 0, 0, 0], cls

    # dedup / L18 mapping
    ids = ["A", "B", "C", "D"]
    seqs = {"A": "QQ", "B": "QQ", "C": "QR", "D": "RR"}
    kept = dedupe_first_wins(ids, seqs)
    assert kept == ["A", "C", "D"], kept
    mapping = allele_to_l18_rows(ids, kept, seqs)
    assert mapping == {"A": 0, "B": 0, "C": 1, "D": 2}, mapping
    try:
        allele_to_l18_rows(ids, ["A", "C"], seqs)
        raise AssertionError("must reject mismatched L18 id set")
    except ValueError:
        pass

    # contribution share
    tot, share, mean_pos = contribution_share(np.array([2.0, -1.0, 0.0, 2.0]))
    assert (tot, share, mean_pos) == (4.0, 0.5, 2.0), (tot, share, mean_pos)

    # functional-class parse (same table as rescue_lineage_catalog)
    cases = {
        "extended-spectrum class A beta-lactamase CTX-M-14": "ESBL",
        "inhibitor-resistant broad-spectrum class A beta-lactamase TEM-30": "IRT",
        "broad-spectrum class A beta-lactamase TEM-1": "broad_spectrum",
        "extended-spectrum class C beta-lactamase CMY-2": "AmpC_ESBL_like",
        "carbapenem-hydrolyzing class A beta-lactamase KPC-2": "carbapenemase",
        "": "unclassified",
        "class A beta-lactamase SHV-211": "other",
    }
    for name, want in cases.items():
        assert classify_functional(name) == want, name

    # pooled BH keeps one hypothesis pool across families
    sys.path.insert(0, str(REPO / "scripts"))
    import importlib as _il
    spec = _il.util.spec_from_file_location("amr_25_sae_sc",
                                            REPO / "scripts/25_sae.py")
    m25 = _il.util.module_from_spec(spec)
    spec.loader.exec_module(m25)
    q = m25.pooled_bh_fdr({"f1": np.array([0.001, 0.5]),
                           "f2": np.array([0.01, 0.9])})
    assert set(q) == {"f1", "f2"} and q["f1"][0] < q["f1"][1], q
    print("SELF-CHECK OK")
    return 0


# ------------------------------------------------------------------------ CLI

def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="sae_rescue_attribution.py",
                                 description=__doc__)
    ap.add_argument("--self-check", action="store_true",
                    help="run pure-logic checks on synthetic inputs only")
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--tiers", default=None,
                    help="comma-separated tier names to run (default all 8)")
    ap.add_argument("--skip-t1b", action="store_true")
    ap.add_argument("--skip-t2-32768", action="store_true",
                    help="skip the surrogate logreg on dict32768 (memory)")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()
    return run_analysis(args)


if __name__ == "__main__":
    raise SystemExit(main())
