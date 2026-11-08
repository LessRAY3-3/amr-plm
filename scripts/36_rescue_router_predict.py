#!/usr/bin/env python3
"""H3 deployable artifact: novelty-gated rescue router (method of record = A4.1).

Wraps ``scripts/fusion_08_zs_veto_routing.py`` (A4.1 zs-veto routing; canonical
of record per results/rf_canonical_v20261102/RECONCILE_REPORT.md §5: fail-closed
family rescue keep 7/10, CI-convention 10/10, random/time 0 regressions) into a
fit -> bundle -> predict pipeline for "new resistance gene early warning":

* ``fit`` trains the per-cell arms (presence / embedding / embedding+zs) and
  learns the routing parameters (primary gate threshold t with the A4-2 margin
  gate, A4.1 zs-veto + secondary D2 thresholds, A4-3 DEFAULT_NO_OOF fallback)
  EXCLUSIVELY on the train information set of a verified frozen split. The
  fusion_08 code path is delegated to (no reimplementation), then a
  self-contained bundle is serialised: pickled base classifiers per cell x model
  x arm x seed, per-cell DictVectorizer + vocabulary + train families, the zs
  score snapshot, routing params, and a manifest with per-file sha256.
* ``predict`` loads the bundle (fail-closed: every member is re-hashed against
  the manifest; the embedding cache must match the sha recorded at fit time),
  takes NEW genomes as an inventory-style call list (``--calls``) or a protein
  FASTA resolved against ``data/processed/allele_seqs.fa`` (``--fasta``), and
  emits per (genome, species, drug, model):
    - the routed risk score (3-seed mean-of-scores, A4.1 convention),
    - the routing decision trace (novelty features, per-seed gate threshold t,
      selected arm, per-seed arm scores, zs-veto flag, presence margin),
    - a confidence tier: IN_DISTRIBUTION (presence arm — no gate-detected gene
      novelty), NOVEL_DETECTED (routed to the embedding arm — the rescue
      regime), STRUCTURAL_GAP (cell status UNAVAILABLE_CLASS_COUNTS /
      ROUTE_FAILED / DEFAULT_NO_OOF: the minority-class structural holes the
      canonical table discloses; those scores are not trustworthy).
      Missing embeddings on an embedding-routed query force STRUCTURAL_GAP
      and risk_score=NaN; arm scores remain diagnostic only.
* ``--self-check`` exercises the pure logic (tier rule, FASTA resolution, zs
  stat lookups, calls parsing, a synthetic fit->learn round trip including the
  DEFAULT_NO_OOF structural gap) via subprocess — no repository artifact read.

Honest scope (frozen with the canonical readings; see
results/router_deployment/USAGE.md): on random/time the router's value is that
it does NOT drop (route-vs-presence Δ median +0.000, 0 significant
regressions); the rescue only exists in the gene-novelty (novel-family OOV)
domain. Time-distribution drift is not detected by this gate.

Usage (repo root):
  .venv/bin/python scripts/36_rescue_router_predict.py --self-check
  .venv/bin/python scripts/36_rescue_router_predict.py fit \
      --split early_warning --bundle-dir models/rescue_router_early_warning
  .venv/bin/python scripts/36_rescue_router_predict.py predict \
      --bundle-dir models/rescue_router_early_warning --calls new.csv \
      --species "Escherichia coli" --out-prefix out/preds

Heavy deps (sklearn/scipy via 16/20/fusion_08, xgboost via 16) load lazily;
``--self-check`` needs only numpy/pandas/sklearn (no xgboost, no repo data).
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import pickle
import platform
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import read_fasta, sha256_file  # noqa: E402

DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_EARLY_SPLITS_DIR = REPO / "data/processed/splits_early_warning"
DEFAULT_ERA_SPLITS_DIR = REPO / "data/processed/splits_era_matched"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_ZS_SCORES = REPO / "results/zs_rescue_v2/scores/allele_score_indep_esmc-600m.csv"
DEFAULT_ALLELE_DB = REPO / "data/processed/allele_seqs.fa"

ARMS = ("presence", "embedding", "embedding_zs")
MODEL_CHOICES = ("logreg", "rf", "xgb")
DEFAULT_SEEDS = (42, 43, 44)
CELL_SEP = "|"
SCHEMA_VERSION = 1
METHOD_OF_RECORD = "A4.1 zs-veto routing (scripts/fusion_08_zs_veto_routing.py)"
BLA_PREFIX = "bla"
FAMILY_JACCARD_MIN = 0.75  # below -> unknown family (novel by construction)
KNOWN_SYMBOL_SIM = 1.0     # only exact sequence equality reuses a known symbol

TIER_IN = "IN_DISTRIBUTION"
TIER_NOVEL = "NOVEL_DETECTED"
TIER_GAP = "STRUCTURAL_GAP"
GAP_STATUSES = ("UNAVAILABLE_CLASS_COUNTS", "ROUTE_FAILED", "DEFAULT_NO_OOF")
ROUTABLE_STATUSES = ("OK", "DEFAULT_NO_OOF")


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_DEPS: dict[str, object] = {}


def deps() -> dict[str, object]:
    """Lazy-load 16/20/rescue_decomposition/fusion_06/fusion_07/zs_07/fusion_08."""
    if not _DEPS:
        m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
        m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
        mrd = load_script("amr_rescue_decomp", REPO / "experiments/rescue_decomposition.py")
        f08 = load_script("amr_fusion08", REPO / "scripts/fusion_08_zs_veto_routing.py")
        f06 = f08._fusion06()
        f06.bind_key_to_family(mrd.key_to_family)
        zs07 = load_script("amr_zs07", REPO / "scripts/zs_07_rescue_family_eval.py")
        _DEPS.update(m16=m16, m20=m20, mrd=mrd, f08=f08, f06=f06, zs07=zs07)
    return _DEPS


# ---------------------------------------------------------------------------
# Pure-logic helpers (exercised by --self-check; no artifact reads)
# ---------------------------------------------------------------------------


def cell_key(species: str, drug: str) -> str:
    return f"{species}{CELL_SEP}{drug}"


def split_cell_key(key: str) -> tuple[str, str]:
    species, _, drug = key.partition(CELL_SEP)
    return species, drug


def carried_bla_alleles(records: dict[str, dict], genome: str) -> list[str]:
    """Sorted unique bla_protein gene symbols carried in one genome record."""
    out = []
    for key in records.get(genome, {}):
        kind, _, sym = key.partition(":")
        if kind == "bla_protein":
            out.append(sym)
    return sorted(set(out))


def genome_zs_stats(symbols: list[str], dllr_map: dict[str, float],
                    allele_fn, split_train_vocab: set[str]) -> list[float]:
    """[zs_max, zs_mean, n_alleles, n_oov] — fusion_08.build_zs_lookup semantics."""
    alleles = sorted({allele_fn(sym) for sym in symbols if allele_fn(sym)})
    scored = [dllr_map[a] for a in alleles if a in dllr_map]
    n_oov = sum(1 for sym in symbols if f"bla_protein:{sym}" not in split_train_vocab)
    return [
        float(max(scored)) if scored else 0.0,
        float(sum(scored) / len(scored)) if scored else 0.0,
        float(len(scored)),
        float(n_oov),
    ]


def genome_n_mut(symbols: list[str], n_mut_map: dict[str, float], allele_fn) -> float:
    """Mean n_mut over scored carried alleles; NaN when none scored (never zs)."""
    alleles = {allele_fn(sym) for sym in symbols}
    vals = [n_mut_map[a] for a in alleles if a and a in n_mut_map]
    if not vals:
        return float("nan")
    return float(np.mean(vals))


def confidence_tier(cell_status: str, arms: list[str], novelty: float) -> tuple[str, str]:
    """(tier, gap_reason) per the artifact rule in the module docstring.

    STRUCTURAL_GAP covers the fail-closed cell statuses (scores there are
    disclosure-only); for OK cells the routed arms decide between
    IN_DISTRIBUTION and NOVEL_DETECTED. Novelty > 0 that stayed under every
    seed's gate is still IN_DISTRIBUTION (the router looked and said presence).
    """
    if cell_status != "OK":
        return TIER_GAP, cell_status
    if any(str(a).startswith("embedding") for a in arms):
        return TIER_NOVEL, ""
    return TIER_IN, ""


def _jaccard5(a: str, b: str) -> float:
    if not a or not b:
        return 0.0
    ka = {a[i:i + 5] for i in range(len(a) - 4)} if len(a) >= 5 else set()
    kb = {b[i:i + 5] for i in range(len(b) - 4)} if len(b) >= 5 else set()
    if not ka or not kb:
        return float(a == b)
    inter = len(ka & kb)
    union = len(ka | kb)
    return inter / union if union else 0.0


def resolve_query_sequence(seq: str, db: dict[str, str], fam_of_symbol) -> dict:
    """Resolve one query protein against the allele DB (id space: allele_id).

    Only exact sequence equality reuses a known allele symbol. Otherwise the
    nearest DB sequence (deterministic: max Jaccard, ties -> smallest name)
    provides a FAMILY hint when sim >= FAMILY_JACCARD_MIN; below that the
    family stays unknown, which makes the family gate treat the genome as
    novel — the fail-closed direction for an early-warning router.
    """
    best_name, best_sim = "", 0.0
    for name in sorted(db):
        sim = _jaccard5(seq, db[name])
        if sim > best_sim:
            best_name, best_sim = name, sim
    exact = bool(best_name) and best_sim >= KNOWN_SYMBOL_SIM and seq == db.get(best_name)
    if exact:
        symbol = BLA_PREFIX + best_name
        return {"symbol": symbol, "sim": 1.0, "exact": True,
                "family": fam_of_symbol(symbol), "nearest": best_name}
    fam = ""
    if best_name and best_sim >= FAMILY_JACCARD_MIN:
        fam = fam_of_symbol(BLA_PREFIX + best_name)
    return {"symbol": "", "sim": best_sim, "exact": False,
            "family": fam, "nearest": best_name}


def _sha8(seq: str) -> str:
    return hashlib.sha256(seq.encode()).hexdigest()[:8]


def parse_calls_frame(df: pd.DataFrame, default_species: str = "") -> pd.DataFrame:
    """Normalise an inventory-style call frame to the canonical columns.

    Required: genome_id, gene_symbol. Optional: species, call_kind (inferred
    for bla* symbols; fail-closed otherwise), family, feature_eligible
    (default True).
    """
    out = df.copy()
    for col in ("genome_id", "gene_symbol"):
        if col not in out.columns:
            raise SystemExit(f"calls frame missing required column: {col}")
    out["genome_id"] = out["genome_id"].astype(str)
    out["gene_symbol"] = out["gene_symbol"].astype(str)
    if "species" not in out.columns:
        if not default_species:
            raise SystemExit("calls frame has no species column and --species not given")
        out["species"] = default_species
    out["species"] = out["species"].astype(str)
    out.loc[out["species"].isin(("nan", "None", "")), "species"] = default_species
    if "call_kind" not in out.columns:
        out["call_kind"] = out["gene_symbol"].map(
            lambda s: "bla_protein" if s.startswith(BLA_PREFIX) else "")
    out["call_kind"] = out["call_kind"].astype(str)
    bad = out[~out["call_kind"].isin(
        ["bla_protein", "chromosomal_point", "bla_promoter_point"])]
    if len(bad):
        raise SystemExit(
            "cannot infer call_kind for rows (need call_kind column or bla* "
            f"symbol): {bad[['genome_id', 'gene_symbol']].head(5).to_dict('records')}")
    if "feature_eligible" not in out.columns:
        out["feature_eligible"] = True
    out["feature_eligible"] = out["feature_eligible"].astype(str).str.lower().eq("true")
    if "family" not in out.columns:
        out["family"] = ""
    out["family"] = out["family"].astype(str)
    out.loc[out["family"].isin(("nan", "None")), "family"] = ""
    out["feature_key"] = out["call_kind"] + ":" + out["gene_symbol"]
    return out


def calls_to_records(frame: pd.DataFrame) -> dict[str, dict]:
    records: dict[str, dict] = {str(g): {} for g in frame.genome_id.unique()}
    for r in frame.itertuples():
        if not r.feature_eligible:
            continue
        records.setdefault(str(r.genome_id), {})[str(r.feature_key)] = 1.0
    return records


def merge_embedding_overlay(lookup: dict, base_prov: dict,
                            overlay: dict, overlay_prov: dict) -> dict:
    """Require explicit matching representation semantics; never infer legacy metadata."""
    required = {"model", "revision", "layer", "residue_pooling",
                "genome_pooling", "normalization"}
    base = base_prov.get("embedding_contract")
    extra = overlay_prov.get("embedding_contract")
    for contract in (base, extra):
        if not isinstance(contract, dict) or contract.get("schema_version") != 1:
            raise ValueError("overlay requires verified embedding_contract schema_version=1; "
                             "legacy caches remain usable without overlays")
        if any(not isinstance(contract.get(k), str) or
               contract[k].strip().lower() in ("", "unknown", "unverified") for k in required):
            raise ValueError("embedding_contract missing verified representation metadata")
    if base != extra or base_prov.get("dim") != overlay_prov.get("dim"):
        raise ValueError("overlay representation contract/dimension mismatch")
    dim = base_prov["dim"]
    for g, value in overlay.items():
        if np.asarray(value).shape != (dim,) or not np.isfinite(value).all():
            raise ValueError(f"invalid overlay vector for {g}")
        if g in lookup and not np.array_equal(lookup[g], value):
            raise ValueError(f"overlay would overwrite pinned genome {g}")
    return {**lookup, **overlay}


def read_fasta_calls(path: Path) -> dict[str, dict]:
    """Header-preserving FASTA reader: {seq_id: {genome_id, symbol, seq}}.

    Header = first token (genome id); a second token starting with 'bla' is
    taken as an explicit gene symbol (AMRFinder-style naming of the allele).
    """
    records: dict[str, dict] = {}
    name, chunks, header = None, [], ""

    def flush():
        if name is None:
            return
        if name in records:
            raise ValueError(f"duplicate FASTA id: {name}")
        tokens = header.split()
        genome = tokens[0] if tokens else name
        symbol = ""
        for tok in tokens[1:]:
            if tok.startswith(BLA_PREFIX):
                symbol = tok
                break
        records[name] = {"genome_id": genome, "symbol": symbol,
                         "seq": "".join(chunks).upper()}

    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            flush()
            header = line[1:].strip()
            toks = header.split()
            name = toks[0] if toks else ""
            chunks = []
        elif line.strip():
            if name is None:
                raise ValueError("sequence before FASTA header")
            chunks.append(line.strip())
    flush()
    return records


def fasta_to_calls(fasta: dict[str, dict], allele_db: dict[str, str],
                   fam_of_symbol, species: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """FASTA -> (calls frame, resolution trace). One record = one carried allele."""
    rows, trace = [], []
    for gid, rec in fasta.items():
        genome = rec["genome_id"]
        symbol = rec["symbol"]
        if symbol:
            fam = fam_of_symbol(symbol)
            rows.append({"genome_id": genome, "species": species,
                         "call_kind": "bla_protein", "gene_symbol": symbol,
                         "family": fam, "feature_eligible": True})
            trace.append({"genome_id": genome, "seq_id": gid, "source": "header",
                          "symbol": symbol, "sim": 1.0, "exact": True,
                          "nearest": symbol, "family": fam})
            continue
        res = resolve_query_sequence(rec["seq"], allele_db, fam_of_symbol)
        used = res["symbol"] or f"{BLA_PREFIX}NOVEL-{_sha8(rec['seq'])}"
        rows.append({"genome_id": genome, "species": species,
                     "call_kind": "bla_protein", "gene_symbol": used,
                     "family": res["family"], "feature_eligible": True})
        trace.append({"genome_id": genome, "seq_id": gid, "source": "resolved",
                      "symbol": used, "sim": round(res["sim"], 4),
                      "exact": res["exact"], "nearest": res["nearest"],
                      "family": res["family"]})
    return pd.DataFrame(rows), pd.DataFrame(trace)


# ---------------------------------------------------------------------------
# A4.1 delegation: learn routing params for one cell x model (fit side)
# ---------------------------------------------------------------------------


def fit_seed_models(m16, model: str, X, y, seeds) -> list:
    """One fitted classifier per seed (fusion_08 in-run refit convention)."""
    clfs = []
    for seed in seeds:
        clf = m16.get_model(model, seed)
        clf.fit(m16.fit_input(model, X), y)
        clfs.append(clf)
    return clfs


def proba(clf, X) -> np.ndarray:
    return clf.predict_proba(X)[:, 1].astype(np.float64)


PARAMS_JSONL = "routing_params.jsonl"


def json_scalar(v):
    """Native python scalar (numpy bool/int/float would break json.dumps)."""
    if isinstance(v, np.bool_):
        return bool(v)
    if isinstance(v, np.integer):
        return int(v)
    if isinstance(v, np.floating):
        return float(v)
    return v


def write_params_frame(frame: pd.DataFrame, bundle_dir: Path) -> Path:
    """Persist routing params as JSONL (floats round-trip bit-exactly).

    pandas' default CSV float parser is not correctly rounded: a threshold of
    1/7 written as ``0.14285714285714285`` reads back as ``0.1428571428571428``,
    one ULP low, which flips the strict ``novelty > t`` route comparison for
    every genome whose novelty equals ``t`` exactly. ``float_precision=
    "round_trip"`` fixes the reader, but the lossless container is the contract:
    a human-readable CSV mirror is still written next to it.
    """
    path = bundle_dir / PARAMS_JSONL
    with open(path, "w", encoding="utf-8") as fh:
        for rec in frame.to_dict("records"):
            clean = {k: json_scalar(v) for k, v in rec.items()}
            fh.write(json.dumps(clean, allow_nan=True, sort_keys=True) + "\n")
    frame.to_csv(bundle_dir / "routing_params.csv", index=False)
    return path


def read_params_frame(path: Path, columns: list[str] | None = None) -> pd.DataFrame:
    """Inverse of :func:`write_params_frame` (JSONL; CSV kept for humans)."""
    if path.suffix == ".csv":
        return pd.read_csv(path, dtype={"species": str, "drug": str},
                           float_precision="round_trip")
    with open(path, encoding="utf-8") as fh:
        rows = [json.loads(line) for line in fh if line.strip()]
    if not rows:
        frame = pd.DataFrame()
        for col in columns or []:
            frame[col] = pd.Series(dtype="object")
        return frame
    return pd.DataFrame(rows)


def learn_cell_params(d, model: str, y_tr, groups_tr, x_p_tr, x_e_tr, x_ez_tr,
                      tr_genomes, records, family_columns, n_mut_tr, seeds):
    """Per-seed A4.1 routing params for one cell x model.

    Mirrors fusion_08.cell_rows lines for the learning phase (OOF base scores,
    fold-train-vocab novelty, A4-2 margin gate, A4.1 zs veto + secondary grid,
    A4-3 n_splits=2 retry and DEFAULT_NO_OOF fallback) — all through the
    fusion_08 module itself. Returns (status, route_error, per_seed_rows).
    """
    f08, f06, m16 = d["f08"], d["f06"], d["m16"]

    def _auroc(y, s):
        return m16.metric_fn("auroc", y, s)

    n_splits = f08.oof_fold_count(groups_tr, y_tr)
    used = int(n_splits)
    try:
        try:
            oof_p = f08.oof_base_scores(m16, model, x_p_tr, y_tr, groups_tr, seeds, n_splits)
            oof_e = f08.oof_base_scores(m16, model, x_e_tr, y_tr, groups_tr, seeds, n_splits)
            oof_ez = f08.oof_base_scores(m16, model, x_ez_tr, y_tr, groups_tr, seeds, n_splits)
            nov_oof = f08.oof_novelty_scores(
                y_tr, groups_tr, tr_genomes, records, family_columns,
                d["mrd"], n_splits)
        except (f08.RouteOOFError, f06.RouteOOFError) as exc:
            msg = str(exc)
            if ("single-class OOF fold train" in msg and len(set(y_tr)) == 2
                    and n_splits > 2):
                used = 2
                oof_p = f08.oof_base_scores(m16, model, x_p_tr, y_tr, groups_tr, seeds, 2)
                oof_e = f08.oof_base_scores(m16, model, x_e_tr, y_tr, groups_tr, seeds, 2)
                oof_ez = f08.oof_base_scores(m16, model, x_ez_tr, y_tr, groups_tr, seeds, 2)
                nov_oof = f08.oof_novelty_scores(
                    y_tr, groups_tr, tr_genomes, records, family_columns,
                    d["mrd"], 2)
            else:
                return "DEFAULT_NO_OOF", msg, _default_rows(seeds, f08)
        rows = []
        for seed in seeds:
            t, stats = f08.learn_threshold_with_margin(
                y_tr, oof_p[seed], oof_e[seed], nov_oof, _auroc, f08.MARGIN_OOF_LEAD)
            sec = f08.learn_secondary(oof_p[seed], oof_e[seed], oof_ez[seed],
                                      y_tr, nov_oof, t, n_mut_tr, _auroc)
            row = {"seed": int(seed), "status": "OK", "n_oof_splits": used,
                   "t": float(t)}
            for k in ("t_source", "margin_action", "oof_lead_e_minus_p",
                      "oof_auroc_presence", "oof_auroc_embedding",
                      "oof_auroc_best"):
                row[k] = stats.get(k)
            for k in ("thr_mut", "thr_pm", "thr_delta", "canon_delta_oof",
                      "secondary_source", "zs_vetoed", "n_zs_oof",
                      "oof_auroc_embedding_zs", "oof_lead_zs_minus_e",
                      "oof_auroc_route"):
                row[k] = sec.get(k)
            rows.append(row)
        return "OK", "", rows
    except f08.RouteOOFError as exc:
        return "ROUTE_FAILED", str(exc), []


def _default_rows(seeds, f08) -> list[dict]:
    """A4-3 structural fallback rows (t=0 + D2 defaults, no-zs)."""
    return [{"seed": int(s), "status": "DEFAULT_NO_OOF", "n_oof_splits": 0,
             "t": 0.0, "t_source": "default_zero_no_oof",
             "thr_mut": f08.THR_MUT_DEFAULT, "thr_pm": f08.THR_PM_DEFAULT,
             "thr_delta": f08.THR_DELTA_DEFAULT,
             "canon_delta_oof": float("nan"),
             "secondary_source": "d2_default_no_oof", "zs_vetoed": True,
             "n_zs_oof": 0} for s in seeds]


# ---------------------------------------------------------------------------
# Bundle fit
# ---------------------------------------------------------------------------


def write_manifest(bundle_dir: Path) -> dict:
    members = {}
    for p in sorted(bundle_dir.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(bundle_dir).as_posix()
        if rel in ("manifest.json", "manifest.json.sha256"):
            continue
        members[rel] = sha256_file(p)
    (bundle_dir / "manifest.json").write_text(
        json.dumps({"schema_version": SCHEMA_VERSION, "files": members},
                   indent=2, sort_keys=True) + "\n")
    digest = sha256_file(bundle_dir / "manifest.json")
    (bundle_dir / "manifest.json.sha256").write_text(f"{digest}  manifest.json\n")
    return members


def verify_manifest(bundle_dir: Path, manifest: dict) -> None:
    bad = []
    for rel, want in manifest["files"].items():
        p = bundle_dir / rel
        if not p.is_file():
            bad.append(f"missing {rel}")
        elif sha256_file(p) != want:
            bad.append(f"sha mismatch {rel}")
    listed = set(manifest["files"]) | {"manifest.json", "manifest.json.sha256"}
    extra = [p.relative_to(bundle_dir).as_posix() for p in bundle_dir.rglob("*")
             if p.is_file() and p.relative_to(bundle_dir).as_posix() not in listed]
    if bad or extra:
        raise SystemExit(f"bundle integrity FAILED: {bad[:5]} {extra[:5]}")


def split_dir_for(split: str, splits_dir: Path) -> Path:
    """Resolve the per-split directory the way fusion_08.main does."""
    if split == "early_warning":
        return DEFAULT_EARLY_SPLITS_DIR if splits_dir == DEFAULT_SPLITS_DIR else splits_dir
    if split == "family_era_matched":
        return DEFAULT_ERA_SPLITS_DIR if splits_dir == DEFAULT_SPLITS_DIR else splits_dir
    return splits_dir


def train_emb_mean_direction(x_e_tr, f06) -> np.ndarray:
    """Mean of L2-normalised train embeddings (canonical emb_cos_dist_mean ref).

    Mirrors fusion_06.emb_cosine_block: capped (EMB_NN_CAP stride) train rows,
    row-normalised, averaged; the router only ever uses its direction. Stored
    per cell so the predict-side diagnostic equals the canonical one.
    """
    ref = np.asarray(f06.cap_rows(np.asarray(x_e_tr, dtype=np.float64)),
                    dtype=np.float64)
    if len(ref) == 0:
        return np.zeros(np.asarray(x_e_tr).shape[1], dtype=np.float64)
    nrm = np.linalg.norm(ref, axis=1, keepdims=True)
    nrm[nrm == 0] = 1.0
    return (ref / nrm).mean(axis=0)


def fit_bundle(labels_path: Path, split: str, splits_dir: Path,
               inventory_path: Path, features_path: Path, zs_scores_path: Path,
               bundle_dir: Path, models=MODEL_CHOICES,
               seeds=DEFAULT_SEEDS) -> dict:
    """Train every cell of one verified frozen split; serialise the bundle.

    Fail-closed inputs: labels sha against the frozen split (verified_split),
    embedding-cache labels_sha256, zs score sidecar sha (inside
    fusion_08.build_zs_lookup). Routing params come from the fusion_08 module
    itself (method of record). Test-side data is never consulted here.
    """
    d = deps()
    m16, m20, mrd, f08 = d["m16"], d["m20"], d["mrd"], d["f08"]
    t0 = time.time()
    seeds = tuple(int(s) for s in seeds)
    if seeds != DEFAULT_SEEDS:
        raise SystemExit(f"seeds must stay {DEFAULT_SEEDS} (A4.1 of-record contract)")
    models = tuple(models)
    if set(models) - set(MODEL_CHOICES):
        raise SystemExit("unknown model")
    splits_dir = Path(splits_dir)
    split_npz = split_dir_for(split, splits_dir) / (split + ".npz")
    labels, _ = m16.split_module().load_labels(labels_path)
    label_sha = sha256_file(labels_path)
    sp, _contract = m16.verified_split(split_npz, labels, label_sha)
    sp = dict(sp)
    lookup, feat_prov = m20.load_feature_lookup(features_path)
    if feat_prov.get("labels_sha256") != label_sha:
        raise SystemExit("stale feature cache labels_sha256")
    inventory = pd.read_csv(inventory_path, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    family_columns: dict[str, str] = {}
    for r in inventory.to_dict("records"):
        if str(r.get("feature_eligible", "")).lower() != "true":
            continue
        fam = str(r.get("family", "")).strip()
        if fam:
            family_columns[r["call_kind"] + ":" + r["gene_symbol"]] = fam
    zs_lookup = f08.build_zs_lookup(zs_scores_path, labels, sp, inventory, records)
    n_mut_lookup = f08.build_n_mut_lookup(zs_scores_path, labels, sp, inventory)
    split_train_vocab: set[str] = set()
    for g in set(labels.iloc[sp["train_idx"]].genome_id):
        split_train_vocab |= set(records.get(g, {}))

    from scipy import sparse
    from sklearn.feature_extraction import DictVectorizer

    bundle_dir = Path(bundle_dir)
    bundle_dir.mkdir(parents=True, exist_ok=True)
    zs_snap = bundle_dir / "zs_score_snapshot.csv"
    zs_snap.write_bytes(Path(zs_scores_path).read_bytes())
    if sha256_file(zs_snap) != sha256_file(zs_scores_path):
        raise SystemExit("zs snapshot copy differs from source")

    cells_meta: dict[str, dict] = {}
    param_rows: list[dict] = []
    tr_all, te_all = sp["train_idx"], sp["test_idx"]
    for species in sorted(labels.species.unique()):
        for drug in sorted(labels.drug.unique()):
            sel = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
            tr = tr_all[np.isin(tr_all, sel)]
            te = te_all[np.isin(te_all, sel)]
            y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
            key = cell_key(species, drug)
            meta = {"species": species, "drug": drug,
                    "n_train": int(len(tr)), "n_test": int(len(te)),
                    "n_train_R": int(y_tr.sum()) if len(tr) else 0}
            if len(tr) == 0 or len(te) == 0 or len(set(y_tr)) < 2:
                meta["status"] = "UNAVAILABLE_CLASS_COUNTS"
                cells_meta[key] = meta
                continue
            tr_genomes = labels.iloc[tr].genome_id.tolist()
            vectorizer = DictVectorizer(sparse=True)
            x_p_tr = vectorizer.fit_transform([records.get(g, {}) for g in tr_genomes])
            if x_p_tr.shape[1] == 0:
                raise ValueError(f"no presence training features in cell {key}")
            x_e_tr, miss_tr = m20.feature_matrix(lookup, tr_genomes)
            z_tr = np.array([zs_lookup.get(g, [0.0] * 4) for g in tr_genomes],
                            dtype=np.float64)
            x_ez_tr = sparse.hstack([sparse.csr_matrix(x_e_tr),
                                     sparse.csr_matrix(z_tr)], format="csr")
            groups_tr = sp["group_ids"][tr]
            n_mut_tr = np.array([n_mut_lookup.get(g, float("nan"))
                                 for g in tr_genomes], dtype=float)
            vocab = set(vectorizer.vocabulary_)
            train_families = {mrd.key_to_family(k, family_columns) for k in vocab}
            meta.update({"vocab_size": int(len(vocab)),
                         "n_train_families": int(len(train_families)),
                         "n_missing_embedding_train": int(miss_tr)})
            cell_dir = bundle_dir / "cells" / key
            (cell_dir / "models").mkdir(parents=True, exist_ok=True)
            with open(cell_dir / "vectorizer.pkl", "wb") as fh:
                pickle.dump(vectorizer, fh, protocol=4)
            np.savez_compressed(
                cell_dir / "vocab.npz",
                vocab=np.array(sorted(vocab), dtype=str),
                families=np.array(sorted(train_families), dtype=str),
                emb_mean=train_emb_mean_direction(x_e_tr, d["f06"]))
            statuses = {}
            for model in models:
                for arm, X in (("presence", x_p_tr), ("embedding", x_e_tr),
                               ("embedding_zs", x_ez_tr)):
                    for seed, clf in zip(seeds, fit_seed_models(m16, model, X, y_tr, seeds)):
                        with open(cell_dir / "models" /
                                  f"{model}_{arm}_{seed}.pkl", "wb") as fh:
                            pickle.dump(clf, fh, protocol=4)
                status, err, rows = learn_cell_params(
                    d, model, y_tr, groups_tr, x_p_tr, x_e_tr, x_ez_tr,
                    tr_genomes, records, family_columns, n_mut_tr, seeds)
                statuses[model] = status
                for row in rows:
                    param_rows.append({"split": split, "species": species,
                                       "drug": drug, "model": model,
                                       "route_error": err, **row})
            meta["model_status"] = statuses
            cells_meta[key] = meta

    meta = {
        "schema_version": SCHEMA_VERSION,
        "method_of_record": METHOD_OF_RECORD,
        "logreg_solver": m16.logreg_solver(),
        "split": split,
        "split_npz": str(split_npz),
        "split_npz_sha256": sha256_file(split_npz),
        "split_json_sha256": sha256_file(split_npz.with_suffix(".json")),
        "labels": str(labels_path),
        "labels_sha256": label_sha,
        "inventory": str(inventory_path),
        "inventory_sha256": sha256_file(inventory_path),
        "features": str(features_path),
        "features_sha256": sha256_file(features_path),
        "features_cache_labels_sha256": feat_prov.get("labels_sha256", ""),
        "features_dim": int(feat_prov.get("dim", 0)),
        "embedding_contract": feat_prov.get("embedding_contract"),
        "zs_scores": str(zs_scores_path),
        "zs_scores_sha256": sha256_file(zs_scores_path),
        "family_columns": family_columns,
        "split_train_vocab": sorted(split_train_vocab),
        "models": list(models),
        "seeds": list(seeds),
        "margin_oof_lead": f08.MARGIN_OOF_LEAD,
        "d2_defaults": {"thr_mut": f08.THR_MUT_DEFAULT,
                        "thr_pm": f08.THR_PM_DEFAULT,
                        "thr_delta": f08.THR_DELTA_DEFAULT},
        "zs_veto_rule": "AUROC(oof_ez) > AUROC(oof_e) or veto zs cell-wide",
        "gate_scalar": f08.GATE_SCALAR,
        "params_columns": list(pd.DataFrame(param_rows).columns),
        "params_format": PARAMS_JSONL,
        "cells": cells_meta,
        "host": platform.node(),
        "python": platform.python_version(),
        "script": str(Path(__file__).resolve()),
        "script_sha256": sha256_file(Path(__file__).resolve()),
        "fusion08_sha256": sha256_file(REPO / "scripts/fusion_08_zs_veto_routing.py"),
        "fit_at": datetime.now(timezone.utc).isoformat(),
        "elapsed_s": round(time.time() - t0, 1),
    }
    write_params_frame(pd.DataFrame(param_rows), bundle_dir)
    with open(bundle_dir / "bundle_meta.json", "w") as fh:
        json.dump(meta, fh, indent=2, default=str)
    write_manifest(bundle_dir)
    meta["manifest_sha256"] = sha256_file(bundle_dir / "manifest.json")
    with open(bundle_dir / "bundle_meta.json", "w") as fh:
        json.dump(meta, fh, indent=2, default=str)
    write_manifest(bundle_dir)
    n_ok = sum(1 for m in cells_meta.values() if m.get("status") != "UNAVAILABLE_CLASS_COUNTS")
    print(f"[router-fit] {len(cells_meta)} cells ({n_ok} trained) x "
          f"{len(models)} models -> {bundle_dir}; elapsed {meta['elapsed_s']}s",
          flush=True)
    return meta


# ---------------------------------------------------------------------------
# Bundle predict
# ---------------------------------------------------------------------------


class RouterBundle:
    """Integrity-verified bundle with a python predict API (see docstring)."""

    def __init__(self, bundle_dir: Path, features_path: Path | None = None,
                 extra_embeddings: Path | None = None):
        self.d = deps()
        self.dir = Path(bundle_dir)
        side = (self.dir / "manifest.json.sha256").read_text().split()[0]
        if sha256_file(self.dir / "manifest.json") != side:
            raise SystemExit("bundle manifest sidecar mismatch")
        manifest = json.loads((self.dir / "manifest.json").read_text())
        verify_manifest(self.dir, manifest)
        self.meta = json.loads((self.dir / "bundle_meta.json").read_text())
        fit_solver = str(self.meta.get("logreg_solver", "lbfgs"))
        if fit_solver != self.d["m16"].logreg_solver():
            raise SystemExit(
                f"bundle was fit with logreg solver {fit_solver!r} but this "
                f"process runs {self.d['m16'].logreg_solver()!r} "
                f"({self.d['m16'].LOGREG_SOLVER_ENV}); refuse to mix solvers")
        feats = Path(features_path) if features_path else Path(self.meta["features"])
        if sha256_file(feats) != self.meta["features_sha256"]:
            raise SystemExit(
                f"embedding cache sha mismatch for {feats} (bundle pins "
                f"{self.meta['features_sha256'][:16]}…); fail-closed")
        lookup, prov = self.d["m20"].load_feature_lookup(feats)
        if prov.get("labels_sha256") != self.meta["features_cache_labels_sha256"]:
            raise SystemExit("embedding cache labels_sha256 drifted from bundle")
        if extra_embeddings is not None:
            ov, ov_prov = self.d["m20"].load_feature_lookup(Path(extra_embeddings))
            pinned_contract = self.meta.get("embedding_contract")
            if pinned_contract != prov.get("embedding_contract"):
                raise ValueError("bundle embedding contract differs from pinned cache")
            lookup = merge_embedding_overlay(lookup, prov, ov, ov_prov)
        self.overlay_sha256 = (sha256_file(Path(extra_embeddings))
                               if extra_embeddings is not None else None)
        self.lookup = lookup
        scores = pd.read_csv(self.dir / "zs_score_snapshot.csv", dtype={"allele": str},
                             float_precision="round_trip")
        self.dllr_map = dict(zip(scores.allele.astype(str), scores.dllr.astype(float)))
        self.n_mut_map = self.d["f08"].genome_n_mut_map(scores)
        params_path = self.dir / PARAMS_JSONL
        if not params_path.exists():
            params_path = self.dir / "routing_params.csv"
        self.params = read_params_frame(params_path,
                                        columns=self.meta.get("params_columns"))
        self.cells = self.meta["cells"]
        self.split_vocab = set(self.meta["split_train_vocab"])
        self.family_columns = dict(self.meta.get("family_columns", {}))
        self._cell_cache: dict[str, dict] = {}
        self._clf_cache: dict[tuple, object] = {}

    def _cell(self, key: str) -> dict:
        if key not in self._cell_cache:
            cd = self.dir / "cells" / key
            with open(cd / "vectorizer.pkl", "rb") as fh:
                vectorizer = pickle.load(fh)
            with np.load(cd / "vocab.npz", allow_pickle=False) as z:
                try:
                    vocab = {str(x) for x in z["vocab"]}
                    families = {str(x) for x in z["families"]}
                except ValueError as exc:
                    # object-dtype vocab from a pre-2026-11-08 bundle: fail closed
                    # with the regeneration hint instead of loading pickled data.
                    raise SystemExit(
                        f"{cd / 'vocab.npz'} predates the str-dtype vocab writer; "
                        "regenerate the bundle with the current script (allow_pickle stays off)"
                    ) from exc
                self._cell_cache[key] = {
                    "vectorizer": vectorizer,
                    "vocab": vocab,
                    "families": families,
                    "emb_mean": z["emb_mean"].astype(np.float64)}
        return self._cell_cache[key]

    def _clf(self, key: str, model: str, arm: str, seed: int):
        ck = (key, model, arm, int(seed))
        if ck not in self._clf_cache:
            with open(self.dir / "cells" / key / "models" /
                      f"{model}_{arm}_{seed}.pkl", "rb") as fh:
                self._clf_cache[ck] = pickle.load(fh)
        return self._clf_cache[ck]

    def novelty(self, genome: str, key: str, records: dict) -> dict:
        cell = self._cell(key)
        return self.d["f06"].novelty_features_for_genome(
            set(records.get(genome, {})), cell["vocab"], self.family_columns,
            cell["families"])

    def predict(self, calls: pd.DataFrame, models=None, species: str = "",
                strict_embeddings=False,
                genome_manifest: pd.DataFrame | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
        """Route every (genome, cell-of-its-species, model).

        Returns (summary_rows, per_seed_trace_rows); see module docstring.
        """
        f08, zs07 = self.d["f08"], self.d["zs07"]
        frame = parse_calls_frame(calls, default_species=species or "")
        for r in frame.itertuples():
            if r.family:
                self.family_columns.setdefault(r.feature_key, r.family)
        records = calls_to_records(frame)
        models = tuple(models) if models else tuple(self.meta["models"])
        if not models or len(set(models)) != len(models) or set(models) - set(self.meta["models"]):
            raise ValueError("requested models must be distinct fitted bundle models")
        identity = frame[["genome_id", "species"]].copy()
        if genome_manifest is not None:
            if not {"genome_id", "species"} <= set(genome_manifest):
                raise ValueError("genome manifest requires genome_id and species")
            manifest = genome_manifest[["genome_id", "species"]].fillna("").astype(str)
            if manifest.genome_id.duplicated().any():
                raise ValueError("duplicate genome_id in genome manifest")
            if set(frame.genome_id) - set(manifest.genome_id):
                raise ValueError("calls contain genomes absent from explicit manifest")
            identity = pd.concat([identity, manifest], ignore_index=True)
            for g in manifest.genome_id:
                records.setdefault(g, {})
        if identity.genome_id.isin(("", "nan", "None")).any():
            raise ValueError("missing genome identity")
        if identity.groupby("genome_id").species.nunique().gt(1).any():
            raise ValueError("inconsistent species for genome_id")
        genomes = sorted(records)
        if not genomes:
            raise SystemExit("no input genomes to predict")
        species_of = identity.drop_duplicates("genome_id").set_index("genome_id").species.to_dict()
        summary_rows, trace_rows = [], []

        def reject(g, drug, model, reason):
            summary_rows.append({"genome_id": g, "species": species_of[g], "drug": drug,
                                 "model": model, "cell_status": reason,
                                 "risk_score": float("nan"), "confidence_tier": TIER_GAP,
                                 "gap_reason": reason, "embedding_missing": g not in self.lookup})

        known_species = {split_cell_key(k)[0] for k in self.cells}
        for g in genomes:
            if species_of[g] not in known_species:
                for model in models:
                    reject(g, "", model, "UNKNOWN_SPECIES")
        for key in sorted(self.cells):
            sp_name, drug = split_cell_key(key)
            gids = [g for g in genomes if species_of[g] == sp_name]
            for g in gids:
                if not records[g]:
                    for model in models:
                        reject(g, drug, model, "NO_ELIGIBLE_FEATURES")
            gids = [g for g in gids if records[g]]
            if not gids:
                continue
            cell_meta = self.cells[key]
            if cell_meta.get("status") == "UNAVAILABLE_CLASS_COUNTS":
                for g in gids:
                    for model in models:
                        summary_rows.append({
                            "genome_id": g, "species": sp_name, "drug": drug,
                            "model": model, "cell_status": "UNAVAILABLE_CLASS_COUNTS",
                            "risk_score": float("nan"),
                            "confidence_tier": TIER_GAP,
                            "gap_reason": "UNAVAILABLE_CLASS_COUNTS",
                            "novel_family_frac": float("nan"),
                            "embedding_missing": g not in self.lookup})
                continue
            c = self._cell(key)
            feats = {g: self.novelty(g, key, records) for g in gids}
            gate = self.d["f06"].GATE_SCALAR
            nov = np.array([float(feats[g][gate]) for g in gids], dtype=float)
            X_p = c["vectorizer"].transform([records.get(g, {}) for g in gids])
            # float32 through m20.feature_matrix, identical to the canonical
            # cell_rows construction (zero-fill for unseen genomes).
            emb, _n_miss = self.d["m20"].feature_matrix(self.lookup, gids)
            miss = np.array([g not in self.lookup for g in gids])
            z = np.array([genome_zs_stats(carried_bla_alleles(records, g),
                                          self.dllr_map, zs07.allele_id,
                                          self.split_vocab) for g in gids])
            n_mut = np.array([genome_n_mut(carried_bla_alleles(records, g),
                                           self.n_mut_map, zs07.allele_id)
                              for g in gids])
            from scipy import sparse
            X_ez = sparse.hstack([sparse.csr_matrix(emb),
                                  sparse.csr_matrix(z)], format="csr")
            emb64 = np.asarray(emb, dtype=np.float64)
            e_norm = np.linalg.norm(emb64, axis=1)
            ok_rows = e_norm > 0
            mn = float(np.linalg.norm(c["emb_mean"]))
            cos_mean = np.ones(len(gids))
            if mn > 0 and ok_rows.any():
                cos_mean[ok_rows] = 1.0 - (emb64[ok_rows] /
                                           e_norm[ok_rows, None]) @ (c["emb_mean"] / mn)
            for model in models:
                cell_status = cell_meta.get("model_status", {}).get(model, "NOT_FITTED")
                prow = self.params[(self.params.species == sp_name)
                                   & (self.params.drug == drug)
                                   & (self.params.model == model)]
                if prow.empty or cell_status not in ROUTABLE_STATUSES:
                    if cell_status in GAP_STATUSES or cell_status == "NOT_FITTED":
                        st = cell_status
                    else:
                        st = "ROUTE_FAILED"
                    for i, g in enumerate(gids):
                        summary_rows.append({
                            "genome_id": g, "species": sp_name, "drug": drug,
                            "model": model, "cell_status": st,
                            "risk_score": float("nan"),
                            "confidence_tier": TIER_GAP, "gap_reason": st,
                            "novel_family_frac": float(nov[i]),
                            "emb_cos_dist_mean": float(cos_mean[i]),
                            "embedding_missing": bool(miss[i])})
                    continue
                arm_scores: dict[tuple[int, str], np.ndarray] = {}
                for row in prow.itertuples():
                    if str(getattr(row, "status", "OK")) not in ROUTABLE_STATUSES:
                        continue
                    seed = int(row.seed)
                    for arm, X in (("presence", X_p), ("embedding", emb),
                                   ("embedding_zs", X_ez)):
                        if arm == "embedding":
                            got = proba(self._clf(key, model, arm, seed), emb)
                        else:
                            got = proba(self._clf(key, model, arm, seed), X)
                        arm_scores[(seed, arm)] = got
                for i, g in enumerate(gids):
                    arms, routed, ps, es, zs_ = [], [], [], [], []
                    per_seed = {}
                    for row in prow.itertuples():
                        seed = int(row.seed)
                        if str(getattr(row, "status", "OK")) not in ROUTABLE_STATUSES:
                            continue
                        t = float(row.t)
                        p_p = arm_scores[(seed, "presence")][i]
                        p_e = arm_scores[(seed, "embedding")][i]
                        p_ez = arm_scores[(seed, "embedding_zs")][i]
                        pm = abs(p_p - 0.5)
                        zrv = getattr(row, "zs_vetoed", np.nan)
                        zs_ok = (not bool(zrv)) if pd.notna(zrv) else False
                        use = f08.secondary_use_zs(
                            np.array([n_mut[i]]), np.array([pm]),
                            float(getattr(row, "canon_delta_oof", np.nan)),
                            float(getattr(row, "thr_mut",
                                          self.meta["d2_defaults"]["thr_mut"])),
                            float(getattr(row, "thr_pm",
                                          self.meta["d2_defaults"]["thr_pm"])),
                            float(getattr(row, "thr_delta",
                                          self.meta["d2_defaults"]["thr_delta"])),
                            zs_ok=zs_ok)
                        routed_arr = f08.route_three_way(
                            np.array([p_p]), np.array([p_ez]), np.array([p_e]),
                            np.array([nov[i]]), t, use.astype(bool))
                        arm = ("presence" if nov[i] <= t else
                               ("embedding_zs" if bool(use[0]) else "embedding"))
                        arms.append(arm)
                        routed.append(float(routed_arr[0]))
                        ps.append(float(p_p))
                        es.append(float(p_e))
                        zs_.append(float(p_ez))
                        per_seed[seed] = {
                            "t": t, "arm": arm, "presence": float(p_p),
                            "embedding": float(p_e), "embedding_zs": float(p_ez),
                            "use_zs": bool(use[0]), "zs_vetoed": not zs_ok,
                            "presence_margin": float(pm),
                            "secondary_source": str(getattr(row, "secondary_source", "")),
                            "status": str(getattr(row, "status", "OK"))}
                    tier, gap = confidence_tier(cell_status, arms, float(nov[i]))
                    embed_routed = sum(1 for a in arms if a.startswith("embedding"))
                    if miss[i] and embed_routed:
                        tier = TIER_GAP
                        gap = (gap + ";EMBEDDING_MISSING") if gap \
                            else "EMBEDDING_MISSING"
                        if strict_embeddings:
                            raise SystemExit(
                                f"{g}: routed to the embedding arm with a "
                                "zero-filled embedding (--strict-embeddings)")
                    summary_rows.append({
                        "genome_id": g, "species": sp_name, "drug": drug,
                        "model": model, "cell_status": cell_status,
                        "risk_score": (float(np.mean(routed)) if routed and
                                       not (miss[i] and embed_routed) else float("nan")),
                        "diagnostic_risk_score": float(np.mean(routed)) if routed else float("nan"),
                        "presence_score": float(np.mean(ps)) if ps else float("nan"),
                        "embedding_score": float(np.mean(es)) if es else float("nan"),
                        "embedding_zs_score": float(np.mean(zs_)) if zs_ else float("nan"),
                        "arms_per_seed": "|".join(
                            f"{s}:{per_seed[s]['arm']}" for s in sorted(per_seed)),
                        "novel_family_frac": float(nov[i]),
                        "n_oov": float(feats[g]["n_oov"]),
                        "frac_oov": float(feats[g]["frac_oov"]),
                        "mean_n_mut": float(n_mut[i]) if np.isfinite(n_mut[i]) else float("nan"),
                        "zs_vetoed_any": any(per_seed[s]["zs_vetoed"] for s in per_seed),
                        "n_embed_routed": int(embed_routed),
                        "emb_cos_dist_mean": float(cos_mean[i]),
                        "confidence_tier": tier, "gap_reason": gap,
                        "embedding_missing": bool(miss[i])})
                    for s in sorted(per_seed):
                        info = per_seed[s]
                        trace_rows.append({
                            "genome_id": g, "species": sp_name, "drug": drug,
                            "model": model, "seed": s,
                            "novelty": float(nov[i]), "t": info["t"],
                            "arm": info["arm"],
                            "presence_score": info["presence"],
                            "embedding_score": info["embedding"],
                            "embedding_zs_score": info["embedding_zs"],
                            "use_zs": info["use_zs"], "zs_vetoed": info["zs_vetoed"],
                            "presence_margin": info["presence_margin"],
                            "secondary_source": info["secondary_source"],
                            "status": info["status"]})
        summary = pd.DataFrame(summary_rows)
        expected = {(g, species_of[g], drug, model)
                    for g in genomes
                    for drug in ([split_cell_key(k)[1] for k in self.cells
                                  if split_cell_key(k)[0] == species_of[g]]
                                 if species_of[g] in known_species else [""])
                    for model in models}
        key_cols = ["genome_id", "species", "drug", "model"]
        actual = set(summary[key_cols].itertuples(index=False, name=None))
        if actual != expected or summary.duplicated(key_cols).any():
            raise RuntimeError("prediction coverage reconciliation failed")
        summary["prediction_usable"] = (summary.confidence_tier.ne(TIER_GAP)
                                         & np.isfinite(summary.risk_score))
        return summary, pd.DataFrame(trace_rows)


# ---------------------------------------------------------------------------
# Self-check (synthetic only; no repository artifact is read)
# ---------------------------------------------------------------------------


def boundary_self_check():
    """Exercise actual prediction branches, including mixed eligible/rejected batches."""
    from types import SimpleNamespace
    import tempfile

    contract = {"schema_version": 1, "model": "synthetic", "revision": "sha:test",
                "layer": "last", "residue_pooling": "mean", "genome_pooling": "mean_unique",
                "normalization": "none"}
    prov = {"embedding_contract": contract, "dim": 2}
    base = {"g": np.ones(2)}
    assert len(merge_embedding_overlay(base, prov, {"g": np.ones(2), "n": np.zeros(2)}, prov)) == 2
    for overlay, meta in (({"g": np.zeros(2)}, prov), ({"n": np.array([np.nan, 0])}, prov),
                          ({"n": np.zeros(2)}, {}),
                          ({"n": np.zeros(2)}, {**prov, "embedding_contract": {**contract, "layer": "1"}})):
        try:
            merge_embedding_overlay(base, prov, overlay, meta)
            raise AssertionError("invalid overlay accepted")
        except ValueError:
            pass
    d = deps()
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "invalid.npz"
        np.savez(p, genome_ids=np.array(["g"]), features=np.array([[np.inf, 0.]]))
        try:
            d["m20"].load_feature_lookup(p)
            raise AssertionError("non-finite cache accepted")
        except ValueError:
            pass
    b = RouterBundle.__new__(RouterBundle)
    b.d = d
    b.meta = {"models": ["logreg"], "d2_defaults": {"thr_mut": .85, "thr_pm": .35, "thr_delta": 0.}}
    b.lookup = {"reference": np.ones(2, dtype=np.float32)}
    b.dllr_map, b.n_mut_map, b.family_columns, b.split_vocab = {}, {}, {}, set()
    key = cell_key("E", "drug")
    b.cells = {key: {"status": "OK", "model_status": {"logreg": "OK"}}}
    b.params = pd.DataFrame([{"species": "E", "drug": "drug", "model": "logreg",
                             "status": "OK", "seed": seed, "t": 0., "zs_vetoed": True}
                            for seed in DEFAULT_SEEDS])
    b._cell = lambda key: {"vectorizer": SimpleNamespace(transform=lambda rows: np.ones((len(rows), 1))),
                           "emb_mean": np.ones(2)}
    b.novelty = lambda *args: {"novel_family_frac": 1., "n_oov": 1., "frac_oov": 1.}
    b._clf = lambda *args: SimpleNamespace(predict_proba=lambda x: np.tile([.2, .8], (x.shape[0], 1)))
    calls = pd.DataFrame({"genome_id": ["new", "filtered", "unknown"],
                          "gene_symbol": ["blaTEM-1"] * 3,
                          "species": ["E", "E", "X"], "feature_eligible": [True, False, True]})
    manifest = pd.DataFrame({"genome_id": ["new", "filtered", "unknown", "no_calls"],
                             "species": ["E", "E", "X", "E"]})
    summary, _ = b.predict(calls, genome_manifest=manifest)
    assert len(summary) == 4 and not summary.prediction_usable.any()
    row = summary.set_index("genome_id").loc["new"]
    assert row.confidence_tier == TIER_GAP and np.isnan(row.risk_score)
    assert row.gap_reason == "EMBEDDING_MISSING" and np.isclose(row.diagnostic_risk_score, .8)
    assert set(summary.gap_reason) == {"EMBEDDING_MISSING", "NO_ELIGIBLE_FEATURES", "UNKNOWN_SPECIES"}
    empty_calls = pd.DataFrame(columns=["genome_id", "gene_symbol", "species"])
    empty_result, _ = b.predict(empty_calls, genome_manifest=manifest)
    assert len(empty_result) == 4 and not empty_result.prediction_usable.any()
    b.params["t"] = 1.0  # missing embedding must NOT block a valid presence route
    summary, _ = b.predict(calls.iloc[:1])
    assert summary.prediction_usable.iloc[0] and np.isclose(summary.risk_score.iloc[0], .8)
    b.params["t"] = 0.
    try:
        b.predict(calls.iloc[:1], strict_embeddings=True)
        raise AssertionError("strict missing embedding accepted")
    except SystemExit:
        pass
    try:
        b.predict(pd.concat([calls.iloc[:1], calls.iloc[:1].assign(species="X")]))
        raise AssertionError("conflicting species accepted")
    except ValueError:
        pass


def self_check() -> int:
    """Pure-logic checks + a synthetic learn_cell_params round trip (logreg)."""
    # --- tier rule ---
    assert confidence_tier("OK", ["presence", "presence"], 0.0)[0] == TIER_IN
    assert confidence_tier("OK", ["embedding", "presence"], 0.25)[0] == TIER_NOVEL
    assert confidence_tier("OK", ["embedding_zs"], 0.25)[0] == TIER_NOVEL
    assert confidence_tier("OK", ["presence"], 0.05) == (TIER_IN, "")
    assert confidence_tier("DEFAULT_NO_OOF", ["embedding"], 0.5)[:2] == \
        (TIER_GAP, "DEFAULT_NO_OOF")
    assert confidence_tier("UNAVAILABLE_CLASS_COUNTS", [], 0)[1] == \
        "UNAVAILABLE_CLASS_COUNTS"
    assert confidence_tier("ROUTE_FAILED", [], 0)[1] == "ROUTE_FAILED"

    # --- FASTA resolution ---
    db = {"TEM-1": "MSEQ" + "ACDE" * 30, "CTX-M-15": "MSEQ" + "ACDF" * 30}
    fam_map = {"blaTEM-1": "TEM", "blaCTX-M-15": "CTX-M"}
    fam = lambda s: fam_map.get(s, "")  # noqa: E731
    hit = resolve_query_sequence(db["CTX-M-15"], db, fam)
    assert hit["exact"] and hit["symbol"] == "blaCTX-M-15" and hit["family"] == "CTX-M", hit
    near = "MSEQ" + "ACDF" * 29 + "ACDA"  # one C->E edit off CTX-M-15
    res_near = resolve_query_sequence(near, db, fam)
    assert res_near["exact"] is False and res_near["symbol"] == "", res_near
    assert res_near["nearest"] == "CTX-M-15", res_near
    if res_near["sim"] >= FAMILY_JACCARD_MIN:
        assert res_near["family"] == "CTX-M", res_near
    else:
        assert res_near["family"] == "", res_near
    far = "QQQQWEEE" * 15
    res_far = resolve_query_sequence(far, db, fam)
    assert res_far["family"] == "" and res_far["symbol"] == "", res_far
    assert 0.0 <= res_far["sim"] < FAMILY_JACCARD_MIN, res_far

    # --- zs stats + n_mut ---
    dllr = {"TEM-1": 0.0, "CTX-M-15": 2.5}
    nmut = {"TEM-1": 0.0, "CTX-M-15": 12.0}
    allele_fn = lambda s: s[3:] if s.startswith("bla") else None  # noqa: E731
    sv = {"bla_protein:blaTEM-1"}
    assert genome_zs_stats(["blaTEM-1", "blaCTX-M-15"], dllr, allele_fn, sv) == \
        [2.5, 1.25, 2.0, 1.0]
    assert genome_zs_stats([], dllr, allele_fn, sv) == [0.0, 0.0, 0.0, 0.0]
    assert genome_n_mut(["blaCTX-M-15", "blaNEW"], nmut, allele_fn) == 12.0
    assert np.isnan(genome_n_mut(["blaNEW"], nmut, allele_fn))

    # --- calls parsing ---
    frame = parse_calls_frame(pd.DataFrame({
        "genome_id": ["g1", "g1", "g2"],
        "gene_symbol": ["blaTEM-1", "gyrA_S83L", "blaCTX-M-15"],
        "call_kind": ["bla_protein", "chromosomal_point", "bla_protein"],
        "species": ["E. coli", "E. coli", "E. coli"],
    }), default_species="E. coli")
    rec = calls_to_records(frame)
    assert set(rec["g1"]) == {"bla_protein:blaTEM-1", "chromosomal_point:gyrA_S83L"}
    assert set(rec["g2"]) == {"bla_protein:blaCTX-M-15"}
    inferred = parse_calls_frame(pd.DataFrame({
        "genome_id": ["g3"], "gene_symbol": ["blaSHV-1"]}), default_species="X")
    assert inferred["call_kind"].iloc[0] == "bla_protein"

    # --- fasta -> calls ---
    fasta = {"s1": {"genome_id": "G1", "symbol": "blaCTX-M-15",
                    "seq": db["CTX-M-15"]},
             "s2": {"genome_id": "G1", "symbol": "", "seq": near}}
    calls, trace = fasta_to_calls(fasta, db, fam, "E. coli")
    assert list(calls.gene_symbol) == ["blaCTX-M-15", "blaNOVEL-" + _sha8(near)]
    assert trace.loc[0, "source"] == "header"
    assert bool(trace.loc[1, "exact"]) is False
    assert trace.loc[1, "source"] == "resolved"

    boundary_self_check()

    # --- synthetic routing learning: novel rescue cell ---
    d = deps()
    rng = np.random.default_rng(7)
    n = 240
    groups = rng.integers(0, 60, size=n)
    y = rng.integers(0, 2, size=n)
    nov_mask = (groups % 3 == 0)
    signal = y * 0.6 + rng.random(n) * 0.4
    emb = np.column_stack([signal + rng.normal(0, 0.05, n),
                           rng.random(n) * 0.01])
    records = {f"g{i}": {"bla_protein:blaTEM-1": 1.0} for i in range(n)}
    for i in np.flatnonzero(nov_mask):
        records[f"g{i}"]["bla_protein:blaCTX-M-999"] = 1.0
    family_columns = {"bla_protein:blaTEM-1": "TEM",
                      "bla_protein:blaCTX-M-999": "CTX-M"}
    from sklearn.feature_extraction import DictVectorizer
    dv = DictVectorizer(sparse=True)
    tr_genomes = [f"g{i}" for i in range(n)]
    xp_tr = dv.fit_transform([records[g] for g in tr_genomes])
    vocab = set(dv.vocabulary_)
    assert vocab == {"bla_protein:blaTEM-1", "bla_protein:blaCTX-M-999"}
    # OOF novelty uses fold-train vocab; keep the synthetic vocab split-real:
    # pretend only TEM keys are known to the fold (CTX-M carriers treated by
    # threshold anyway). Build the feature matrices fusion_08 expects.
    from scipy import sparse
    xe = sparse.csr_matrix(np.asarray(emb, dtype=np.float64))
    zc = np.column_stack([signal, 1.0 - signal, np.ones(n), nov_mask.astype(float)])
    xez = sparse.hstack([xe, sparse.csr_matrix(zc)], format="csr")
    n_mut_tr = np.where(nov_mask, 0.0, 5.0)
    status, err, rows = learn_cell_params(
        d, "logreg", y, groups, xp_tr, xe, xez, tr_genomes, records,
        family_columns, n_mut_tr, (42,))
    assert status == "OK", (status, err)
    assert len(rows) == 1 and np.isfinite(rows[0]["t"]), rows
    assert rows[0]["thr_mut"] is not None

    # --- structural gap: single positive in its own group -> no valid OOF ---
    y2 = np.zeros(n, dtype=int)
    y2[5] = 1
    st2, err2, rows2 = learn_cell_params(
        d, "logreg", y2, np.arange(n), xp_tr, xe, xez, tr_genomes, records,
        family_columns, n_mut_tr, (42,))
    assert st2 == "DEFAULT_NO_OOF" and rows2 and \
        rows2[0]["status"] == "DEFAULT_NO_OOF" and rows2[0]["t"] == 0.0 and \
        rows2[0]["secondary_source"] == "d2_default_no_oof", (st2, rows2)

    # --- manifest write/verify round trip (temp dir, synthetic files) ---
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        (tdp / "a.txt").write_text("alpha")
        members = write_manifest(tdp)
        assert "a.txt" in members
        verify_manifest(tdp, json.loads((tdp / "manifest.json").read_text()))
        (tdp / "a.txt").write_text("tampered")
        try:
            verify_manifest(tdp, json.loads((tdp / "manifest.json").read_text()))
            raise AssertionError("tamper not detected")
        except SystemExit:
            pass

    # --- routing-param serialization: thresholds must be bit-exact on reload ---
    # (regression guard: pandas' default CSV float parser is one ULP low on
    #  1/7, which flips the strict `novelty > t` route at novelty == t cells)
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        t_edge = 1.0 / 7.0
        probe = pd.DataFrame([
            {"split": "s", "species": "E", "drug": "d", "model": "logreg",
             "route_error": "", "seed": 42, "status": "OK", "t": t_edge,
             "thr_mut": 0.85, "thr_pm": 0.35, "thr_delta": 0.0,
             "canon_delta_oof": -0.16847722508099872, "zs_vetoed": False,
             "n_oof_splits": np.int64(5)},
            {"split": "s", "species": "E", "drug": "d", "model": "logreg",
             "route_error": "", "seed": 43, "status": "OK", "t": t_edge,
             "thr_mut": 0.85, "thr_pm": 0.35, "thr_delta": 0.0,
             "canon_delta_oof": float("nan"), "zs_vetoed": np.bool_(True),
             "n_oof_splits": np.int64(5)},
        ])
        write_params_frame(probe, tdp)
        back = read_params_frame(tdp / PARAMS_JSONL)
        assert float(back.t.iloc[0]) == t_edge, repr(float(back.t.iloc[0]))
        assert float(back.thr_mut.iloc[0]) == 0.85
        assert float(back.canon_delta_oof.iloc[0]) == -0.16847722508099872
        assert pd.isna(back.canon_delta_oof.iloc[1])
        assert bool(back.zs_vetoed.iloc[1]) is True
        assert int(back.n_oof_splits.iloc[0]) == 5
        mirror = read_params_frame(tdp / "routing_params.csv")
        assert float(mirror.t.iloc[0]) == t_edge, "CSV mirror must round-trip"
        nov_edge = np.array([t_edge])
        assert list(nov_edge > float(back.t.iloc[0])) == \
            list(nov_edge > float(probe.t.iloc[0]))
        empty_dir = tdp / "empty"
        empty_dir.mkdir()
        write_params_frame(probe.iloc[0:0].copy(), empty_dir)
        empty = read_params_frame(empty_dir / PARAMS_JSONL,
                                  columns=list(probe.columns))
        assert len(empty) == 0 and list(empty.columns) == list(probe.columns), empty

    print("SELF-CHECK OK")
    return 0


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--self-check", action="store_true",
                    help="pure-logic self-test; reads no repository artifact")
    sub = ap.add_subparsers(dest="cmd")

    fp = sub.add_parser("fit", help="train arms + routing params on a frozen split")
    fp.add_argument("--split", required=True)
    fp.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    fp.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    fp.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    fp.add_argument("--features", type=Path, default=DEFAULT_FEATURES)
    fp.add_argument("--zs-scores", type=Path, default=DEFAULT_ZS_SCORES)
    fp.add_argument("--bundle-dir", type=Path, required=True)
    fp.add_argument("--models", default=",".join(MODEL_CHOICES))

    pp = sub.add_parser("predict", help="route new genomes with a fitted bundle")
    pp.add_argument("--bundle-dir", type=Path, required=True)
    src = pp.add_mutually_exclusive_group()
    src.add_argument("--calls", type=Path, help="inventory-style call CSV/TSV")
    src.add_argument("--fasta", type=Path,
                     help="protein FASTA (one record per carried allele)")
    pp.add_argument("--allele-db", type=Path, default=DEFAULT_ALLELE_DB)
    pp.add_argument("--species", default="",
                    help="species name as in labels (for FASTA / species-less calls)")
    pp.add_argument("--features", type=Path, default=None)
    pp.add_argument("--genome-embeddings", type=Path, default=None,
                    help="npz overlay (genome_ids/features) for genomes missing "
                         "from the pinned embedding cache")
    pp.add_argument("--genome-manifest", type=Path,
                    help="CSV genome_id,species including genomes without any calls")
    pp.add_argument("--models", default=None)
    pp.add_argument("--out-prefix", type=Path, default=None)
    pp.add_argument("--strict-embeddings", action="store_true")
    pp.add_argument("--jsonl", action="store_true", help="also write trace JSONL")
    pp.add_argument("--sep", default=None, help="TSV/SV separator for --calls")
    return ap


def main(argv: list[str] | None = None) -> int:
    ap = build_parser()
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()

    if args.cmd == "fit":
        fit_bundle(args.labels, args.split, args.splits_dir, args.inventory,
                   args.features, args.zs_scores, args.bundle_dir,
                   models=tuple(args.models.split(",")))
        return 0

    if args.cmd == "predict":
        bundle = RouterBundle(args.bundle_dir, features_path=args.features,
                              extra_embeddings=args.genome_embeddings)
        trace_fa = None
        if args.calls:
            sep = args.sep or ("," if args.calls.suffix in (".csv", "") else "\t")
            calls = pd.read_csv(args.calls, sep=sep, dtype=str,
                                keep_default_na=False)
        elif args.fasta:
            if not args.allele_db.is_file():
                raise SystemExit(f"allele DB not found: {args.allele_db}")
            fasta = read_fasta_calls(args.fasta)
            allele_db = read_fasta(args.allele_db)
            fam_of = lambda s: bundle.d["mrd"].key_to_family(  # noqa: E731
                f"bla_protein:{s}", bundle.family_columns)
            calls, trace_fa = fasta_to_calls(fasta, allele_db, fam_of,
                                             args.species or "UNKNOWN")
        elif args.genome_manifest:
            calls = pd.DataFrame(columns=["genome_id", "gene_symbol", "species"])
        else:
            raise SystemExit("predict requires --calls, --fasta or --genome-manifest")
        models = tuple(args.models.split(",")) if args.models else None
        summary, trace = bundle.predict(calls, models=models,
                                        species=args.species,
                                        strict_embeddings=args.strict_embeddings,
                                        genome_manifest=(pd.read_csv(args.genome_manifest, dtype=str,
                                                                     keep_default_na=False)
                                                         if args.genome_manifest else None))
        prefix = args.out_prefix
        if prefix is None:
            print(summary.to_csv(index=False))
            print(trace.to_csv(index=False), file=sys.stderr)
            return 0
        prefix = Path(prefix)
        prefix.parent.mkdir(parents=True, exist_ok=True)
        summary.to_csv(Path(str(prefix) + "_summary.csv"), index=False)
        trace.to_csv(Path(str(prefix) + "_trace.csv.gz"), index=False,
                     compression="gzip")
        provenance = {"bundle_manifest_sha256": sha256_file(args.bundle_dir / "manifest.json"),
                      "overlay_sha256": bundle.overlay_sha256,
                      "input_sha256": sha256_file(args.calls or args.fasta or args.genome_manifest),
                      "genome_manifest_sha256": (sha256_file(args.genome_manifest)
                                                  if args.genome_manifest else None),
                      "n_input_genomes": int(summary.genome_id.nunique()),
                      "n_rows": len(summary),
                      "n_usable_rows": int(summary.prediction_usable.sum()),
                      "script_sha256": sha256_file(Path(__file__))}
        Path(str(prefix) + "_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
        if args.jsonl:
            with open(Path(str(prefix) + "_trace.jsonl"), "w") as fh:
                for r in trace.to_dict("records"):
                    fh.write(json.dumps(r, default=str) + "\n")
        if trace_fa is not None and len(trace_fa):
            trace_fa.to_csv(Path(str(prefix) + "_fasta_resolution.csv"), index=False)
        n_tier = summary.confidence_tier.value_counts().to_dict() \
            if len(summary) else {}
        print(f"[router-predict] {len(summary)} summary rows, {len(trace)} trace "
              f"rows, tiers={n_tier} -> {prefix}_*", file=sys.stderr)
        return 0

    ap.print_help()
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
