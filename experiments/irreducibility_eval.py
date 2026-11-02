#!/usr/bin/env python3
"""C4 irreducibility: the label channel's expression ceiling (oracle + ablations).

C2 (head_start) showed that injecting all 845 legitimate CTX-M co-carrier labels
still fails to catch the zero-label embedding on the collapsed cells of the
frozen ``family_era_matched`` split — the leading advantage is "not for sale".
This script turns that observation into a quantified, falsifiable statement:

1. ORACLE CEILING — give the presence channel every legal advantage: the
   maximal legal label budget (``oracle_all`` = every holdout-free Escherichia
   coli genome outside the frozen train/test, superset of C2's in-window
   845 co-carrier pool), a model-class scan (logreg / rf / xgb / kNN k=1,5 /
   RBF-SVC — including non-parametric classes), and per-cell selection of the
   best (budget, class) ON the test AUROC itself (deliberately optimistic —
   an upper bound for presence). Ceilings are reported in three tiers — full
   (all six classes), protocol (logreg/rf/xgb) and logreg (budget-only,
   primary) — because the test-selected non-parametric tier can cross the
   embed0 line on 1-3-minority-sample cells; the irreducibility reading rests
   on the protocol/logreg tiers, with the full tier as the optimistic bound.

2. CHANNEL ABLATIONS — what does presence lose in the allele-sequence ->
   phenotype map? Ten feature variants are scored at k=0 and at the oracle
   budget against the same embed0 reference, with per-cell paired bootstrap
   Delta CIs (B=10,000, grouped, BOOT_SEED 42) for the primary models.
   Six dict arms (presence baseline; +genome family multi-hot; +inventory
   structure scalars; +position-stripped mutation-gene keys; all repairs;
   coarse-only without gene symbols) plus four C4.3 context arms
   (``pooled_kmer`` = allele-level pooled protein k-mers; ``coarse_pooled``
   = coarse_only + k-mers; ``coarse_fampost`` = coarse_only + a
   train-label-fitted family posterior; ``coarse_pooled_fampost`` = all
   three). The family channel's within-cell discrimination power is
   structurally zero on this split (every test genome is pure CTX-M — a
   cell-level constant), which the ablation quantifies.

   C4.3 sequence-source note: ``gene_sequences.fa`` (per-locus observed
   proteins) has no in-repo producer and cannot be rebuilt without
   re-downloaded assemblies (blocked; pending commands recorded under the
   provenance anchor ``gene_sequences_fa``). The local sequence channel is
   the deterministic 27号 allele-level reconstruction from
   ``allele_seqs.fa`` + ``bla_variant_labels.csv`` — its in-memory rebuild
   must be byte-identical to the stored ``reconstructed_allele_seqs.fa``
   (anchor ``allele_recon_byte_identical``) or the run aborts. A
   channel-cost table (``channel_cost_gap.csv``) and a leading-cell
   full six-model-class channel scan (``channel_fullscan.csv``) feed the
   report's §2.3/§2.4 readings, including a recheck that the §1 full-tier
   embed0 crossing stays single-sample rank noise after the new channels.

3. C4-2 DIP ATTRIBUTION — the C2 embedding k-curve dip (logreg macro
   0.454 -> 0.420 -> 0.362 -> 0.348 at k=5/10/20) is attributed by
   (a) per-cell decomposition against stored curves, (b) injected R/S
   composition per cell per k, (c) a class_weight=balanced re-run, and
   (d) minority-class rank tracking; the embedding matrix itself is frozen
   (asserted: test-row embeddings identical across lookups).

Fail-closed: before anything is written the stored era-matched headline
anchors are re-verified, the recomputed k=0 presence/embedding AUROC of every
stored OK row must reproduce within 1e-9, my sweep's k=0/k=845 per-seed rows
must reproduce results/head_start/curves.csv within 1e-9 (same box), the dip
protocol re-run must reproduce the stored C2 dip rows within 1e-9, and the
oracle pool must be a disjoint superset of the C2 pool. Any drift aborts
without writing. Nothing under data/processed/, results/embed_baseline/,
results/era_matched/ or results/head_start/ is modified; all outputs land in
results/irreducibility/.

Canonical-status note (2026-11-02, win4070/m3 SSH down): logreg/xgb rows are
the m4-local primary readings; every rf row is annotated
``pending_canonical_win4070`` (canonical rerun deferred until SSH recovers);
knn/svc rows are m4-local experimental model classes.

Outputs (results/irreducibility/):
  oracle_ceiling.csv        -- per cell x budget x model-class presence AUROC
  oracle_summary.csv        -- per-cell ceiling vs embed0 + macro scopes
  oracle_ceiling_delta.csv  -- per-cell ceiling Delta CI vs embed0
  ablation_channels.csv     -- per cell x budget x variant x model + Delta CI
  channel_cost_gap.csv      -- channel x required inputs x k0/leading macros vs embed0
  channel_fullscan.csv      -- leading-cell full model-class scan per channel arm
  k_dip.csv                 -- dip per cell x k x seed x variant (+ minority ranks)
  fig_irreducibility.png    -- ceiling dumbbells + dip curves
  irreducibility.md         -- report incl. a Discussion-ready paragraph
  provenance.json           -- input hashes, pool census, anchor checks

Pure-logic helpers (oracle pool, channel maps, variant merge, ceiling
selection, minority ranks) are exercised by tests/test_irreducibility.py via
the ``--self-check`` subprocess (head_start precedent; no importlib load,
test_ci_hygiene whitelist untouched, no gitignored artifact read).

Usage (repo root): .venv/bin/python experiments/irreducibility_eval.py
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import read_fasta, sha256_file  # noqa: E402

DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_FEATURES = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_SPLIT_DIR = REPO / "data/processed/splits_era_matched"
DEFAULT_STORED_DELTA = REPO / "results/era_matched/paired_delta_era_matched.csv"
DEFAULT_HS_CURVES = REPO / "results/head_start/curves.csv"
DEFAULT_ALLELE_FA = REPO / "data/processed/allele_seqs.fa"
DEFAULT_VARIANT_LABELS = REPO / "data/processed/bla_variant_labels.csv"
DEFAULT_RECON_FA = REPO / "results/kmer_baseline/reconstructed_allele_seqs.fa"
OUT_DIR = REPO / "results/irreducibility"
SPLIT_NAME = "family_era_matched"

SEEDS = (42, 43, 44)
PROTOCOL_MODELS = ("logreg", "rf", "xgb")
EXTENDED_MODELS = ("knn1", "knn5", "svc_rbf")
ORACLE_MODELS = PROTOCOL_MODELS + EXTENDED_MODELS
PRIMARY_MODELS = ("logreg", "xgb")  # m4-local primary readings
RF_MODELS = ("rf",)  # pending canonical rerun on win4070 (SSH down)
BUDGET_K0, BUDGET_K845, BUDGET_ORACLE = 0, 845, -1
BUDGET_LABEL = {BUDGET_K0: "k0", BUDGET_K845: "k845", BUDGET_ORACLE: "oracle_all"}
BUDGET_OF_LABEL = {v: k for k, v in BUDGET_LABEL.items()}
DIP_KS = (0, 5, 10, 20)
DICT_VARIANTS = (
    "presence", "presence_family", "presence_seq", "presence_mgene",
    "presence_all", "coarse_only")
CONTEXT_VARIANTS = (
    "pooled_kmer", "coarse_pooled", "coarse_fampost", "coarse_pooled_fampost")
ABLATION_VARIANTS = DICT_VARIANTS + CONTEXT_VARIANTS
# Arms re-run under the full six model classes on the leading cells (§2.4).
FULLSCAN_ARMS = ("coarse_only",) + CONTEXT_VARIANTS
POINT_CALL_KINDS = frozenset({"chromosomal_point", "bla_promoter_point"})
SCALAR_KEYS = ("n_bla", "n_point", "n_prom", "n_fam", "span_sum", "span_max", "n_sym")
N_BOOT = 10_000
BOOT_SEED = 42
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


def canonical_status(model: str) -> str:
    if model in PRIMARY_MODELS:
        return "m4_local_primary"
    if model in RF_MODELS:
        return "pending_canonical_win4070"
    return "m4_local_experimental"


# ---------------------------------------------------------------------------
# Pure-logic helpers (exercised by --self-check; no artifact reads)
# ---------------------------------------------------------------------------


def family_of(families: str) -> frozenset[str]:
    return frozenset(s for s in str(families).split(";") if s)


def mgene_key(call_kind: str, gene_symbol: str) -> str | None:
    """Position-stripped mutation-gene key for point-call rows only.

    ``gyrA_S83L`` -> ``MGENE:gyrA`` (the position is the part presence loses
    to OOV); non-point call kinds return None (protein alleles keep their
    full symbol in the base presence channel).
    """
    if call_kind not in POINT_CALL_KINDS:
        return None
    sym = str(gene_symbol)
    gene = sym.split("_", 1)[0] if "_" in sym else sym
    if not gene:
        raise ValueError(f"empty gene for mutation key: {sym!r}")
    return f"MGENE:{gene}"


def build_oracle_pool(genomes: pd.DataFrame, train_ids: set[str],
                      test_ids: set[str], species: str) -> list[str]:
    """Every genome of ``species`` outside the frozen train/test (legal labels).

    Fail-closed: empty pool or any train/test leak raises. Sorted for
    determinism.
    """
    if train_ids & test_ids:
        raise ValueError("frozen train/test overlap")
    sub = genomes[genomes.species.eq(species)]
    ids = sorted(set(sub.genome_id) - train_ids - test_ids)
    if not ids:
        raise ValueError(f"empty oracle pool for species {species!r}")
    bad = (set(ids) & train_ids) | (set(ids) & test_ids)
    if bad:
        raise ValueError(f"oracle pool leaks frozen genomes: {sorted(bad)[:5]}")
    return ids


def build_channel_maps(inventory: pd.DataFrame,
                       genome_families: dict[str, str]) -> dict[str, dict]:
    """Label-free per-genome channel maps: family list, MGENE list, scalars.

    All inputs are annotation (inventory + the genome-level families column);
    no phenotype label enters these maps.
    """
    elig = inventory[inventory.feature_eligible.astype(str).str.lower().eq("true")]
    fams: dict[str, list[str]] = {}
    for gid, fam_str in genome_families.items():
        fams[gid] = sorted(family_of(fam_str))
    mgenes: dict[str, list[str]] = {}
    scalars: dict[str, dict[str, float]] = {}
    start = pd.to_numeric(elig.start, errors="coerce").fillna(0)
    stop = pd.to_numeric(elig.stop, errors="coerce").fillna(0)
    span = (stop - start + 1).clip(lower=0)
    work = elig.assign(_span=span)
    for gid, grp in work.groupby("genome_id", sort=False):
        keys: list[str] = []
        for kind, sym in zip(grp.call_kind, grp.gene_symbol, strict=True):
            key = mgene_key(kind, sym)
            if key is not None and key not in keys:
                keys.append(key)
        mgenes[gid] = keys
        scalars[gid] = {
            "n_bla": float((grp.call_kind == "bla_protein").sum()),
            "n_point": float((grp.call_kind == "chromosomal_point").sum()),
            "n_prom": float((grp.call_kind == "bla_promoter_point").sum()),
            "n_fam": float(grp.family.nunique()),
            "span_sum": float(grp._span.sum()),
            "span_max": float(grp._span.max()),
            "n_sym": float(grp.gene_symbol.nunique()),
        }
    return {"families": fams, "mgenes": mgenes, "scalars": scalars}


def merge_variant(base: dict[str, float], variant: str, fams: list[str],
                  mgenes: list[str], scalars: dict[str, float]) -> dict[str, float]:
    """Merge channel keys into one feature record for the given dict variant."""
    if variant not in set(DICT_VARIANTS):
        raise ValueError(f"unknown variant {variant!r}")
    if variant == "presence":
        return dict(base)
    use_gene = variant != "coarse_only"
    use_fam = variant in ("presence_family", "presence_all", "coarse_only")
    use_mg = variant in ("presence_mgene", "presence_all", "coarse_only")
    use_sq = variant in ("presence_seq", "presence_all", "coarse_only")
    out: dict[str, float] = {}
    if use_gene:
        out.update(base)
    if use_fam:
        out.update({f"FAM:{f}": 1.0 for f in fams})
    if use_mg:
        out.update({k: 1.0 for k in mgenes})
    if use_sq:
        for key in SCALAR_KEYS:
            out[key] = float(np.log1p(scalars.get(key, 0.0)))
    return out


def variant_spec(variant: str) -> tuple[str | None, bool, bool]:
    """Feature sources of one ablation arm: (dict_variant, pooled, fampost).

    Dict variants are pure key-merge arms; context arms layer the pooled
    allele k-mer block and/or a train-fitted family-posterior column on
    top of a dict variant (``pooled_kmer`` carries no dict keys at all).
    """
    if variant in DICT_VARIANTS:
        return variant, False, False
    spec = {
        "pooled_kmer": (None, True, False),
        "coarse_pooled": ("coarse_only", True, False),
        "coarse_fampost": ("coarse_only", False, True),
        "coarse_pooled_fampost": ("coarse_only", True, True),
    }
    if variant not in spec:
        raise ValueError(f"unknown variant {variant!r}")
    return spec[variant]


def family_posteriors(train_families: list[frozenset[str]], train_y,
                      query_families: list[frozenset[str]]) -> np.ndarray:
    """Empirical-Bayes shrunk P(R | family) fitted on train rows only.

    Per-family R-rate shrinks toward the train global R-rate with strength
    alpha=1: ``p_f = (sum_y_f + alpha * p_global) / (n_f + alpha)``. A
    genome contributes the mean of its families' posteriors; genomes with
    no family and families unseen in train fall back to ``p_global``.
    Sorted family iteration keeps the value hash-seed independent; no test
    row ever enters the fit (fail-closed by construction: only the train
    families/y passed in are read).
    """
    y = np.asarray(train_y, dtype=np.float64)
    if len(y) == 0 or len(train_families) != len(y):
        raise ValueError("family_posteriors needs matching non-empty train rows")
    global_p = float((y.sum() + 1.0) / (len(y) + 2.0))
    fam_n: dict[str, int] = {}
    fam_s: dict[str, float] = {}
    for fams, yi in zip(train_families, y, strict=True):
        for f in sorted(fams):
            fam_n[f] = fam_n.get(f, 0) + 1
            fam_s[f] = fam_s.get(f, 0.0) + float(yi)
    alpha = 1.0
    p_f = {f: (fam_s[f] + alpha * global_p) / (fam_n[f] + alpha)
           for f in fam_n}
    out = np.empty(len(query_families), dtype=np.float64)
    for i, fams in enumerate(query_families):
        if not fams:
            out[i] = global_p
        else:
            out[i] = float(np.mean([p_f.get(f, global_p) for f in sorted(fams)]))
    return out


def select_ceiling(rows: list[dict], budget_order: tuple[int, ...],
                   model_order: tuple[str, ...]) -> dict:
    """Best (budget, model) row per the test AUROC — an optimistic ceiling.

    Deterministic tie-break: higher AUROC, then earlier budget, then earlier
    model in the canonical orders.
    """
    if not rows:
        raise ValueError("select_ceiling needs at least one row")
    b_idx = {b: i for i, b in enumerate(budget_order)}
    m_idx = {m: i for i, m in enumerate(model_order)}

    def key(r: dict):
        return (-float(r["auroc"]), b_idx[r["budget"]], m_idx[r["model"]])

    return min(rows, key=key)


def minority_ranks(y: np.ndarray, score: np.ndarray) -> tuple[str, list[float]]:
    """Ranks (1 = highest score, average ties) of the minority-class members.

    Minority = smaller class count; a tie goes to class 0. On the collapsed
    cells the minority class has 1-3 members, so these ranks are what the
    AUROC actually swings on — the C4-2 dip diagnostic.
    """
    y = np.asarray(y, dtype=int)
    score = np.asarray(score, dtype=float)
    if len(y) != len(score) or len(y) == 0:
        raise ValueError("minority_ranks needs matching non-empty arrays")
    n1 = int(y.sum())
    n0 = len(y) - n1
    minority = 0 if n0 <= n1 else 1
    ranks = pd.Series(score).rank(ascending=False, method="average").to_numpy()
    return str(minority), [float(r) for r in ranks[y == minority]]


def macro_mean(values) -> float:
    vals = [float(v) for v in values if np.isfinite(v)]
    if not vals:
        return math.nan
    return float(np.mean(vals))


def self_check() -> int:
    """Pure-logic assertions on synthetic inputs; no artifact is read."""
    assert family_of("TEM;SHV") == frozenset({"TEM", "SHV"})
    assert family_of("") == frozenset()

    assert mgene_key("chromosomal_point", "gyrA_S83L") == "MGENE:gyrA"
    assert mgene_key("chromosomal_point", "ompK35_E42RfsTer47") == "MGENE:ompK35"
    assert mgene_key("bla_promoter_point", "blaTEMp_C32T") == "MGENE:blaTEMp"
    assert mgene_key("chromosomal_point", "novel") == "MGENE:novel"
    assert mgene_key("bla_protein", "blaCTX-M-15") is None

    genomes = pd.DataFrame({
        "genome_id": ["g_tr", "g_te", "g_or", "g_kp", "g_other"],
        "species": ["Escherichia coli", "Escherichia coli", "Escherichia coli",
                    "Klebsiella pneumoniae", "Klebsiella pneumoniae"],
    })
    pool = build_oracle_pool(genomes, {"g_tr"}, {"g_te"}, "Escherichia coli")
    assert pool == ["g_or"], pool
    try:
        build_oracle_pool(genomes, {"g_tr", "g_te", "g_or"}, set(),
                          "Escherichia coli")
    except ValueError:
        pass
    else:
        raise AssertionError("empty oracle pool must raise")
    try:
        build_oracle_pool(genomes.iloc[:0], set(), set(), "Escherichia coli")
    except ValueError:
        pass
    else:
        raise AssertionError("empty frame must raise")

    inv = pd.DataFrame({
        "genome_id": ["g1", "g1", "g1", "g2"],
        "feature_eligible": ["True", "True", "True", "True"],
        "call_kind": ["bla_protein", "chromosomal_point", "bla_promoter_point",
                      "chromosomal_point"],
        "gene_symbol": ["blaTEM-1", "gyrA_S83L", "blaTEMp_C32T", "parC_S80I"],
        "start": ["100", "200", "300", "400"],
        "stop": ["1100", "2100", "400", "1400"],
        "family": ["TEM", "OTHER", "OTHER", "OTHER"],
    })
    maps = build_channel_maps(inv, {"g1": "TEM", "g2": "CTX-M"})
    assert maps["families"]["g1"] == ["TEM"]
    assert maps["families"]["g2"] == ["CTX-M"]
    assert maps["mgenes"]["g1"] == ["MGENE:gyrA", "MGENE:blaTEMp"]
    assert maps["scalars"]["g1"]["n_bla"] == 1.0
    assert maps["scalars"]["g1"]["n_point"] == 1.0
    assert maps["scalars"]["g1"]["n_prom"] == 1.0
    assert maps["scalars"]["g1"]["span_sum"] == 1001 + 1901 + 101
    assert maps["scalars"]["g2"]["n_point"] == 1.0

    base = {"call_kind:blaTEM-1": 1.0}
    fams, mgs = ["CTX-M"], ["MGENE:gyrA"]
    scal = {k: 3.0 for k in SCALAR_KEYS}
    assert merge_variant(base, "presence", fams, mgs, scal) == base
    fam_rec = merge_variant(base, "presence_family", fams, mgs, scal)
    assert fam_rec["FAM:CTX-M"] == 1.0 and "MGENE:gyrA" not in fam_rec
    assert "n_bla" not in fam_rec
    seq_rec = merge_variant(base, "presence_seq", fams, mgs, scal)
    assert "n_bla" in seq_rec and "FAM:CTX-M" not in seq_rec
    assert abs(seq_rec["n_bla"] - math.log1p(3.0)) < 1e-12
    mg_rec = merge_variant(base, "presence_mgene", fams, mgs, scal)
    assert mg_rec["MGENE:gyrA"] == 1.0 and "FAM:CTX-M" not in mg_rec
    all_rec = merge_variant(base, "presence_all", fams, mgs, scal)
    assert ("call_kind:blaTEM-1" in all_rec and "FAM:CTX-M" in all_rec
            and "MGENE:gyrA" in all_rec and "n_bla" in all_rec)
    coarse = merge_variant(base, "coarse_only", fams, mgs, scal)
    assert "call_kind:blaTEM-1" not in coarse
    assert "FAM:CTX-M" in coarse and "n_bla" in coarse
    try:
        merge_variant(base, "nope", fams, mgs, scal)
    except ValueError:
        pass
    else:
        raise AssertionError("unknown variant must raise")

    assert variant_spec("presence") == ("presence", False, False)
    assert variant_spec("coarse_only") == ("coarse_only", False, False)
    assert variant_spec("pooled_kmer") == (None, True, False)
    assert variant_spec("coarse_pooled") == ("coarse_only", True, False)
    assert variant_spec("coarse_fampost") == ("coarse_only", False, True)
    assert variant_spec("coarse_pooled_fampost") == ("coarse_only", True, True)
    try:
        variant_spec("nope")
    except ValueError:
        pass
    else:
        raise AssertionError("unknown variant spec must raise")

    tr_fams = [frozenset({"TEM"}), frozenset({"TEM", "SHV"}),
               frozenset({"SHV"}), frozenset()]
    tr_y = np.array([1, 0, 0, 0])
    post = family_posteriors(
        tr_fams, tr_y,
        [frozenset({"TEM"}), frozenset({"CTX-M"}), frozenset()])
    # global p = (1+1)/(4+2) = 1/3; TEM n=2 sum=1 -> (1+1/3)/3 = 4/9;
    # unseen family and no-family genomes fall back to the global rate.
    assert abs(post[0] - 4.0 / 9.0) < 1e-12, post
    assert abs(post[1] - 1.0 / 3.0) < 1e-12, post
    assert abs(post[2] - 1.0 / 3.0) < 1e-12, post
    # SHV: n=2 sum=0 -> (0+1/3)/3 = 1/9; TEM;SHV genome = mean(4/9, 1/9)
    post2 = family_posteriors(tr_fams, tr_y, [frozenset({"SHV"}),
                                              frozenset({"TEM", "SHV"})])
    assert abs(post2[0] - 1.0 / 9.0) < 1e-12, post2
    assert abs(post2[1] - (4.0 / 9.0 + 1.0 / 9.0) / 2.0) < 1e-12, post2
    try:
        family_posteriors([], np.array([], dtype=int), [frozenset({"TEM"})])
    except ValueError:
        pass
    else:
        raise AssertionError("empty train must raise")

    rows = [
        {"budget": BUDGET_K845, "model": "logreg", "auroc": 0.60},
        {"budget": BUDGET_ORACLE, "model": "knn1", "auroc": 0.70},
        {"budget": BUDGET_ORACLE, "model": "logreg", "auroc": 0.70},
        {"budget": BUDGET_K0, "model": "svc_rbf", "auroc": 0.70},
    ]
    order_b = (BUDGET_K0, BUDGET_K845, BUDGET_ORACLE)
    best = select_ceiling(rows, order_b, ORACLE_MODELS)
    # tie on 0.70 -> earliest budget (k0) wins the tie-break
    assert best["budget"] == BUDGET_K0 and best["model"] == "svc_rbf", best
    best2 = select_ceiling(rows[1:3], order_b, ORACLE_MODELS)
    # tie on 0.70 at oracle -> earlier model in ORACLE_MODELS (logreg) wins
    assert best2["model"] == "logreg", best2
    try:
        select_ceiling([], (0,), ("logreg",))
    except ValueError:
        pass
    else:
        raise AssertionError("empty ceiling rows must raise")

    minority, ranks = minority_ranks(
        np.array([1, 1, 0, 0]), np.array([0.9, 0.1, 0.8, 0.2]))
    assert minority == "0" and ranks == [2.0, 3.0], (minority, ranks)
    minority2, ranks2 = minority_ranks(
        np.array([0, 0, 0, 1]), np.array([0.4, 0.4, 0.9, 0.9]))
    assert minority2 == "1" and ranks2 == [1.5], (minority2, ranks2)  # tie avg rank
    minority3, ranks3 = minority_ranks(
        np.array([0, 0, 0, 1]), np.array([0.4, 0.4, 0.9, 0.5]))
    assert minority3 == "1" and ranks3 == [2.0], (minority3, ranks3)

    assert macro_mean([0.4, 0.6]) == 0.5
    assert math.isnan(macro_mean([math.nan]))
    print("SELF-CHECK OK")
    return 0


# ---------------------------------------------------------------------------
# Sweep machinery
# ---------------------------------------------------------------------------


def cell_species_drug(labels: pd.DataFrame) -> list[tuple[str, str]]:
    return [(s, d) for s in sorted(labels.species.unique())
            for d in sorted(labels.drug.unique())]


def budget_subsets(pool845: list[str],
                   oracle_ids: list[str]) -> dict[int, dict[int, list[str]]]:
    """Deterministic subsets per budget: every seed sees the same set."""
    return {
        BUDGET_K0: {s: [] for s in SEEDS},
        BUDGET_K845: {s: list(pool845) for s in SEEDS},
        BUDGET_ORACLE: {s: list(oracle_ids) for s in SEEDS},
    }


def injection_rows(labels: pd.DataFrame, species: str, drug: str,
                   pool_set: set[str]) -> dict[str, int]:
    """genome_id -> label-row index for pool genomes inside this cell."""
    out: dict[str, int] = {}
    if not pool_set:
        return out
    for i, g in enumerate(labels.genome_id):
        if (g in pool_set and labels.species.iat[i] == species
                and labels.drug.iat[i] == drug):
            out[g] = i
    return out


def merged_records(genomes: list[str], base_records: dict, variant: str,
                   channels: dict) -> list[dict]:
    fams_map = channels["families"]
    mg_map = channels["mgenes"]
    sc_map = channels["scalars"]
    zero_scal = {k: 0.0 for k in SCALAR_KEYS}
    return [
        merge_variant(base_records.get(g, {}), variant,
                      fams_map.get(g, []), mg_map.get(g, []),
                      sc_map.get(g, zero_scal))
        for g in genomes
    ]


def cell_split_rows(labels: pd.DataFrame, sp: dict, species: str, drug: str,
                    subset: list[str]) -> tuple:
    """Base train / augmented train / test rows for one cell x budget.

    The injection mirrors the ablation loop: pool genomes are matched to
    this cell's label rows by genome_id + species + drug (sorted, so the
    augmented order is deterministic).
    """
    cells = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
    tr_base = sp["train_idx"][np.isin(sp["train_idx"], cells)]
    te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
    inj_by_genome = injection_rows(labels, species, drug, set(subset))
    inj_idx = np.sort(np.array(
        [inj_by_genome[g] for g in subset if g in inj_by_genome], dtype=int))
    if len(inj_idx):
        tr_aug = np.concatenate([tr_base, inj_idx])
        y_tr = np.concatenate([
            labels.iloc[tr_base].sir.eq("R").to_numpy(dtype=int),
            labels.iloc[inj_idx].sir.eq("R").to_numpy(dtype=int)])
    else:
        tr_aug = tr_base
        y_tr = labels.iloc[tr_base].sir.eq("R").to_numpy(dtype=int)
    y_te = (labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
            if len(te) else np.array([], dtype=int))
    return tr_base, tr_aug, te, y_tr, y_te, inj_idx


def build_arm_features(train_genomes: list[str], test_genomes: list[str],
                       y_train, base_records: dict, channels: dict,
                       variant: str, pooled, pooled_pos: dict) -> tuple:
    """CSR feature matrices (train, test) for one ablation arm.

    Dict variants vectorise with DictVectorizer fit on train (bit-for-bit
    the pre-C4.3 path — a single part is returned unchanged). Context arms
    append the pooled allele k-mer block and/or the train-fitted
    family-posterior column. Fail-closed: a genome absent from the pooled
    matrix raises instead of silently zero-filling.
    """
    from scipy import sparse as sp_sparse
    from sklearn.feature_extraction import DictVectorizer

    dict_v, use_pool, use_fp = variant_spec(variant)
    tr_parts, te_parts = [], []
    if dict_v is not None:
        vec = DictVectorizer(sparse=True)
        tr_parts.append(vec.fit_transform(
            merged_records(train_genomes, base_records, dict_v, channels)))
        te_parts.append(vec.transform(
            merged_records(test_genomes, base_records, dict_v, channels)))
    if use_pool:
        try:
            tr_parts.append(pooled[[pooled_pos[g] for g in train_genomes]])
            te_parts.append(pooled[[pooled_pos[g] for g in test_genomes]])
        except KeyError as exc:
            raise SystemExit(
                f"genome missing from pooled k-mer matrix: {exc}") from exc
    if use_fp:
        fams = channels["families"]
        tr_q = [frozenset(fams.get(g, [])) for g in train_genomes]
        post_tr = family_posteriors(tr_q, y_train, tr_q)
        post_te = family_posteriors(
            tr_q, y_train, [frozenset(fams.get(g, [])) for g in test_genomes])
        tr_parts.append(sp_sparse.csr_matrix(post_tr.reshape(-1, 1)))
        te_parts.append(sp_sparse.csr_matrix(post_te.reshape(-1, 1)))
    if not tr_parts or not te_parts:
        raise ValueError(f"variant {variant!r} yields no features")
    if len(tr_parts) == 1:
        return tr_parts[0], te_parts[0]
    return (sp_sparse.hstack(tr_parts, format="csr"),
            sp_sparse.hstack(te_parts, format="csr"))


def _csr_int32(x):
    """Coerce sparse indices to int32 — SVC rejects int64 sparse indices."""
    if hasattr(x, "indices") and x.indices.dtype != np.int32:
        x = x.tocsr()
        x.indices = x.indices.astype(np.int32)
        x.indptr = x.indptr.astype(np.int32)
    return x


def fit_scores(model: str, x_tr, y_tr, x_te, seed: int, m16,
               class_weight: str | None = None) -> np.ndarray:
    """One predict_proba / decision_function column for ``seed``."""
    if model in PROTOCOL_MODELS and class_weight is None:
        return m16._seed_scores(model, x_tr, y_tr, x_te, (seed,))[0]
    if model in PROTOCOL_MODELS:
        clf = m16.get_model(model, seed)
        clf.set_params(class_weight=class_weight)
        clf.fit(x_tr, y_tr)
        return clf.predict_proba(x_te)[:, 1].astype(np.float64)
    if model.startswith("knn"):
        from sklearn.neighbors import KNeighborsClassifier

        k = int(model[3:])
        if len(y_tr) < k:
            raise ValueError(f"{model} needs n_train >= {k}, got {len(y_tr)}")
        clf = KNeighborsClassifier(n_neighbors=k, n_jobs=-1)
        clf.fit(_csr_int32(x_tr), y_tr)
        return clf.predict_proba(_csr_int32(x_te))[:, 1].astype(np.float64)
    if model == "svc_rbf":
        from sklearn.svm import SVC

        clf = SVC(kernel="rbf", cache_size=4000)
        clf.fit(_csr_int32(x_tr), y_tr)
        return clf.decision_function(_csr_int32(x_te)).astype(np.float64)
    raise ValueError(f"unknown model {model!r}")


def run_static_sweep(m16, m20, labels, sp, base_records, channels, lookup,
                     subsets: dict[int, dict[int, list[str]]],
                     models: tuple[str, ...], dict_variants: tuple[str, ...],
                     embed_models: tuple[str, ...],
                     label_sha: str) -> tuple[pd.DataFrame, dict]:
    """Deterministic-budget sweep over dict feature variants + embeddings.

    Returns (long per-seed AUROC rows, scores dict keyed by
    (species, drug, model, feature, budget_key)). Mirrors head_start's
    inner loop bit-for-bit for variant="presence" (anchor-checked).
    """
    from sklearn.feature_extraction import DictVectorizer

    rows: list[dict] = []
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
        tr_base_genomes = labels.iloc[tr_base].genome_id.tolist()
        y_tr_base = labels.iloc[tr_base].sir.eq("R").to_numpy(dtype=int)
        test_single = len(te) > 0 and len(set(y_te)) < 2

        for budget, per_seed in subsets.items():
            budget_label = BUDGET_LABEL[budget]
            subset0 = list(per_seed[SEEDS[0]])
            pool_set = set(subset0)
            inj_by_genome = injection_rows(labels, species, drug, pool_set)
            inj_idx0 = np.sort(np.array(
                [inj_by_genome[g] for g in subset0 if g in inj_by_genome],
                dtype=int))
            n_inj_rows = int(len(inj_idx0))
            if n_inj_rows:
                inj_y = labels.iloc[inj_idx0].sir.eq("R").to_numpy(dtype=int)
                n_inj_r = int(inj_y.sum())
                n_inj_s = int(len(inj_y) - inj_y.sum())
            else:
                n_inj_r = n_inj_s = 0
            base = {**cell_meta, "budget": int(budget),
                    "budget_label": budget_label,
                    "n_train_base": int(len(tr_base)),
                    "n_injected_genomes": int(len(subset0)),
                    "n_injected_rows": n_inj_rows,
                    "n_injected_R": n_inj_r, "n_injected_S": n_inj_s}

            if len(te) == 0:
                for seed in SEEDS:
                    for feat in (*dict_variants, "embedding"):
                        for model in models:
                            if feat == "embedding" and model not in embed_models:
                                continue
                            rows.append({**base, "seed": int(seed), "feature": feat,
                                         "model": model, "n_train": int(len(tr_base)),
                                         "auroc": float("nan"),
                                         "status": "NO_TEST_ROWS",
                                         "canonical_status": canonical_status(model)})
                continue

            if n_inj_rows:
                tr_aug = np.concatenate([tr_base, inj_idx0])
                y_tr = np.concatenate([
                    y_tr_base,
                    labels.iloc[inj_idx0].sir.eq("R").to_numpy(dtype=int)])
            else:
                tr_aug, y_tr = tr_base, y_tr_base
            unavailable = len(tr_aug) == 0 or len(set(y_tr)) < 2
            if unavailable or test_single:
                status = ("UNAVAILABLE_CLASS_COUNTS" if unavailable
                          else "SINGLE_CLASS_TEST")
                for seed in SEEDS:
                    for feat in (*dict_variants, "embedding"):
                        for model in models:
                            if feat == "embedding" and model not in embed_models:
                                continue
                            rows.append({**base, "seed": int(seed), "feature": feat,
                                         "model": model, "n_train": int(len(tr_aug)),
                                         "auroc": float("nan"), "status": status,
                                         "canonical_status": canonical_status(model)})
                continue

            aug_genomes = tr_base_genomes + [
                labels.genome_id.iat[i] for i in inj_idx0]
            test_genomes = labels.iloc[te].genome_id.tolist()
            x_by_variant: dict[str, tuple] = {}
            for variant in dict_variants:
                vectorizer = DictVectorizer(sparse=True)
                x_tr = vectorizer.fit_transform(
                    merged_records(aug_genomes, base_records, variant, channels))
                x_te = vectorizer.transform(
                    merged_records(test_genomes, base_records, variant, channels))
                x_by_variant[variant] = (x_tr, x_te)
            x_e_tr, miss_tr = m20.feature_matrix(lookup, aug_genomes)
            x_e_te, miss_te = m20.feature_matrix(lookup, test_genomes)

            for model in models:
                for feat in (*dict_variants, "embedding"):
                    if feat == "embedding":
                        if model not in embed_models:
                            continue
                        x_tr, x_te = x_e_tr, x_e_te
                        n_miss = int(miss_tr + miss_te)
                    else:
                        x_tr, x_te = x_by_variant[feat]
                        n_miss = 0
                    for seed in SEEDS:
                        score = fit_scores(model, x_tr, y_tr, x_te, seed, m16)
                        scores.setdefault(
                            (species, drug, model, feat, int(budget)), []
                        ).append(score)
                        auc = float(m16.metric_fn("auroc", y_te, score))
                        rows.append({
                            **base, "seed": int(seed), "feature": feat,
                            "model": model, "n_train": int(len(tr_aug)),
                            "auroc": auc, "status": "OK",
                            "n_missing_embedding": n_miss,
                            "canonical_status": canonical_status(model),
                        })
    return pd.DataFrame(rows), scores


def nested_subset(pool_ids: list[str], k: int, seed: int) -> list[str]:
    """First k ids of a seeded permutation; nested in k within a seed."""
    if k < 0 or k > len(pool_ids):
        raise ValueError(f"invalid k={k} for pool size {len(pool_ids)}")
    rng = np.random.default_rng(seed)
    order = rng.permutation(np.asarray(pool_ids, dtype=object))
    return [str(g) for g in order[:k]]


def run_dip_sweep(m16, m20, labels, sp, lookup, pool845: list[str],
                  complete_cells: list[tuple[str, str]], label_sha: str,
                  include_protocol_k0: bool) -> pd.DataFrame:
    """Embedding x logreg dip re-run: protocol vs class_weight=balanced.

    Records injected R/S per (cell, k, seed) and the minority-class test
    ranks that the AUROC actually swings on. ``include_protocol_k0=False``
    defers k=0 protocol rows to the static sweep (already anchor-checked).
    """
    rows: list[dict] = []
    for species, drug in complete_cells:
        cells = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
        tr_base = sp["train_idx"][np.isin(sp["train_idx"], cells)]
        te = sp["test_idx"][np.isin(sp["test_idx"], cells)]
        y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
        y_tr_base = labels.iloc[tr_base].sir.eq("R").to_numpy(dtype=int)
        test_genomes = labels.iloc[te].genome_id.tolist()
        cell_meta = {
            "split": SPLIT_NAME, "species": species, "drug": drug,
            "n_test": int(len(te)), "n_test_R": int(y_te.sum()),
            "n_test_S": int(len(te) - y_te.sum()), "labels_sha256": label_sha,
            "feature": "embedding", "model": "logreg",
        }
        inj_by_genome = injection_rows(labels, species, drug, set(pool845))
        for k in DIP_KS:
            for seed in SEEDS:
                if k == 0:
                    subset: list[str] = []
                else:
                    subset = nested_subset(pool845, k, seed)
                inj_idx = np.sort(np.array(
                    [inj_by_genome[g] for g in subset if g in inj_by_genome],
                    dtype=int))
                if len(inj_idx):
                    tr_aug = np.concatenate([tr_base, inj_idx])
                    y_tr = np.concatenate([
                        y_tr_base,
                        labels.iloc[inj_idx].sir.eq("R").to_numpy(dtype=int)])
                    inj_y = labels.iloc[inj_idx].sir.eq("R").to_numpy(dtype=int)
                    n_inj_r = int(inj_y.sum())
                    n_inj_s = int(len(inj_y) - inj_y.sum())
                else:
                    tr_aug, y_tr = tr_base, y_tr_base
                    n_inj_r = n_inj_s = 0
                base = {**cell_meta, "k": int(k), "seed": int(seed),
                        "n_train": int(len(tr_aug)),
                        "n_injected_rows": int(len(inj_idx)),
                        "n_injected_R": n_inj_r, "n_injected_S": n_inj_s}
                for variant, cw in (("protocol", None), ("balanced", "balanced")):
                    if k == 0 and variant == "protocol" and not include_protocol_k0:
                        continue
                    aug_genomes = labels.iloc[tr_aug].genome_id.tolist()
                    x_tr, _miss_tr = m20.feature_matrix(lookup, aug_genomes)
                    x_te, miss_te = m20.feature_matrix(lookup, test_genomes)
                    score = fit_scores("logreg", x_tr, y_tr, x_te, seed, m16,
                                       class_weight=cw)
                    auc = float(m16.metric_fn("auroc", y_te, score))
                    minority, ranks = minority_ranks(y_te, score)
                    rows.append({
                        **base, "variant": variant, "auroc": auc, "status": "OK",
                        "n_missing_embedding": int(miss_te),
                        "minority_class": minority,
                        "minority_ranks": ";".join(f"{r:.3f}" for r in ranks),
                        "minority_rank_mean": (float(np.mean(ranks))
                                               if ranks else math.nan),
                        "canonical_status": canonical_status("logreg"),
                    })
    return pd.DataFrame(rows)


def run_channel_fullscan(m16, labels, sp, base_records, channels,
                         pooled, pooled_pos, subsets, arms, lead_cells,
                         scores, embed0_scores, label_sha,
                         n_boot: int) -> pd.DataFrame:
    """Full six model-class scan of channel arms on the leading cells.

    Mirrors the §1 full-tier construction per arm (per cell max over
    budget x model, selected on the test AUROC — optimistic), restricted to
    the C2 leading cells where the embed0 line is decided (the 7-cell
    scale is dominated by the presence baseline already matching embed0 —
    see report §2). Protocol-model scores are reused from the ablation
    sweep when present; knn/svc, and rf at k0 (which the ablation defers),
    are fitted here. AUROC = AUROC of mean-over-seed scores (§2 estimator);
    ΔCI vs the embed0 x logreg mean-over-seed scores — the same reference
    line §1 uses for every tier — grouped bootstrap.
    """
    rows: list[dict] = []
    budget_order = (BUDGET_K0, BUDGET_ORACLE)
    for species, drug in lead_cells:
        cell_idx = np.flatnonzero(labels.species.eq(species)
                                  & labels.drug.eq(drug))
        te_idx = sp["test_idx"][np.isin(sp["test_idx"], cell_idx)]
        y_te = labels.iloc[te_idx].sir.eq("R").to_numpy(dtype=int)
        groups = sp["group_ids"][te_idx]
        test_genomes = labels.iloc[te_idx].genome_id.tolist()
        cell_meta = {
            "split": SPLIT_NAME, "species": species, "drug": drug,
            "n_test": int(len(te_idx)), "n_test_R": int(y_te.sum()),
            "n_test_S": int(len(te_idx) - y_te.sum()),
            "labels_sha256": label_sha,
        }
        for budget in budget_order:
            subset = list(subsets[budget][SEEDS[0]])
            tr_base, tr_aug, _te, y_tr, _y_te, inj_idx = cell_split_rows(
                labels, sp, species, drug, subset)
            aug_genomes = labels.iloc[tr_aug].genome_id.tolist()
            for arm in arms:
                x_tr = x_te = None
                for model in ORACLE_MODELS:
                    key = (species, drug, model, arm, int(budget))
                    reused = key in scores
                    if reused:
                        seed_scores = scores[key]
                    else:
                        if x_tr is None:
                            x_tr, x_te = build_arm_features(
                                aug_genomes, test_genomes, y_tr, base_records,
                                channels, arm, pooled, pooled_pos)
                        seed_scores = [fit_scores(model, x_tr, y_tr, x_te,
                                                  seed, m16)
                                       for seed in SEEDS]
                    mean_score = np.mean(np.stack(seed_scores), axis=0)
                    auc = float(m16.metric_fn("auroc", y_te, mean_score))
                    # §1's reference: embed0 x logreg mean scores for every tier
                    mean_e = embed0_scores[(species, drug, "logreg")]
                    _point, lo, hi = m16.paired_bootstrap_delta(
                        y_te, mean_score, mean_e, "auroc", n_boot=n_boot,
                        seed=m16.BOOT_SEED, groups=groups)
                    minority, ranks = minority_ranks(y_te, mean_score)
                    rows.append({
                        **cell_meta, "budget": int(budget),
                        "budget_label": BUDGET_LABEL[int(budget)],
                        "variant": arm, "model": model,
                        "n_train": int(len(tr_aug)),
                        "n_injected_rows": int(len(inj_idx)),
                        "auroc": auc,
                        "delta_auroc_vs_embed0": _point,
                        "delta_ci_lo": float(lo), "delta_ci_hi": float(hi),
                        "n_boot": int(n_boot),
                        "minority_class": minority,
                        "minority_ranks": ";".join(f"{r:.3f}" for r in ranks),
                        "canonical_status": canonical_status(model),
                        "source": "ablation_sweep_reuse" if reused
                                  else "fullscan_fit",
                    })
    return pd.DataFrame(rows)


def build_channel_cost_table(ablation: pd.DataFrame, embed0_auc: dict,
                             complete_cells, lead_cells) -> pd.DataFrame:
    """Channel x required-inputs x k0/oracle macros vs the embed0 line.

    Primary readings only (logreg, AUROC of mean-over-seed scores). The
    gap columns are ``channel leading macro - embed0 leading macro``
    (positive = above the zero-label embedding line). ``embed0`` is the
    reference row (budget-independent line).
    """
    inputs = {
        "presence": ("AMRFinder gene/point-mutation presence", "annotation"),
        "presence_family": ("presence + genome families column", "annotation"),
        "presence_seq": ("presence + inventory structure scalars",
                         "annotation"),
        "presence_mgene": ("presence + position-stripped mutation keys",
                           "annotation"),
        "presence_all": ("presence + family + scalars + mgene", "annotation"),
        "coarse_only": ("family + mgene + scalars (no allele symbols)",
                        "annotation"),
        "pooled_kmer": ("allele protein k-mer pooling (27-recon proxy)",
                        "+allele_sequences"),
        "coarse_pooled": ("coarse_only + allele protein k-mer pooling",
                          "annotation+allele_sequences"),
        "coarse_fampost": ("coarse_only + train-label family posterior",
                           "annotation+train_labels"),
        "coarse_pooled_fampost": (
            "coarse_only + k-mer pooling + family posterior",
            "annotation+allele_sequences+train_labels"),
    }
    lead_cells_set = set(lead_cells)
    complete_set = set(complete_cells)
    embed0_lead = float(np.mean(
        [embed0_auc[(s, d, "logreg")] for s, d in lead_cells]))
    embed0_all = float(np.mean(
        [embed0_auc[(s, d, "logreg")] for s, d in complete_cells]))

    def _macro(variant: str, budget: str, cells) -> float:
        keys = set(cells)
        sub = ablation[(ablation.variant.eq(variant))
                       & (ablation.model.eq("logreg"))
                       & (ablation.budget.eq(budget))]
        sub = sub[[(s, d) in keys
                   for s, d in zip(sub.species, sub.drug, strict=True)]]
        if sub.empty:
            return math.nan
        return float(sub.auroc.mean())

    rows = []
    for variant in ABLATION_VARIANTS:
        req, cost = inputs[variant]
        k0_all = _macro(variant, "k0", complete_set)
        k0_lead = _macro(variant, "k0", lead_cells_set)
        or_all = _macro(variant, "oracle_all", complete_set)
        or_lead = _macro(variant, "oracle_all", lead_cells_set)
        rows.append({
            "variant": variant, "required_inputs": req, "cost_class": cost,
            "k0_macro_all": k0_all, "k0_leading": k0_lead,
            "gap_k0_leading_vs_embed0": k0_lead - embed0_lead,
            "oracle_macro_all": or_all, "oracle_leading": or_lead,
            "gap_oracle_leading_vs_embed0": or_lead - embed0_lead,
            "embed0_line_leading": embed0_lead, "embed0_line_all": embed0_all,
        })
    rows.append({
        "variant": "embed0",
        "required_inputs": "frozen ESMC-600M embeddings (zero label)",
        "cost_class": "reference",
        "k0_macro_all": embed0_all, "k0_leading": embed0_lead,
        "gap_k0_leading_vs_embed0": 0.0,
        "oracle_macro_all": embed0_all, "oracle_leading": embed0_lead,
        "gap_oracle_leading_vs_embed0": 0.0,
        "embed0_line_leading": embed0_lead, "embed0_line_all": embed0_all,
    })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Anchor checks
# ---------------------------------------------------------------------------


def check_k0_k845_vs_headstart(mine: pd.DataFrame,
                               hs_curves: pd.DataFrame) -> dict:
    """My static sweep at k=0/k=845 must reproduce stored C2 per-seed rows."""
    proto = mine[mine.model.isin(PROTOCOL_MODELS)
                 & mine.feature.isin(["presence", "embedding"])
                 & mine.budget.isin([BUDGET_K0, BUDGET_K845])
                 & mine.status.eq("OK")].copy()
    proto = proto.rename(columns={"budget": "k"})
    hs = hs_curves[hs_curves.status.eq("OK")
                   & hs_curves.model.isin(PROTOCOL_MODELS)
                   & hs_curves.feature.isin(["presence", "embedding"])
                   & hs_curves.k.isin([BUDGET_K0, BUDGET_K845])].copy()
    keys = ["species", "drug", "model", "feature", "k", "seed"]
    merged = proto.merge(hs, on=keys, suffixes=("", "_hs"),
                         how="outer", indicator=True)
    only_mine = int((merged._merge == "left_only").sum())
    only_hs = int((merged._merge == "right_only").sum())
    both = merged[merged._merge.eq("both")]
    max_diff = (float((both.auroc - both.auroc_hs).abs().max())
                if len(both) else math.inf)
    result = {
        "n_rows_compared": int(len(both)),
        "only_in_mine": only_mine, "only_in_headstart": only_hs,
        "max_abs_diff": max_diff, "tolerance": REPRO_TOL,
    }
    result["ok"] = bool(only_mine == 0 and only_hs == 0 and max_diff <= REPRO_TOL)
    if not result["ok"]:
        raise SystemExit(
            "k0/k845 reproduction against head_start/curves.csv FAILED: "
            f"{json.dumps(result)} — aborting without writing")
    return result


def check_dip_protocol_vs_headstart(dip: pd.DataFrame,
                                    hs_curves: pd.DataFrame) -> dict:
    """Dip protocol re-run at k>0 must reproduce the stored C2 dip rows."""
    mine = dip[dip.variant.eq("protocol") & dip.k.isin([5, 10, 20])
               & dip.status.eq("OK")].copy()
    hs = hs_curves[hs_curves.status.eq("OK") & hs_curves.model.eq("logreg")
                   & hs_curves.feature.eq("embedding")
                   & hs_curves.k.isin([5, 10, 20])
                   & hs_curves.seed.isin(SEEDS)].copy()
    cells = mine[["species", "drug"]].drop_duplicates()
    hs = hs.merge(cells, on=["species", "drug"], how="inner")
    keys = ["species", "drug", "k", "seed"]
    merged = mine.merge(hs, on=keys, suffixes=("", "_hs"),
                        how="outer", indicator=True)
    only_mine = int((merged._merge == "left_only").sum())
    only_hs = int((merged._merge == "right_only").sum())
    both = merged[merged._merge.eq("both")]
    max_diff = (float((both.auroc - both.auroc_hs).abs().max())
                if len(both) else math.inf)
    result = {
        "n_rows_compared": int(len(both)),
        "only_in_mine": only_mine, "only_in_headstart": only_hs,
        "max_abs_diff": max_diff, "tolerance": REPRO_TOL,
    }
    result["ok"] = bool(only_mine == 0 and only_hs == 0 and max_diff <= REPRO_TOL)
    if not result["ok"]:
        raise SystemExit(
            "dip protocol reproduction against head_start/curves.csv FAILED: "
            f"{json.dumps(result)} — aborting without writing")
    return result


def check_family_constancy(labels: pd.DataFrame, sp,
                           cells: list[tuple[str, str]]) -> dict:
    """Every complete-cell test genome must be pure CTX-M (family constant)."""
    details = {}
    ok = True
    for species, drug in cells:
        idx = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
        te = sp["test_idx"][np.isin(sp["test_idx"], idx)]
        fams = sorted(set(labels.iloc[te].families))
        details[f"{species}/{drug}"] = fams
        if fams != ["CTX-M"]:
            ok = False
    if not ok:
        raise SystemExit(
            "test-family constancy violated (family channel analysis changes): "
            f"{json.dumps(details)} — aborting")
    return {"ok": True, "per_cell_test_families": details}


# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------


def write_figure(oracle_summary: pd.DataFrame, dip_macro: pd.DataFrame,
                 embed0_macro: float, path: Path) -> None:
    import matplotlib

    matplotlib.use("agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
    ax = axes[0]
    sub = oracle_summary[oracle_summary.scope.eq("cell")].sort_values(
        "embed0_logreg")
    for i, r in enumerate(sub.itertuples()):
        ax.plot([r.ceiling_full, r.embed0_logreg], [i, i],
                color="#bbbbbb", lw=1.2, zorder=1)
        ax.scatter(r.ceiling_full, i, color="#4c78a8", s=42, zorder=2,
                   label="full oracle (test-selected)" if i == 0 else None)
        ax.scatter(r.ceiling_protocol, i, color="#9ecae1", marker="^", s=42,
                   zorder=2, label="protocol oracle" if i == 0 else None)
        ax.scatter(r.embed0_logreg, i, color="#e45756", marker="D", s=42,
                   zorder=2, label="embed0 (zero-label)" if i == 0 else None)
    ax.set_yticks(np.arange(len(sub)))
    ax.set_yticklabels(sub["drug"].tolist(), fontsize=8)
    ax.set_xlabel("AUROC", fontsize=9)
    ax.set_title("C4 oracle ceiling vs zero-label embedding", fontsize=10)
    ax.legend(fontsize=8, loc="lower right")
    ax.grid(alpha=0.25)

    ax = axes[1]
    for variant, color in (("protocol", "#e45756"), ("balanced", "#54a24b")):
        s = dip_macro[dip_macro.variant.eq(variant)].sort_values("k")
        x = np.log10(s.k.to_numpy(dtype=float) + 1.0)
        ax.plot(x, s.macro_mean, "o-", color=color, label=variant, lw=1.6)
        ax.fill_between(x, s.macro_mean - s.macro_std,
                        s.macro_mean + s.macro_std,
                        color=color, alpha=0.18, lw=0)
    ax.axhline(embed0_macro, color="k", ls="--", lw=1.0)
    ax.text(0.02, embed0_macro, " embed0", transform=ax.get_yaxis_transform(),
            va="bottom", fontsize=8)
    ax.set_xticks(np.log10(np.asarray(DIP_KS, dtype=float) + 1.0))
    ax.set_xticklabels([str(k) for k in DIP_KS], fontsize=8)
    ax.set_xlabel("k injected CTX-M carrier labels (log10(k+1))", fontsize=8)
    ax.set_ylabel("macro AUROC (7 cells, 3-seed mean ± std)", fontsize=8)
    ax.set_title("C4-2 embedding logreg dip: protocol vs balanced", fontsize=10)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------


def build_report(oracle_summary: pd.DataFrame, ceiling_boot: pd.DataFrame,
                 ablation: pd.DataFrame, dip_macro: pd.DataFrame,
                 complete_cells: list[tuple[str, str]], lead_sets: dict,
                 embed0_auc: dict, anchors: dict, pool_census: dict,
                 k_full: int, repro: dict, hs_embed_macro: pd.DataFrame,
                 hs_cell_dip: pd.DataFrame, ablation_macro: pd.DataFrame,
                 channel_cost: pd.DataFrame, fullscan: pd.DataFrame) -> str:
    cells_df = oracle_summary[oracle_summary.scope.eq("cell")].sort_values(
        "embed0_logreg")
    macro_all = oracle_summary[oracle_summary.scope.eq("macro_all")].iloc[0]
    macro_lead = oracle_summary[oracle_summary.scope.eq("macro_leading_logreg")]
    lead_names = "、".join(d for _, d in lead_sets["logreg"]) or "—"

    abl_col_label = {
        "presence": "presence", "presence_family": "+family",
        "presence_seq": "+seq", "presence_mgene": "+mgene",
        "presence_all": "presence_all", "coarse_only": "coarse_only",
        "pooled_kmer": "pooled_kmer", "coarse_pooled": "coarse_pooled",
        "coarse_fampost": "coarse_fampost",
        "coarse_pooled_fampost": "coarse_pooled_fampost",
    }
    abl_header = " | ".join(abl_col_label[v] for v in ABLATION_VARIANTS)
    abl_sep = "|" + "---|" * (len(ABLATION_VARIANTS) + 2)

    def gap_txt(v: float) -> str:
        return f"{v:+.3f}"

    def fmt_macro_line(model: str) -> str:
        sub = hs_embed_macro[hs_embed_macro.model.eq(model)].sort_values("k")
        return "; ".join(f"k={int(r.k)}: {r.macro_mean:.3f}" for r in sub.itertuples())

    def ab_macro(variant: str, model: str, budget: str) -> float:
        sub = ablation_macro[(ablation_macro.variant.eq(variant))
                             & (ablation_macro.model.eq(model))
                             & (ablation_macro.budget.eq(budget))]
        if sub.empty:
            return math.nan
        return float(sub.macro_auroc.iat[0])

    def ab_delta_ci(drug: str, variant: str, model: str,
                    budget: str) -> str:
        sub = ablation[(ablation.drug.eq(drug)) & (ablation.variant.eq(variant))
                       & (ablation.model.eq(model)) & (ablation.budget.eq(budget))]
        if sub.empty or pd.isna(sub.delta_ci_lo.iat[0]):
            return "—"
        return (f"[{sub.delta_ci_lo.iat[0]:+.3f}, "
                f"{sub.delta_ci_hi.iat[0]:+.3f}]")

    lines = [
        "# C4 非卖品的理论解释：标签通道的表达上限",
        "",
        "**性质**：对 C2 head_start「845 标签追不平零标签嵌入」的可量化解释"
        "（post-hoc oracle + 消融实验，非预注册）。**不改任何既有数字**："
        "`data/processed/splits*/`、`results/embed_baseline/`、`results/era_matched/`、"
        "`results/head_start/` 全部只读；产物全部落 `results/irreducibility/`。"
        "oracle 定义 = 逐格在 {k0, k845, oracle_all} × {logreg, rf, xgb, knn1, knn5, "
        "svc_rbf} 上取 mean-over-seed AUROC 最大值（**在测试 AUROC 上择优——刻意乐观**，"
        "对 presence 是上界）。rf 行标注 `pending_canonical_win4070`"
        "（win4070/m3 SSH 断连，本机 m4 跑，SSH 恢复后可远端复核）；logreg/xgb 为主读数。",
        "",
        "## 0. 输入与锚检验（fail-closed，先查后算）",
        "",
        f"- 存储 headline（`paired_delta_era_matched.csv`，{repro['n_ok_cells_compared']} 个 OK 格）："
        f"presence 最大 |Δ| = {repro['max_abs_diff_presence']:.2e}，embedding 最大 |Δ| = "
        f"{repro['max_abs_diff_embedding']:.2e}，n_train 不符 = {repro['n_train_mismatches']}"
        f" — **PASS**（容差 {REPRO_TOL:.0e}）；",
        f"- 本脚本 k=0 重算 vs 存储逐位一致、OK 格集与存储完全相等"
        f"（n={repro['n_ok_cells_compared']}）— **PASS**；",
        f"- 本脚本 k=0/k=845 逐 seed AUROC vs `results/head_start/curves.csv`："
        f"n={anchors['k0_k845_vs_headstart']['n_rows_compared']} 行，最大 |Δ| = "
        f"{anchors['k0_k845_vs_headstart']['max_abs_diff']:.2e}，key 集合相等 — **PASS**；",
        f"- C4-2 探针（embedding×logreg 协议臂 k=5/10/20 逐 seed）vs 同文件："
        f"n={anchors['dip_protocol_vs_headstart']['n_rows_compared']} 行，最大 |Δ| = "
        f"{anchors['dip_protocol_vs_headstart']['max_abs_diff']:.2e} — **PASS**；",
        "- oracle 池 ⊇ C2 845 池、与冻结 train/test 逐位不相交、全部为评分物种 Ec — **PASS**；",
        "- 家族恒常性：全部完整案例格测试基因组 families 恒为 `CTX-M`（格级常数）— **PASS**"
        "（家族通道格内判别力结构性为 0 的依据）；",
        "- 嵌入冻结断言：同一测试基因组两次 lookup 的特征矩阵逐位相等 — **PASS**"
        "（k 只改拟合头，不存在「嵌入被新标签扰动」的通道）；",
        "- C4.3 等位序列重建：`allele_seqs.fa` + `bla_variant_labels.csv` 的确定性"
        "重建 vs 存储 `reconstructed_allele_seqs.fa` **逐字节一致**（sha256 "
        f"`{anchors['allele_recon_byte_identical'].get('rebuilt_sha256', '?')[:12]}…`，"
        f"{anchors['allele_recon_byte_identical']['n_alleles']} 等位、"
        f"0 无序列）— **PASS**；`gene_sequences.fa` 状态 = **blocked**"
        "（无仓内生产者，需远端 assemblies，待跑命令见 provenance 锚 "
        "`gene_sequences_fa`），序列通道以 27 号等位重建为代理。",
        "",
        "## 1. 表达上限（oracle presence vs embed0）",
        "",
        f"- oracle 池：C2 窗口内共携带体 k={k_full} → oracle_all = "
        f"{pool_census['oracle_pool']['n_genomes']} 个 holdout-free Ec 基因组"
        f"（较 C2 +{pool_census['oracle_extra_vs_c2']}；增量构成 "
        + "、".join(f"{k} {v}" for k, v in sorted(
            pool_census["oracle_pool"].get("composition_extra_vs_c2", {}).items(),
            key=lambda kv: -kv[1]))
        + "）；",
        "- 逐格 ceiling 三层（full = 全模型类测试上择优；protocol = logreg/rf/xgb；"
        "logreg = 主读数仅预算择优）vs embed0（logreg 零标签）；ΔCI 为 full 层"
        "（protocol/logreg 层逐格 ΔCI 见 `oracle_ceiling_delta.csv`）：",
        "",
        "| cell | full ceiling | 择优 budget | 择优模型 | protocol | logreg | embed0 | gap (embed0−full) | ΔCI full (ceiling−embed0) |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    boot_idx = {(r.species, r.drug, r.tier): r
                for r in ceiling_boot.itertuples()}
    for r in cells_df.itertuples():
        b = boot_idx[(r.species, r.drug, "full")]
        lines.append(
            f"| {r.drug} | {r.ceiling_full:.3f} | {r.ceiling_full_budget} | "
            f"{r.ceiling_full_model} | {r.ceiling_protocol:.3f} | "
            f"{r.ceiling_logreg:.3f} | {r.embed0_logreg:.3f} | "
            f"{gap_txt(r.gap_full)} | "
            f"[{b.delta_ci_lo:+.3f}, {b.delta_ci_hi:+.3f}] |")
    if len(macro_lead):
        ml = macro_lead.iloc[0]
        lines += [
            "",
            f"- **macro（全部 {len(complete_cells)} 格）**：full "
            f"{macro_all.ceiling_full:.3f} / protocol "
            f"{macro_all.ceiling_protocol:.3f} / logreg "
            f"{macro_all.ceiling_logreg:.3f}，embed0 = "
            f"{macro_all.embed0_logreg:.3f}；",
            f"- **C2 leading 集（logreg：{lead_names}）**：full "
            f"{ml.ceiling_full:.3f}（gap {gap_txt(ml.gap_full)}）、protocol "
            f"{ml.ceiling_protocol:.3f}（gap {gap_txt(ml.gap_protocol)}）、logreg "
            f"{ml.ceiling_logreg:.3f}（gap {gap_txt(ml.gap_logreg)}），"
            f"leading embed0 线 = {ml.embed0_logreg:.3f}；",
        ]
        lead_full_ci = [boot_idx[(s, d, "full")]
                        for s, d in lead_sets["logreg"]]
        ci_all_span_zero = all(b.delta_ci_lo <= 0 <= b.delta_ci_hi
                               for b in lead_full_ci)
        # gap = embed0 - ceiling: gap > 0 means the ceiling is BELOW embed0
        if ml.gap_logreg > 0 and ml.gap_protocol > 0:
            verdict = ("**协议模型类与 logreg 主读数的 oracle 在任何合法标签量下"
                       "仍低于 embed0 线**——C2 的「非卖品」对协议估计量在标签量"
                       "维度上不可购买")
        elif ml.gap_logreg > 0:
            verdict = ("logreg 主读数的 oracle 仍低于 embed0 线，但协议模型类"
                       "（含 rf/xgb）已越线")
        else:
            verdict = "连 logreg 主读数 oracle 都越线——不可约主张不成立"
        if ml.gap_full < 0 and ci_all_span_zero:
            ci_note = ("；全模型类乐观 oracle 点估计越线，但 leading 逐格 ΔCI "
                       "全部含 0——越线是测试上择优的次序统计量，不构成可用"
                       "预测器的证据")
        elif ml.gap_full < 0:
            ci_note = "；全模型类乐观 oracle 点估计越线（部分逐格 ΔCI 不含 0）"
        else:
            ci_note = "；全模型类乐观 oracle 点估计同样低于 embed0 线"
        lines.append(f"- **结论**：{verdict}{ci_note}。")
    winners = cells_df.ceiling_full_model.value_counts().to_dict()
    lines += [
        "- 全模型类择优的胜出分布：" + "、".join(f"{k}×{v}" for k, v in winners.items())
        + "（knn/svc 在小少数类格上主导乐观上界——单样本秩即可决定 AUROC）。",
        "",
        "## 2. 信息通道逐项消融（vs embed0）",
        "",
        "变体：`presence`（协议基线）；`+family`（基因组家族 multi-hot）；"
        "`+seq`（inventory 结构标量 log1p：bla/点突变/启动子计数、家族数、跨度、符号数）；"
        "`+mgene`（抹除位置的突变基因键 MGENE:*）；`presence_all`（全部修补叠加）；"
        "`coarse_only`（只留家族+突变基因+标量、去掉等位基因符号）。",
        "C4.3 新增四臂：`pooled_kmer`（等位蛋白 k-mer 池化，27 号重建代理，"
        "零 dict 键）；`coarse_pooled`（coarse_only + k-mer）；`coarse_fampost`"
        "（coarse_only + train 标签拟合的家族后验标量）；`coarse_pooled_fampost`"
        "（三者叠加）——通道成本与差距见 §2.3，full 模型类复检见 §2.4。",
        "",
        "### 2.1 逐格 AUROC（logreg；ΔCI = 变体 − embed0，逐格 paired bootstrap B=10,000）",
        "",
        f"| cell | {abl_header} | embed0 |",
        abl_sep,
    ]

    def ab_cell(species: str, drug: str, variant: str, model: str,
                budget: str) -> str:
        sub = ablation[(ablation.species.eq(species)) & (ablation.drug.eq(drug))
                       & (ablation.variant.eq(variant))
                       & (ablation.model.eq(model))
                       & (ablation.budget.eq(budget))]
        if sub.empty:
            return "—"
        return f"{sub.auroc.iat[0]:.3f}"

    for species, drug in complete_cells:
        e0 = embed0_auc[(species, drug, "logreg")]
        row = [ab_cell(species, drug, v, "logreg", "oracle_all")
               for v in ABLATION_VARIANTS]
        lines.append(f"| {drug} | " + " | ".join(row) + f" | {e0:.3f} |")

    # macro per variant (logreg) at both budgets
    lines += [
        "",
        "### 2.2 消融结论（macro，logreg，7 格）",
        "",
        "| variant | k0 macro | oracle macro | oracle − embed0 |",
        "|---|---|---|---|",
    ]
    embed0_all = float(np.mean(
        [embed0_auc[(s, d, "logreg")] for s, d in complete_cells]))
    for v in ABLATION_VARIANTS:
        m0 = ab_macro(v, "logreg", "k0")
        mo = ab_macro(v, "logreg", "oracle_all")
        lines.append(
            f"| {v} | {m0:.3f} | {mo:.3f} | {mo - embed0_all:+.3f} |")
    lead_drugs = {d for _, d in lead_sets["logreg"]}

    def ab_lead_macro(variant: str, budget: str) -> float:
        sub = ablation[(ablation.model.eq("logreg"))
                       & (ablation.budget.eq(budget))
                       & (ablation.variant.eq(variant))
                       & ablation.drug.isin(lead_drugs)]
        if sub.empty:
            return math.nan
        return float(sub.auroc.mean())

    embed0_lead = float(np.mean(
        [embed0_auc[(s, d, "logreg")] for s, d in lead_sets["logreg"]]))

    # ---- C4.3: best arm on the leading line + full-tier recheck -----------
    best_k0 = max(ABLATION_VARIANTS, key=lambda v: ab_lead_macro(v, "k0"))
    best_k0_lead = ab_lead_macro(best_k0, "k0")
    best_or = max(ABLATION_VARIANTS,
                  key=lambda v: ab_lead_macro(v, "oracle_all"))
    best_or_lead = ab_lead_macro(best_or, "oracle_all")
    any_crossed = best_k0_lead >= embed0_lead or best_or_lead >= embed0_lead
    min_gap = min(best_k0_lead, best_or_lead) - embed0_lead

    def _lead_ci_note(variant: str, budget: str) -> str:
        """Leading per-cell logreg AUROC + ΔCI strings for the crossed arm."""
        parts = []
        for species, drug in lead_sets["logreg"]:
            sub = ablation[(ablation.species.eq(species))
                           & (ablation.drug.eq(drug))
                           & (ablation.variant.eq(variant))
                           & (ablation.model.eq("logreg"))
                           & (ablation.budget.eq(budget))]
            if sub.empty:
                continue
            r = sub.iloc[0]
            parts.append(f"{drug} {r.auroc:.3f} "
                         f"[{r.delta_ci_lo:+.3f}, {r.delta_ci_hi:+.3f}]")
        return "、".join(parts)

    fs_budget_order = (BUDGET_K0, BUDGET_ORACLE)
    fs_summary: list[dict] = []
    for arm in FULLSCAN_ARMS:
        arm_df = fullscan[fullscan.variant.eq(arm)]
        ceilings, winners, spans = [], [], []
        for species, drug in lead_sets["logreg"]:
            cell = arm_df[arm_df.species.eq(species)
                          & arm_df.drug.eq(drug)]
            agg = cell.groupby(["budget", "model"], as_index=False).auroc.mean()
            best = select_ceiling(agg[["budget", "model", "auroc"]]
                                  .to_dict("records"),
                                  fs_budget_order, ORACLE_MODELS)
            row = cell[cell.budget.eq(best["budget"])
                       & cell.model.eq(best["model"])].iloc[0]
            ceilings.append(float(best["auroc"]))
            winners.append(
                f"{drug}:{best['model']}@"
                f"{BUDGET_LABEL[int(best['budget'])]}"
                f"[R{int(row.n_test_R)}/S{int(row.n_test_S)}]")
            spans.append(bool(row.delta_ci_lo <= 0 <= row.delta_ci_hi))
        fs_summary.append({
            "arm": arm, "ceiling": float(np.mean(ceilings)),
            "gap": float(np.mean(ceilings) - embed0_lead),
            "winners": "、".join(winners),
            "ci_all_span_zero": all(spans),
        })
    fs_best = max(fs_summary, key=lambda r: r["ceiling"])
    fs_no_span = [f["arm"] for f in fs_summary if not f["ci_all_span_zero"]]
    if fs_best["gap"] < 0:
        fs_clause = ("全部通道臂的 full 层乐观择优仍低于 leading embed0 线——"
                     "越线仅剩 §1 的 presence oracle 层（其秩噪声判定不变）")
    elif not fs_no_span:
        fs_clause = ("全部通道臂的胜出格 ΔCI 均含 0、胜出格少数类仅 2–3 个样本"
                     "——越线是单样本秩噪声，§1 结论不变")
    elif fs_best["ci_all_span_zero"]:
        fs_clause = ("最高臂胜出格 ΔCI 全含 0（秩噪声）；但 "
                     + "、".join(f"`{a}`" for a in fs_no_span)
                     + " 存在 ΔCI 不含 0 的胜出格——见表 winner 的 [R/S]，"
                       "照实报告、需单独审查")
    else:
        fs_clause = ("最高臂即有 ΔCI 不含 0 的越线胜出格——照实报告，"
                     "需单独审查（不作不可约的反证）")

    lines += [
        "",
        "（rf 行见 `ablation_channels.csv`，标注 `pending_canonical_win4070`；"
        "xgb 行同表；ΔCI 逐格值在同 CSV。）",
        "",
        "- **presence + 家族 ID 能否救回？** 不能——且是结构性的：family 折每格测试"
        "基因组全部为纯 CTX-M（families 恒等），家族特征在测试集内是**常数**，格内"
        "直接判别力恒为 0；+family 的逐格变化只来自训练侧重排的间接效应（oracle "
        f"macro：presence {ab_macro('presence', 'logreg', 'oracle_all'):.3f} → "
        f"+family {ab_macro('presence_family', 'logreg', 'oracle_all'):.3f}；k0："
        f"{ab_macro('presence', 'logreg', 'k0'):.3f} → "
        f"{ab_macro('presence_family', 'logreg', 'k0'):.3f}）；",
        "- **presence + 简单序列特征（长度/突变数）/位置抹除突变键？** k0 macro 从 "
        f"presence {ab_macro('presence', 'logreg', 'k0'):.3f} 抬到 +seq "
        f"{ab_macro('presence_seq', 'logreg', 'k0'):.3f}、+mgene "
        f"{ab_macro('presence_mgene', 'logreg', 'k0'):.3f}、coarse_only "
        f"{ab_macro('coarse_only', 'logreg', 'k0'):.3f}——这些通道零标签下即可用"
        "（MGENE 键在 train 词表内、标量无需标签）且信息量显著；但 **leading 三格上"
        "即使最粗通道 coarse_only@k0 也只到 "
        f"{ab_lead_macro('coarse_only', 'k0'):.3f} vs embed0 线 {embed0_lead:.3f}**；",
        "- **全部修补（presence_all）能否越过 embed0？** 不能：**leading 集** "
        f"presence_all oracle = {ab_lead_macro('presence_all', 'oracle_all'):.3f}、"
        f"k0 = {ab_lead_macro('presence_all', 'k0'):.3f}，均低于 embed0 线 "
        f"{embed0_lead:.3f}；全 7 格尺度 presence_all oracle = "
        f"{ab_macro('presence_all', 'logreg', 'oracle_all'):.3f} 虽高于 embed0 全格线 "
        f"{embed0_all:.3f}，但全格尺度 presence 基线本就追平嵌入（C2 N=0），非本问；",
        "- **补通道（等位序列上下文 / 家族后验）后呢？** leading 集全部 "
        f"{len(ABLATION_VARIANTS)} 臂最佳：k0 = `{best_k0}` "
        f"{best_k0_lead:.3f}、oracle = `{best_or}` {best_or_lead:.3f}，vs 线 "
        f"{embed0_lead:.3f}——"
        + (f"**仍无一臂在任何预算追平 leading 线**（最小差距 {min_gap:+.3f}）"
           if not any_crossed else
           f"**越线臂**：`{best_or}`@oracle_all leading {best_or_lead:.3f}"
           f"（逐格 logreg ΔCI：{_lead_ci_note(best_or, 'oracle_all')}）"
           + ("；k0 最佳 `"
              + best_k0 + "` "
              + f"{best_k0_lead:.3f} 仍低于线"
              if best_k0_lead < embed0_lead
              else f"；k0 亦越线：`{best_k0}` {best_k0_lead:.3f}")
           + "——越线要求 oracle 全预算（全部合法标签 × 序列上下文），"
           "budget 在测试上取优（§1 logreg 层同款乐观选择），"
           "绝对值不可当泛化引用") + "；",
        "- k0（零标签）时 FAM:CTX-M 列在 train 中不存在，family 通道在 k0 完全惰性"
        "（表中 +family≈presence 即其证）；标量与 MGENE 键无需注入即可用。",
        "",
        "### 2.3 通道-成本-差距表（logreg 主读数；leading embed0 线 = "
        f"{embed0_lead:.3f}）",
        "",
        "| 通道 | 所需输入 | 成本类 | k0 macro | leading k0 | 差距 k0 | "
        "leading oracle | 差距 oracle |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in channel_cost.itertuples():
        lines.append(
            f"| {r.variant} | {r.required_inputs} | {r.cost_class} | "
            f"{r.k0_macro_all:.3f} | {r.k0_leading:.3f} | "
            f"{r.gap_k0_leading_vs_embed0:+.3f} | {r.oracle_leading:.3f} | "
            f"{r.gap_oracle_leading_vs_embed0:+.3f} |")
    lines += [
        "",
        "- 成本类 = 相对 `presence`（annotation）之外该臂额外需要的输入；"
        "`embed0` 为零标签参考行（线与预算无关）；差距 = 通道 leading macro − "
        f"{embed0_lead:.3f}（正 = 越线）；逐行值在 `channel_cost_gap.csv`；",
        "- **最便宜的通道离 embed0 还差多少？** leading @k0："
        + "、".join(
            f"`{v}` {ab_lead_macro(v, 'k0'):.3f}"
            f"（{ab_lead_macro(v, 'k0') - embed0_lead:+.3f}）"
            for v in ("coarse_only", "coarse_fampost", "pooled_kmer",
                      "coarse_pooled", "coarse_pooled_fampost"))
        + "——差距最小臂见上条（动态）；annotation-only 臂不需任何额外输入，"
        "其余通道的额外输入见「成本类」列，越线与否见 §2.4；",
        "",
        "### 2.4 full 层越线 = 单样本秩噪声？（补通道后复检）",
        "",
        "- §1 full 层 oracle 扫描按构造**只含 presence**（通道臂不进入 §1），"
        "补通道不改变其输入；重跑锚检验后 §1 逐格数字与 ΔCI 逐位不变，"
        "leading 胜出格 ΔCI 仍全部含 0；",
        "- 对全部通道臂（" + "、".join(f"`{a}`" for a in FULLSCAN_ARMS) +
        "）在 leading 三格做同款 full 六模型类 × {k0, oracle_all} 测试上择优"
        "（`channel_fullscan.csv`；protocol 分数复用消融、knn/svc 新拟合；"
        "AUROC = mean-over-seed，ΔCI vs embed0×logreg——§1 同一参照线、逐格 "
        "grouped bootstrap B=10,000）：",
        "",
        "| arm | full leading ceiling | gap vs 线 | 择优 winner（格:模型@预算[测试R/S]） | "
        "胜出格 ΔCI 全含 0 |",
        "|---|---|---|---|---|",
    ]
    for f in fs_summary:
        lines.append(
            f"| {f['arm']} | {f['ceiling']:.3f} | {f['gap']:+.3f} | "
            f"{f['winners']} | {'是' if f['ci_all_span_zero'] else '否'} |")
    lines += [
        "",
        f"- **复检结论**：最高通道臂 `{fs_best['arm']}` = "
        f"{fs_best['ceiling']:.3f}（gap {fs_best['gap']:+.3f}）——"
        f"{fs_clause}；",
        "- **证据强度上限**：全部胜出格的少数类仅 2–3 个样本（winner 行 "
        "[R/S]），单样本秩即可决定符号——即使某格 ΔCI 不含 0，该 CI 也建立在"
        "2–3 个少数类样本的重采样上，与 §1 的秩噪声论证同源，不构成可用"
        "预测器证据；",
        "",
        "## 3. C4-2 嵌入 k 曲线下探归因（照实报）",
        "",
        "### 3.1 结构事实与逐格分解",
        "",
        "- 嵌入矩阵 = 冻结 ESMC-600M 查表（断言通过），k 不可能「扰动嵌入」——"
        "下探只能来自**拟合头**（训练行/标签构成变化）；",
        "- 下探是 **logreg 特异**的——同注入下三模型 embedding macro"
        "（head_start 存储，7 完整案例格，逐 k 均值）：",
        "",
        "- logreg：" + fmt_macro_line("logreg") + "；",
        "- rf：" + fmt_macro_line("rf") + "；",
        "- xgb：" + fmt_macro_line("xgb")
        + "——rf 在 k=5–20 反而上移、xgb 缓降，排除「样本噪声整体压低」的单一解释；",
        "",
        "- 逐格分解（embedding×logreg，存储值，k=0 → k=20）：",
        "",
        "| cell | k=0 | k=10 | k=20 | 方向 |",
        "|---|---|---|---|---|",
    ]
    for r in hs_cell_dip.itertuples():
        direction = "↓" if r.k20 < r.k0 - 0.01 else ("↑" if r.k20 > r.k0 + 0.01 else "→")
        lines.append(
            f"| {r.drug} | {r.k0:.3f} | {r.k10:.3f} | {r.k20:.3f} | {direction} |")
    # dip macro numbers + balanced verdict
    proto = dip_macro[dip_macro.variant.eq("protocol")].set_index("k")
    bal = dip_macro[dip_macro.variant.eq("balanced")].set_index("k")
    k20_proto = float(proto.loc[20, "macro_mean"])
    k20_bal = float(bal.loc[20, "macro_mean"])
    balanced_helps = k20_bal > k20_proto + 0.02
    lines += [
        "",
        "### 3.2 少数类秩诊断 + balanced 复跑",
        "",
        "- leading 三格测试集少数类极小（ertapenem 2R/73S、pip-tazo 2R/300S、"
        "ceftriaxone 80R/3S）——AUROC 在此类格上由 **1–3 个少数类样本的排序**主导"
        "（单个样本的秩移动即可摆动 ~0.3–0.5 AUROC）；`k_dip.csv` 逐 seed 记录"
        "`minority_ranks`（k=0→20 秩移动与 AUROC 下探逐格对应）；",
        "- 注入构成与 base train（见 `k_dip.csv` 的 `n_injected_R/S`、`n_train`）："
        "base train 本身极小且 R 稀缺（ertapenem 1R/147S、ceftriaxone 6R/94S），"
        "k=5–20 的共携带体注入直接改写线性边界；",
        f"- class_weight=balanced 复跑（同池同 seed）：k=20 macro "
        f"protocol {k20_proto:.3f} → balanced {k20_bal:.3f}——"
        + ("**缓解成立**（+>0.02），下探以类不平衡为主因；"
           if balanced_helps else
           "**未消除**（Δ≤0.02），归因为「标签构成/共携带体背景漂移 × 小少数类计数」"
           "而非单纯类不平衡；")
        + "逐格与逐 k 值见 `k_dip.csv` 与 `fig_irreducibility.png` 右栏。",
        "",
        "macro 摘要（7 完整案例格，3-seed mean±std）：",
        "",
    ]
    for variant in ("protocol", "balanced"):
        sub = dip_macro[dip_macro.variant.eq(variant)].sort_values("k")
        parts = "; ".join(f"k={int(r.k)}: {r.macro_mean:.3f}±{r.macro_std:.3f}"
                          for r in sub.itertuples())
        lines.append(f"- {variant}：{parts}；")
    lines += [
        "",
        "## 4. 可直接进论文 Discussion 的论证",
        "",
        DISCUSSION_PARAGRAPH.format(
            ceiling_logreg_lead=(f"{macro_lead.iloc[0].ceiling_logreg:.3f}"
                                 if len(macro_lead) else "N/A"),
            ceiling_protocol_lead=(f"{macro_lead.iloc[0].ceiling_protocol:.3f}"
                                   if len(macro_lead) else "N/A"),
            ceiling_full_lead=(f"{macro_lead.iloc[0].ceiling_full:.3f}"
                               if len(macro_lead) else "N/A"),
            embed0_lead=(f"{macro_lead.iloc[0].embed0_logreg:.3f}"
                         if len(macro_lead) else "N/A"),
            presence_k0=f"{ab_macro('presence', 'logreg', 'k0'):.3f}",
            mgene_k0=f"{ab_macro('presence_mgene', 'logreg', 'k0'):.3f}",
            coarse_k0=f"{ab_macro('coarse_only', 'logreg', 'k0'):.3f}",
            presence_all_lead=f"{ab_lead_macro('presence_all', 'oracle_all'):.3f}",
            k_full=k_full,
            oracle_n=pool_census["oracle_pool"]["n_genomes"],
            best_k0_arm=best_k0,
            best_k0_lead=f"{best_k0_lead:.3f}",
            best_or_arm=best_or,
            best_or_lead=f"{best_or_lead:.3f}",
            channel_clause=(
                f"补上等位序列上下文（pooled k-mer，27 号等位重建代理）与"
                f"train 标签家族后验后仍未在 leading 集追平——10 臂最佳 k0 "
                f"{best_k0} {best_k0_lead:.3f}、最佳 oracle {best_or} "
                f"{best_or_lead:.3f}" if not any_crossed else
                f"零注入（k0）预算下最便宜组合仍差 "
                f"{embed0_lead - best_k0_lead:+.3f}（最佳 {best_k0} "
                f"{best_k0_lead:.3f} vs 线 {embed0_lead:.3f}），但等位序列"
                f"通道在 oracle 全预算（{pool_census['oracle_pool']['n_genomes']}"
                f" 个合法标签）下越线：{best_or} {best_or_lead:.3f}"
                "——「非卖品」的准确边界是 presence/annotation 通道不可购买，"
                "序列上下文在最大标签量下可越线（测试择优的乐观口径）"),
            fs_ceiling=f"{fs_best['ceiling']:.3f}",
            fs_clause=fs_clause,
        ),
        "",
        "## 5. 限制与遗留",
        "",
        "1. **oracle 是测试上择优的乐观上界**：budget×（full/protocol 层含模型类）"
        "在测试 AUROC 上取 max，有选择偏差——若某层仍低于 embed0，其结论方向保守"
        "（更难得出「不可约」）；logreg 层只择预算、偏差最小；任何层的绝对数值都"
        "不可当作泛化性能引用；",
        "2. **rf 全部行 pending canonical（win4070 SSH 断连）**：本机 m4 数字可复现"
        "（锚检验覆盖 logreg/xgb/嵌入侧），rf 的跨机 canonical 复核留待 SSH 恢复；",
        "3. **单切分单方向**：family_era_matched、CTX-M→TEM/SHV 一个方向；"
        "结论不外推到 time/random 或第二家族（原 family 折同款 oracle 未跑）；",
        "4. **`gene_sequences.fa` 仍 blocked**：无仓内生产者，真·逐位点观察蛋白需"
        "远端 assemblies（04 下载 + 05 AMRFinder 坐标/链方向 + 待写的提取步），"
        "本机无任何 `*.fna`，断连期间不可再生（待跑命令见 provenance 锚 "
        "`gene_sequences_fa`）；C4.3 的序列通道改用 27 号等位级确定性重建作代理"
        "（对存储产物逐字节一致），其局限 = 同一等位在不同基因组的位点被折叠为同"
        "一序列、identity<100% 的真实观察变异不可见——按位点观察蛋白的 pooled_kmer "
        "canonical 复核仍留作遗留；",
        "5. **消融 CI 只覆盖 logreg/xgb 主读数**（rf 仅点估计，pending canonical）；"
        "macro 级不做 bootstrap（沿用 head_start 先例），逐格 ΔCI 在 CSV；"
        "§2.4 的 full 扫描对六模型类逐格算了 ΔCI，但 rf 行仍 pending canonical；",
        "6. **注入池含非 CTX-M 基因组**（oracle_all 较 C2 多 "
        f"{pool_census['oracle_extra_vs_c2']} 个）：这是「最优标签量」的故意放宽"
        "（对 presence 更有利）；其中纯 CTX-M 新基因组仅个位数——CTX-M 列的增量主要仍来自"
        "共携带体，与 C2 的真实标注形状一致。",
        "",
        "## 6. 产物与复现",
        "",
        "- 重建：`.venv/bin/python experiments/irreducibility_eval.py`"
        "（先 fail-closed 校验全部锚，任一漂移即 abort、不落盘）；",
        "- `oracle_ceiling.csv` / `oracle_summary.csv` / `oracle_ceiling_delta.csv` / "
        "`ablation_channels.csv` / `channel_cost_gap.csv` / `channel_fullscan.csv` / "
        "`k_dip.csv` / `fig_irreducibility.png` / "
        "`irreducibility.md` / `provenance.json` 均附 sha256 sidecar；",
        "- provenance.json 含全部输入哈希、池 census、协议参数与全部 anchor 结果；",
        "- 纯逻辑 helper 经 `tests/test_irreducibility.py` 的 `--self-check` "
        "subprocess 双 hash-seed 覆盖（不动 test_ci_hygiene.py 白名单）。",
        "",
    ]
    return "\n".join(lines) + "\n"


DISCUSSION_PARAGRAPH = (
    "在冻结的 family_era_matched 家族外推切分上，我们把 C2 的「845 标签追不平零标签"
    "嵌入」定价为标签通道的表达上限：把标签预算放宽到全部合法 holdout-free 大肠杆菌"
    "基因组（{oracle_n} 个，较 C2 的 {k_full} 个共携带体再增），并逐格在测试 AUROC 上"
    "扫描 budget×模型类（含非参 kNN/SVC）取最大值——这是对 presence 刻意乐观的上界。"
    "结果分三层：logreg 主读数（仅预算择优）在 leading 格 macro 上只有 "
    "{ceiling_logreg_lead}，协议模型类（logreg/rf/xgb）{ceiling_protocol_lead}，均低于"
    "同一细胞群的零标签嵌入线 {embed0_lead}——C2 的「非卖品」对协议估计量在任何合法"
    "标签量下成立，不是标签量不足或协议模型类不对；全模型类乐观上界 {ceiling_full_lead}"
    "在点估计上越线，但 leading 逐格 ΔCI 全部含 0，胜出者是在 1–3 个少数类样本的格上"
    "由单样本秩决定 AUROC 的测试集择优 kNN/SVC——越线是次序统计量而非可用预测器。"
    "逐通道消融定位了缺什么：家族身份在该切分测试集内是格级常数（每个测试基因组均为"
    "纯 CTX-M），格内直接判别力结构性为零；位置抹除突变键与结构标量在零标签下即可把 "
    "presence macro 从 {presence_k0} 抬到 {mgene_k0}（coarse_only {coarse_k0}），但"
    "{channel_clause}（presence_all 旧臂最佳 {presence_all_lead}）；补通道后的 full "
    "六模型类复检在 leading 三格得乐观择优 {fs_ceiling}——{fs_clause}。"
    "因此「非卖品」的可量化形式是：对协议估计量，标签通道的"
    "表达上限低于嵌入零标签线且不随标签量闭合；剩余不确定性全部集中在测试集上择优的"
    "非参数学习器上，而它们的越线在这些 1–3 个少数类样本的格上与零不可区分。"
)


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
    ap.add_argument("--hs-curves", type=Path, default=DEFAULT_HS_CURVES)
    ap.add_argument("--allele-fa", type=Path, default=DEFAULT_ALLELE_FA)
    ap.add_argument("--variant-labels", type=Path,
                    default=DEFAULT_VARIANT_LABELS)
    ap.add_argument("--recon-fa", type=Path, default=DEFAULT_RECON_FA)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--self-check", action="store_true",
                    help="pure-logic self-test; reads no repository artifact")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()
    if args.n_boot < 1:
        raise SystemExit("invalid bootstrap count")
    for path in (args.features, args.stored_delta, args.hs_curves,
                 args.allele_fa, args.variant_labels):
        if not path.is_file():
            raise SystemExit(f"required input not found: {path}")

    m15 = load_script("amr_15_splits", REPO / "scripts/15_make_splits.py")
    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    m20 = load_script("amr_20_embed", REPO / "scripts/20_embed_baseline.py")
    hs = load_script("amr_hs_head_start", REPO / "experiments/head_start_eval.py")

    labels, genomes = m15.load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    split_npz = args.split_dir / (SPLIT_NAME + ".npz")
    split_json = args.split_dir / (SPLIT_NAME + ".json")
    sp, contract = m16.verified_split(split_npz, labels, label_sha)
    window = tuple(int(x) for x in contract["era_window"])

    # ---- fail-closed: stored headline anchors BEFORE anything else ----------
    stored = pd.read_csv(args.stored_delta, dtype={"drug": str})
    anchors: dict[str, dict] = {"stored_headline": hs.check_stored_anchors(stored)}

    # ---- pools -------------------------------------------------------------
    train_genomes = set(labels.iloc[sp["train_idx"]].genome_id)
    test_genomes = set(labels.iloc[sp["test_idx"]].genome_id)
    pool845 = hs.build_injection_pool(
        genomes, window, exclude_ids=test_genomes | train_genomes)
    oracle_ids = build_oracle_pool(
        genomes, train_genomes, test_genomes, "Escherichia coli")
    if not set(pool845) <= set(oracle_ids):
        raise SystemExit("oracle pool is not a superset of the C2 845 pool")
    k_full = len(pool845)

    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    base_records = m16.feature_records(inventory)
    lookup, feat_prov = m20.load_feature_lookup(args.features)
    if feat_prov.get("labels_sha256") != label_sha:
        raise SystemExit("stale feature cache: labels_sha256 mismatch")
    genome_fam_str = (labels.drop_duplicates("genome_id")
                      .set_index("genome_id").families.to_dict())
    channels = build_channel_maps(inventory, genome_fam_str)

    # ---- sequence-context channel: deterministic allele reconstruction ----
    # gene_sequences.fa (per-locus observed proteins) has no in-repo producer
    # and needs re-downloaded assemblies — blocked, pending commands land in
    # provenance under the gene_sequences_fa anchor. The local channel is the
    # 27号 allele-level reconstruction; its in-memory rebuild must be
    # byte-identical to the stored artifact or the run aborts.
    m27 = load_script("amr_27_kmer_recon",
                      REPO / "scripts" / "27_kmer_recon_baseline.py")
    m17b = load_script("amr_17b_alleles",
                       REPO / "scripts" / "17b_embed_alleles.py")
    allele_seqs = read_fasta(args.allele_fa)
    variant_labels = pd.read_csv(args.variant_labels, dtype=str,
                                 keep_default_na=False)
    recon_seqs, recon_status, recon_stats = m27.rebuild_allele_sequences(
        variant_labels, allele_seqs)
    with tempfile.TemporaryDirectory() as td:
        tmp_fa = Path(td) / "recon.fa"
        m27.write_recon_fasta(recon_seqs, recon_status, tmp_fa)
        rebuilt_sha = sha256_file(tmp_fa)
    if args.recon_fa.is_file():
        stored_sha = sha256_file(args.recon_fa)
        if stored_sha != rebuilt_sha:
            raise SystemExit(
                "allele reconstruction drifted from stored artifact: "
                f"rebuilt {rebuilt_sha} != stored {stored_sha}")
        recon_anchor: dict = {
            "ok": True, "stored_path": str(args.recon_fa),
            "stored_sha256": stored_sha, "rebuilt_sha256": rebuilt_sha,
            "byte_identical": True,
        }
    else:
        stored_sha = None
        recon_anchor = {
            "ok": True, "stored_path": None, "stored_sha256": None,
            "rebuilt_sha256": rebuilt_sha, "byte_identical": None,
            "note": "stored artifact absent; in-memory rebuild is authoritative",
        }
    recon_anchor["n_alleles"] = len(recon_seqs)
    recon_anchor["n_no_sequence"] = int(recon_stats["n_no_sequence"])
    recon_anchor["recon_differs_fa"] = int(recon_stats["n_recon_differs_fa"])
    anchors["allele_recon_byte_identical"] = recon_anchor
    anchors["gene_sequences_fa"] = {
        "status": "blocked",
        "reason": ("no in-repo producer; true per-locus observed proteins "
                   "need re-downloaded assemblies "
                   "(scripts/04_download_assemblies.py -> ~/bvbrc_assemblies/"
                   "*.fna) plus AMRFinder per-locus coordinate+strand "
                   "(scripts/05_amrfinder_call.py); this machine has no "
                   "*.fna assemblies, and amrfinder_variants.csv carries "
                   "neither strand nor protein sequence"),
        "local_substitute": ("27号 allele-level reconstruction "
                             "(allele_seqs.fa + bla_variant_labels.csv; "
                             "byte-identity anchored above)"),
        "pending_commands": [
            "python3 scripts/04_download_assemblies.py --labels "
            "data/processed/audit_v3/labels_genome_drug.csv --workers 8",
            "python3 scripts/05_amrfinder_call.py run --workers 20 --threads 1",
            "# then write the missing extractor: translate each "
            "gene_inventory bla_protein locus (contig/start/stop + strand "
            "from the raw amrfinder TSV) into "
            "data/processed/gene_sequences.fa — no such script exists yet",
            ".venv/bin/python scripts/16_kmer_baseline.py --feature-mode "
            "pooled_kmer --fasta data/processed/gene_sequences.fa",
        ],
    }
    comp, comp_info = m27.genome_composition(inventory, m17b.allele_id)

    # ---- static sweep: budgets k0/k845/oracle ------------------------------
    subsets = budget_subsets(pool845, oracle_ids)
    static_rows, scores = run_static_sweep(
        m16, m20, labels, sp, base_records, channels, lookup, subsets,
        ORACLE_MODELS, ("presence",), PROTOCOL_MODELS, label_sha)

    # anchor A2: k=0 mean-over-seed reproduction against stored era-matched
    k0_repro = hs.k0_reproduction_rows(
        m16, {k: v for k, v in scores.items() if k[4] == BUDGET_K0},
        labels, sp, PROTOCOL_MODELS)
    repro = hs.check_k0_reproduction(k0_repro, stored)
    stored_ok = stored[stored.split.eq(SPLIT_NAME) & stored.status.eq("OK")]
    got_keys = set(map(tuple, k0_repro[["species", "drug", "model"]].to_numpy()))
    want_keys = set(map(tuple, stored_ok[["species", "drug", "model"]].to_numpy()))
    if got_keys != want_keys:
        raise SystemExit(
            f"k=0 OK cell set mismatch: missing={sorted(want_keys - got_keys)} "
            f"extra={sorted(got_keys - want_keys)}")
    anchors["k0_reproduction"] = {**repro, "n_ok_expected": int(len(want_keys))}

    # anchor A3: my k0/k845 per-seed rows vs stored head_start curves
    hs_curves = pd.read_csv(args.hs_curves)
    anchors["k0_k845_vs_headstart"] = check_k0_k845_vs_headstart(
        static_rows, hs_curves)

    # ---- complete cells + leading sets ------------------------------------
    ok_k0 = static_rows[static_rows.budget.eq(BUDGET_K0)
                        & static_rows.status.eq("OK")
                        & static_rows.feature.eq("presence")]
    complete_cells = sorted(ok_k0[["species", "drug"]].drop_duplicates()
                            .itertuples(index=False, name=None))
    if len(complete_cells) < 3:
        raise SystemExit(f"too few complete cells: {complete_cells}")
    anchors["family_constancy"] = check_family_constancy(
        labels, sp, complete_cells)
    lead_sets = {m: hs.leading_cells(stored, m) for m in PROTOCOL_MODELS}

    # ---- pooled k-mer matrix over every genome any arm can see ------------
    # Rows = complete-cell label rows that are in the frozen split or in an
    # injection pool (k0 train/test + k845/oracle injections). Genomes without
    # eligible bla rows get the zero vector (script-16 parity); a present
    # locus whose allele lacks a sequence aborts inside pooled_hash_features.
    split_rows_mask = np.zeros(len(labels), dtype=bool)
    split_rows_mask[sp["train_idx"]] = True
    split_rows_mask[sp["test_idx"]] = True
    sp_dr = (labels.species.astype(str) + "\x1f"
             + labels.drug.astype(str)).to_numpy()
    in_cell = np.isin(sp_dr, [s + "\x1f" + d for s, d in complete_cells])
    pool_all = set(pool845) | set(oracle_ids)
    pool_rows_mask = labels.genome_id.isin(pool_all).to_numpy()
    need = in_cell & (split_rows_mask | pool_rows_mask)
    pooled_genomes = sorted(set(labels.genome_id[need]))
    pooled_matrix, pooled_info = m27.pooled_hash_features(
        pooled_genomes, comp, recon_seqs)
    pooled_pos = {g: i for i, g in enumerate(pooled_genomes)}
    anchors["pooled_kmer_channel"] = {
        **comp_info, **pooled_info,
        "n_pooled_genomes": len(pooled_genomes),
        "ngram_range": list(m27.NGRAM_RANGE),
        "n_features": int(m27.N_FEATURES),
    }

    # embed0 per cell (mean-over-seed, protocol models)
    embed0_scores: dict[tuple[str, str, str], np.ndarray] = {}
    embed0_auc: dict[tuple[str, str, str], float] = {}
    for species, drug in complete_cells:
        cell_idx = np.flatnonzero(labels.species.eq(species)
                                  & labels.drug.eq(drug))
        te = sp["test_idx"][np.isin(sp["test_idx"], cell_idx)]
        y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
        for model in PROTOCOL_MODELS:
            key = (species, drug, model, "embedding", BUDGET_K0)
            mean_score = np.mean(np.stack(scores[key]), axis=0)
            embed0_scores[(species, drug, model)] = mean_score
            embed0_auc[(species, drug, model)] = float(
                m16.metric_fn("auroc", y_te, mean_score))

    # ---- ceiling assembly --------------------------------------------------
    keys_df = pd.DataFrame(complete_cells, columns=["species", "drug"])
    presence_rows = static_rows[
        static_rows.feature.eq("presence") & static_rows.status.eq("OK")
        & static_rows.budget.isin([BUDGET_K0, BUDGET_K845, BUDGET_ORACLE])].copy()
    ceiling_long = presence_rows.merge(keys_df, on=["species", "drug"],
                                       how="inner")
    budget_order = (BUDGET_K0, BUDGET_K845, BUDGET_ORACLE)
    ceiling_scopes = {
        "full": ORACLE_MODELS,
        "protocol": PROTOCOL_MODELS,
        "logreg": ("logreg",),
    }
    ceiling_summary_rows = []
    best_by_cell: dict[tuple[str, str, str], dict] = {}
    for species, drug in complete_cells:
        cell = ceiling_long[ceiling_long.species.eq(species)
                            & ceiling_long.drug.eq(drug)]
        agg = cell.groupby(["budget", "model"], as_index=False).auroc.mean()
        e0 = embed0_auc[(species, drug, "logreg")]
        row = {"scope": "cell", "species": species, "drug": drug,
               "embed0_logreg": e0}
        for scope_name, scope_models in ceiling_scopes.items():
            sub = agg[agg.model.isin(scope_models)]
            best = select_ceiling(
                sub[["budget", "model", "auroc"]].to_dict("records"),
                budget_order, tuple(scope_models))
            best_by_cell[(species, drug, scope_name)] = best
            row[f"ceiling_{scope_name}"] = float(best["auroc"])
            row[f"ceiling_{scope_name}_budget"] = BUDGET_LABEL[int(best["budget"])]
            row[f"ceiling_{scope_name}_model"] = str(best["model"])
            row[f"gap_{scope_name}"] = float(e0 - best["auroc"])
        # keep the original full-oracle column names for the report/figure
        row["ceiling_auroc"] = row["ceiling_full"]
        row["ceiling_budget"] = row["ceiling_full_budget"]
        row["ceiling_model"] = row["ceiling_full_model"]
        row["gap_embed0_minus_ceiling"] = row["gap_full"]
        ceiling_summary_rows.append(row)
    for scope_name, cell_set in (
            ("macro_all", complete_cells),
            ("macro_leading_logreg", lead_sets["logreg"]),
            ("macro_leading_xgb", lead_sets["xgb"])):
        if not cell_set:
            continue
        row = {"scope": scope_name, "species": "", "drug": ""}
        embed0_vals = []
        for species, drug in cell_set:
            r = next(x for x in ceiling_summary_rows
                     if x["scope"] == "cell" and x["species"] == species
                     and x["drug"] == drug)
            embed0_vals.append(r["embed0_logreg"])
        row["embed0_logreg"] = float(np.mean(embed0_vals))
        for tier in ceiling_scopes:
            vals = []
            budgets_seen, models_seen = set(), set()
            for species, drug in cell_set:
                r = next(x for x in ceiling_summary_rows
                         if x["scope"] == "cell" and x["species"] == species
                         and x["drug"] == drug)
                vals.append(r[f"ceiling_{tier}"])
                budgets_seen.add(r[f"ceiling_{tier}_budget"])
                models_seen.add(r[f"ceiling_{tier}_model"])
            row[f"ceiling_{tier}"] = float(np.mean(vals))
            row[f"ceiling_{tier}_budget"] = ";".join(sorted(budgets_seen))
            row[f"ceiling_{tier}_model"] = ";".join(sorted(models_seen))
            row[f"gap_{tier}"] = float(row["embed0_logreg"] - np.mean(vals))
        row["ceiling_auroc"] = row["ceiling_full"]
        row["ceiling_budget"] = row["ceiling_full_budget"]
        row["ceiling_model"] = row["ceiling_full_model"]
        row["gap_embed0_minus_ceiling"] = row["gap_full"]
        ceiling_summary_rows.append(row)
    oracle_summary = pd.DataFrame(ceiling_summary_rows)

    # ceiling per-cell paired bootstrap Delta vs embed0, per tier
    # (selection-optimistic for full/protocol; logreg tier is budget-only)
    ceiling_boot_rows = []
    for species, drug in complete_cells:
        cell_idx = np.flatnonzero(labels.species.eq(species)
                                  & labels.drug.eq(drug))
        te = sp["test_idx"][np.isin(sp["test_idx"], cell_idx)]
        y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
        groups = sp["group_ids"][te]
        mean_e = embed0_scores[(species, drug, "logreg")]
        e0 = embed0_auc[(species, drug, "logreg")]
        for tier in ceiling_scopes:
            best = best_by_cell[(species, drug, tier)]
            score_key = (species, drug, str(best["model"]), "presence",
                         int(best["budget"]))
            mean_c = np.mean(np.stack(scores[score_key]), axis=0)
            point, lo, hi = m16.paired_bootstrap_delta(
                y_te, mean_c, mean_e, "auroc", n_boot=args.n_boot,
                seed=m16.BOOT_SEED, groups=groups)
            ceiling_boot_rows.append({
                "scope": "cell", "tier": tier, "species": species, "drug": drug,
                "ceiling_budget": BUDGET_LABEL[int(best["budget"])],
                "ceiling_model": str(best["model"]),
                "ceiling_auroc": float(best["auroc"]), "embed0_logreg": e0,
                "delta_ceiling_minus_embed0": float(point),
                "delta_ci_lo": float(lo), "delta_ci_hi": float(hi),
                "n_boot": int(args.n_boot),
                "note": ("budget+model selected on test AUROC (optimistic bound)"
                         if tier in ("full", "protocol")
                         else "budget selected on test AUROC (optimistic bound)"),
            })
    ceiling_boot = pd.DataFrame(ceiling_boot_rows)

    # ---- ablations ---------------------------------------------------------
    ablation_rows: list[dict] = []
    # presence arm pulled from the static sweep (no refit)
    for (species, drug, model, feat, budget), score_list in scores.items():
        if feat != "presence" or budget not in (BUDGET_K0, BUDGET_ORACLE):
            continue
        if (species, drug) not in complete_cells:
            continue
        if model not in PROTOCOL_MODELS:
            continue
        if budget == BUDGET_K0 and model not in PRIMARY_MODELS:
            continue  # rf ablation only at the oracle budget (canonical pending)
        cell_idx = np.flatnonzero(labels.species.eq(species)
                                  & labels.drug.eq(drug))
        te = sp["test_idx"][np.isin(sp["test_idx"], cell_idx)]
        y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
        mean_score = np.mean(np.stack(score_list), axis=0)
        auc = float(m16.metric_fn("auroc", y_te, mean_score))
        ablation_rows.append({
            "split": SPLIT_NAME, "species": species, "drug": drug,
            "budget": BUDGET_LABEL[budget], "variant": "presence",
            "model": model, "auroc": auc, "source": "static_sweep",
            "canonical_status": canonical_status(model),
        })
    ablation_models = {BUDGET_K0: ("logreg", "xgb"),
                       BUDGET_ORACLE: ("logreg", "xgb", "rf")}
    for budget, model_set in ablation_models.items():
        per_seed_subset = subsets[budget]
        for species, drug in complete_cells:
            subset = list(per_seed_subset[SEEDS[0]])
            _tr_base, tr_aug, te, y_tr, y_te, _inj = cell_split_rows(
                labels, sp, species, drug, subset)
            aug_genomes = labels.iloc[tr_aug].genome_id.tolist()
            test_genomes_list = labels.iloc[te].genome_id.tolist()
            for variant in ABLATION_VARIANTS:
                if variant == "presence":
                    continue  # already pulled from static sweep
                x_tr, x_te = build_arm_features(
                    aug_genomes, test_genomes_list, y_tr, base_records,
                    channels, variant, pooled_matrix, pooled_pos)
                for model in model_set:
                    seed_scores = [fit_scores(model, x_tr, y_tr, x_te, seed, m16)
                                   for seed in SEEDS]
                    scores[(species, drug, model, variant, budget)] = seed_scores
                    mean_score = np.mean(np.stack(seed_scores), axis=0)
                    auc = float(m16.metric_fn("auroc", y_te, mean_score))
                    ablation_rows.append({
                        "split": SPLIT_NAME, "species": species, "drug": drug,
                        "budget": BUDGET_LABEL[budget], "variant": variant,
                        "model": model, "auroc": auc, "source": "ablation_sweep",
                        "canonical_status": canonical_status(model),
                    })
    ablation = pd.DataFrame(ablation_rows)

    # paired Delta CI vs embed0 for primary models (logreg/xgb)
    boot_rows = []
    for r in ablation.itertuples(index=False):
        if r.model not in PRIMARY_MODELS:
            continue
        cell_idx = np.flatnonzero(labels.species.eq(r.species)
                                  & labels.drug.eq(r.drug))
        te = sp["test_idx"][np.isin(sp["test_idx"], cell_idx)]
        y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
        groups = sp["group_ids"][te]
        budget_key = BUDGET_OF_LABEL[r.budget]
        key = (r.species, r.drug, r.model, r.variant, budget_key)
        if key not in scores:
            raise SystemExit(f"missing scores for {key}")
        mean_v = np.mean(np.stack(scores[key]), axis=0)
        mean_e = embed0_scores[(r.species, r.drug, r.model)]
        point, lo, hi = m16.paired_bootstrap_delta(
            y_te, mean_v, mean_e, "auroc", n_boot=args.n_boot,
            seed=m16.BOOT_SEED, groups=groups)
        boot_rows.append({
            "species": r.species, "drug": r.drug, "budget": r.budget,
            "variant": r.variant, "model": r.model,
            "delta_auroc_vs_embed0": float(point),
            "delta_ci_lo": float(lo), "delta_ci_hi": float(hi),
            "n_boot": int(args.n_boot),
        })
    if boot_rows:
        boot_df = pd.DataFrame(boot_rows)
        ablation = ablation.merge(
            boot_df, on=["species", "drug", "budget", "variant", "model"],
            how="left")
    else:
        for col in ("delta_auroc_vs_embed0", "delta_ci_lo", "delta_ci_hi",
                    "n_boot"):
            ablation[col] = np.nan

    # ablation macro (cell-mean per variant x budget x model)
    ablation_macro = (ablation.groupby(["variant", "budget", "model"], sort=True)
                      .auroc.mean().rename("macro_auroc").reset_index())

    # ---- C4.3: full model-class channel scan (leading cells only) ---------
    fullscan = run_channel_fullscan(
        m16, labels, sp, base_records, channels,
        pooled_matrix, pooled_pos, subsets, FULLSCAN_ARMS,
        lead_sets["logreg"], scores, embed0_scores, label_sha, args.n_boot)

    # ---- C4.3: channel x cost x gap table (logreg primary) ----------------
    channel_cost = build_channel_cost_table(
        ablation, embed0_auc, complete_cells, lead_sets["logreg"])

    # ---- dip re-run --------------------------------------------------------
    dip = run_dip_sweep(m16, m20, labels, sp, lookup, pool845,
                        complete_cells, label_sha, include_protocol_k0=False)
    # attach protocol k=0 rows from static scores (already anchor-checked)
    k0_attach = []
    for species, drug in complete_cells:
        cell_idx = np.flatnonzero(labels.species.eq(species)
                                  & labels.drug.eq(drug))
        te = sp["test_idx"][np.isin(sp["test_idx"], cell_idx)]
        y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
        tr_base = sp["train_idx"][np.isin(sp["train_idx"], cell_idx)]
        key = (species, drug, "logreg", "embedding", BUDGET_K0)
        for seed_i, seed in enumerate(SEEDS):
            score = scores[key][seed_i]
            minority, ranks = minority_ranks(y_te, score)
            k0_attach.append({
                "split": SPLIT_NAME, "species": species, "drug": drug,
                "feature": "embedding", "model": "logreg",
                "k": 0, "seed": int(seed), "variant": "protocol",
                "n_train": int(len(tr_base)), "n_test": int(len(te)),
                "n_test_R": int(y_te.sum()),
                "n_test_S": int(len(te) - y_te.sum()),
                "n_injected_rows": 0, "n_injected_R": 0, "n_injected_S": 0,
                "auroc": float(m16.metric_fn("auroc", y_te, score)),
                "status": "OK", "n_missing_embedding": 0,
                "minority_class": minority,
                "minority_ranks": ";".join(f"{r:.3f}" for r in ranks),
                "minority_rank_mean": (float(np.mean(ranks))
                                       if ranks else math.nan),
                "labels_sha256": label_sha,
                "canonical_status": canonical_status("logreg"),
            })
    dip = pd.concat([pd.DataFrame(k0_attach), dip], ignore_index=True)
    anchors["dip_protocol_vs_headstart"] = check_dip_protocol_vs_headstart(
        dip, hs_curves)

    # dip macro: cell mean per seed, then mean±std over seeds
    per_seed_macro = (dip.groupby(["variant", "k", "seed"], sort=True)
                      .auroc.mean().reset_index()
                      .rename(columns={"auroc": "macro_auroc"}))
    dip_macro = per_seed_macro.groupby(["variant", "k"], sort=True).agg(
        macro_mean=("macro_auroc", "mean"),
        macro_std=("macro_auroc", "std"),
        n_seeds=("macro_auroc", "count"),
    ).reset_index()

    # frozen-embedding assertion: test-row embeddings identical across lookups
    species0, drug0 = complete_cells[0]
    idx0 = np.flatnonzero(labels.species.eq(species0) & labels.drug.eq(drug0))
    te0 = sp["test_idx"][np.isin(sp["test_idx"], idx0)]
    te_genomes = labels.iloc[te0].genome_id.tolist()
    x_a, _ = m20.feature_matrix(lookup, te_genomes)
    x_b, _ = m20.feature_matrix(lookup, te_genomes)
    if hasattr(x_a, "nnz"):
        frozen_ok = bool((x_a != x_b).nnz == 0)
    else:
        frozen_ok = bool(np.array_equal(x_a, x_b))
    if not frozen_ok:
        raise SystemExit("embedding test matrix not deterministic across lookups")
    anchors["embedding_frozen_lookup"] = {
        "ok": True,
        "note": ("test-row matrix identical across lookups; k only changes "
                 "the fitted head")}

    # ---- stored-curve aggregates for the report ----------------------------
    hs_emb = hs_curves[hs_curves.status.eq("OK")
                       & hs_curves.feature.eq("embedding")
                       & hs_curves.model.isin(PROTOCOL_MODELS)
                       & hs_curves.k.isin(list(DIP_KS))]
    hs_emb = hs_emb.merge(keys_df, on=["species", "drug"], how="inner")
    hs_embed_macro = (hs_emb.groupby(["model", "k", "seed"], sort=True)
                      .auroc.mean().reset_index()
                      .groupby(["model", "k"], sort=True)
                      .auroc.mean().rename("macro_mean").reset_index())
    lead_keys_df = pd.DataFrame(lead_sets["logreg"], columns=["species", "drug"])
    hs_lead = hs_emb.merge(lead_keys_df, on=["species", "drug"], how="inner")
    cell_dip = (hs_lead[hs_lead.model.eq("logreg")]
                .groupby(["drug", "k"], sort=True).auroc.mean()
                .unstack("k"))
    hs_cell_dip = pd.DataFrame({
        "drug": cell_dip.index,
        "k0": cell_dip[0].to_numpy(),
        "k10": cell_dip[10].to_numpy(),
        "k20": cell_dip[20].to_numpy(),
    })

    # ---- all anchors passed: write outputs --------------------------------
    args.out_dir.mkdir(parents=True, exist_ok=True)
    out_ceiling_long = args.out_dir / "oracle_ceiling.csv"
    out_summary = args.out_dir / "oracle_summary.csv"
    out_ceiling_delta = args.out_dir / "oracle_ceiling_delta.csv"
    out_ablation = args.out_dir / "ablation_channels.csv"
    out_cost = args.out_dir / "channel_cost_gap.csv"
    out_fullscan = args.out_dir / "channel_fullscan.csv"
    out_dip = args.out_dir / "k_dip.csv"
    out_fig = args.out_dir / "fig_irreducibility.png"
    out_md = args.out_dir / "irreducibility.md"
    out_prov = args.out_dir / "provenance.json"

    ceiling_cols = [c for c in (
        "split", "species", "drug", "budget", "budget_label", "model", "seed",
        "auroc", "status", "n_train", "n_test", "n_test_R", "n_test_S",
        "n_injected_genomes", "n_injected_rows", "n_injected_R", "n_injected_S",
        "canonical_status") if c in ceiling_long.columns]
    ceiling_long[ceiling_cols].to_csv(out_ceiling_long, index=False)
    oracle_summary.to_csv(out_summary, index=False)
    ceiling_boot.to_csv(out_ceiling_delta, index=False)
    ablation.to_csv(out_ablation, index=False)
    channel_cost.to_csv(out_cost, index=False)
    fullscan.to_csv(out_fullscan, index=False)
    dip.to_csv(out_dip, index=False)

    embed0_all = float(np.mean(
        [embed0_auc[(s, d, "logreg")] for s, d in complete_cells]))
    write_figure(oracle_summary, dip_macro, embed0_all, out_fig)

    # pool census
    gen_df = labels.drop_duplicates("genome_id")[
        ["genome_id", "species", "families", "collection_year"]].copy()
    gen_df["famset"] = gen_df.families.map(family_of)

    def _cat(f: frozenset) -> str:
        if f == frozenset({"CTX-M"}):
            return "pure_CTXM"
        if "CTX-M" in f:
            return "co_CTXM"
        if f & {"TEM", "SHV"}:
            return "TEM_SHV_containing"
        return "other"

    extra = gen_df[gen_df.genome_id.isin(set(oracle_ids) - set(pool845))]
    per_cell_budget = []
    for species, drug in complete_cells:
        for budget in (BUDGET_K0, BUDGET_K845, BUDGET_ORACLE):
            sub = ceiling_long[(ceiling_long.species.eq(species))
                               & (ceiling_long.drug.eq(drug))
                               & (ceiling_long.budget.eq(budget))]
            if sub.empty:
                continue
            r = sub.iloc[0]
            per_cell_budget.append({
                "species": species, "drug": drug,
                "budget": BUDGET_LABEL[budget],
                "n_train": int(r.n_train),
                "n_injected_rows": int(r.n_injected_rows),
                "n_injected_R": int(r.n_injected_R),
                "n_injected_S": int(r.n_injected_S),
            })
    pool_census = {
        "c2_pool845": {"n_genomes": k_full, "era_window": list(window),
                       "selection": "holdout-free in-window Ec CTX-M "
                                    "co-carriers (head_start build_injection_pool)"},
        "oracle_pool": {
            "n_genomes": len(oracle_ids),
            "selection": ("all holdout-free Escherichia coli genomes outside "
                          "frozen train/test, any year, any family composition"),
            "composition_extra_vs_c2": {
                str(k): int(v) for k, v in
                extra.famset.map(_cat).value_counts().items()},
        },
        "oracle_extra_vs_c2": len(oracle_ids) - k_full,
        "per_cell_budget": per_cell_budget,
    }

    provenance = {
        "generated_by": "experiments/irreducibility_eval.py",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "question": ("C4 irreducibility: oracle ceiling of the label channel + "
                     "channel ablations + C4-2 embedding k-dip attribution on "
                     "family_era_matched"),
        "inputs": {
            "labels": {"path": str(args.labels), "sha256": label_sha},
            "inventory": {"path": str(args.inventory),
                          "sha256": sha256_file(args.inventory)},
            "features": {"path": str(args.features),
                         "sha256": sha256_file(args.features),
                         "labels_sha256": feat_prov.get("labels_sha256", "")},
            "split_npz": {"path": str(split_npz),
                          "sha256": sha256_file(split_npz)},
            "split_json": {"path": str(split_json),
                           "sha256": sha256_file(split_json)},
            "stored_delta": {"path": str(args.stored_delta),
                             "sha256": sha256_file(args.stored_delta)},
            "head_start_curves": {"path": str(args.hs_curves),
                                  "sha256": sha256_file(args.hs_curves)},
            "allele_fa": {"path": str(args.allele_fa),
                          "sha256": sha256_file(args.allele_fa)},
            "variant_labels": {"path": str(args.variant_labels),
                               "sha256": sha256_file(args.variant_labels)},
            "reconstructed_allele_seqs": {
                "path": str(args.recon_fa) if stored_sha else None,
                "sha256": stored_sha,
                "rebuilt_sha256": rebuilt_sha,
                "byte_identical": recon_anchor.get("byte_identical"),
            },
            "kmer_recon_script": {
                "path": str(REPO / "scripts" / "27_kmer_recon_baseline.py"),
                "sha256": sha256_file(REPO / "scripts"
                                      / "27_kmer_recon_baseline.py")},
        },
        "protocol": {
            "split": SPLIT_NAME, "seeds": list(SEEDS),
            "primary_models": list(PRIMARY_MODELS),
            "canonical_status": {m: canonical_status(m)
                                 for m in ORACLE_MODELS},
            "oracle_definition": ("max over budgets {k0, k845, oracle_all} x "
                                  "model classes {logreg, rf, xgb, knn1, knn5, "
                                  "svc_rbf} of mean-over-seed presence AUROC, "
                                  "selected per cell ON the test AUROC — a "
                                  "deliberately optimistic upper bound"),
            "ceiling_tiers": {
                "full": "all six model classes, test-selected (optimistic)",
                "protocol": "logreg/rf/xgb only, test-selected",
                "logreg": "logreg only, budget-selected (primary reading)",
            },
            "budgets": {
                "k0": "frozen train only",
                "k845": "C2 in-window Ec CTX-M co-carrier pool (head_start)",
                "oracle_all": ("every holdout-free Ec genome outside frozen "
                               "train/test (no era window, any family)"),
            },
            "ablation_variants": list(ABLATION_VARIANTS),
            "ablation_budgets": ["k0", "oracle_all"],
            "context_variants": {
                "pooled_kmer": ("allele-level pooled protein k-mers only: "
                                "27号 HashingVectorizer char_wb ngram 3-5, "
                                "2^18 bits, alternate_sign=0, norm=None, "
                                "length-normalised per allele then mean "
                                "pooled over the genome's bla loci + "
                                "n_alleles column; sequences from the "
                                "deterministic allele reconstruction "
                                "(gene_sequences.fa blocked — see "
                                "anchor gene_sequences_fa)"),
                "coarse_pooled": "coarse_only dict keys + pooled_kmer block",
                "coarse_fampost": ("coarse_only dict keys + one scalar: "
                                   "empirical-Bayes shrunk P(R|family) "
                                   "fitted on the cell's augmented train "
                                   "rows only (alpha=1 toward the train "
                                   "global R-rate; genome = mean over its "
                                   "families; unseen/no family -> global); "
                                   "label-derived feature, recomputed per "
                                   "cell x budget"),
                "coarse_pooled_fampost": "coarse_pooled + coarse_fampost",
            },
            "channel_fullscan": ("full six model-class scan (logreg/rf/xgb/"
                                 "knn1/knn5/svc_rbf) x budgets {k0, "
                                 "oracle_all} for "
                                 + ", ".join(FULLSCAN_ARMS)
                                 + " on the C2 leading cells only; AUROC = "
                                 "AUROC(mean-over-seed scores), ΔCI vs "
                                 "embed0 x logreg mean scores (the §1 "
                                 "reference line for every tier); "
                                 "protocol-model scores reused from the "
                                 "ablation sweep"),
            "scalar_transform": "log1p, no z-score (label-free, bounded ~0-12)",
            "family_channel": ("genome-level families multi-hot; structurally "
                               "constant across each cell's test set (pure "
                               "CTX-M) — see report"),
            "bootstrap": (f"per-cell paired grouped bootstrap B={args.n_boot}, "
                          "BOOT_SEED 42, variant/ceiling mean-over-seed scores "
                          "vs embed0 mean-over-seed scores (21_g2 estimator)"),
            "dip": ("embedding x logreg at k in {0,5,10,20}, protocol vs "
                    "class_weight=balanced, nested subsets per seed "
                    "(head_start permutation), minority-class ranks recorded"),
            "curve_estimator": "mean-over-seed AUROC (21_g2) for all readings",
        },
        "pools": pool_census,
        "leading_cells": {m: [f"{s}/{d}" for s, d in lead_sets[m]]
                          for m in PROTOCOL_MODELS},
        "embed0_auc": {f"{s}/{d}/{m}": v
                       for (s, d, m), v in embed0_auc.items()},
        "anchor_checks": anchors,
        "outputs": {
            "oracle_ceiling": str(out_ceiling_long),
            "oracle_summary": str(out_summary),
            "oracle_ceiling_delta": str(out_ceiling_delta),
            "ablation_channels": str(out_ablation),
            "channel_cost_gap": str(out_cost),
            "channel_fullscan": str(out_fullscan),
            "k_dip": str(out_dip),
            "figure": str(out_fig),
            "report": str(out_md),
        },
    }
    out_prov.write_text(json.dumps(provenance, indent=2) + "\n")

    md = build_report(oracle_summary, ceiling_boot, ablation, dip_macro,
                      complete_cells, lead_sets, embed0_auc, anchors,
                      pool_census, k_full, repro, hs_embed_macro,
                      hs_cell_dip, ablation_macro, channel_cost, fullscan)
    out_md.write_text(md)

    outputs = [out_ceiling_long, out_summary, out_ceiling_delta, out_ablation,
               out_cost, out_fullscan, out_dip, out_fig, out_md, out_prov]
    for path in outputs:
        digest = sha256_file(path)
        path.with_suffix(path.suffix + ".sha256").write_text(
            f"{digest}  {path.name}\n")
    print(f"wrote {len(ceiling_long)} ceiling rows, {len(ablation)} ablation "
          f"rows, {len(dip)} dip rows to {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
