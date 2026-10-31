#!/usr/bin/env python
"""P0c: G3b WT-LR baseline + paired site-grouped bootstrap ΔCI (B=10,000).

Preregistered definitions restored from repo documents (verbatim quotes):

* ``docs/proposal.md`` stage 5 gate G3b —
  "决策门 G3b（KPC-2 有益集）：主判据 = KPC-2 定向进化有益集上，面板最优打分器
  AUROC 显著高于 one-hot 编码基线与同源（家族内 WT-LR）基线（分组 bootstrap
  CI 下界 > 0）。"
  The proposal gives NO operational definition of "WT-LR" beyond the phrase
  "同源（家族内 WT-LR）".

* ``docs/rerun_plan_2026-10-26.md`` §4 (P0c design, explicitly marked
  "建议口径，待确认") — WT-LR = sklearn LogisticRegression
  (class_weight=balanced) on WT-relative features (BLOSUM62(wt→mut), Grantham,
  Δcharge/Δhydropathy/Δvolume) + family-homology per-position WT
  frequency/entropy over KPC-family sequences
  (``data/processed/allele_seqs.fa`` KPC alleles + ``data/processed/
  bldb_mutations.csv`` KPC rows); predictions = OOF (GroupKFold grouped by
  sequential_pos, seeds 42/43/44 averaged); statistical unit = sequential_pos
  paired grouped bootstrap B=10,000; full PASS = esmc-6b ΔAUROC CI lower
  bound > 0 versus EACH of onehot_omega_loop / onehot_known_decision /
  wt_lr_family_homology.

Ambiguity declaration (this run's adopted interpretation; original documents
are NOT modified):

1. WT-LR is implemented exactly as the rerun_plan §4 suggested design. That
   design was never confirmed line-by-line by the user (docs/known_issues.md
   P0c), so every output row carries the definition tag
   "wt_lr_family_homology@rerun_plan_2026-10-26.md#4 (as-executed, unconfirmed)".
   A numerical "full PASS" here remains conditional on口径 confirmation.
2. Family alignment = the 14 KPC entries of allele_seqs.fa (positional
   alignment, sequential numbering). BLDB KPC rows (14 variant records in
   Ambler numbering) are inventoried in provenance but NOT used to synthesize
   extra sequences: the repo has no complete Ambler→sequential mapper
   (LOG 2026-10-15 blocked item 2), so synthesizing them would require guessing.
   Sequences with <95% identity to the KPC-2 WT over the overlap are excluded
   from the alignment QC (KPC-115/KPC-166 are frameshift-like, ~60% identity
   from pos 168) and recorded in provenance.
3. Grantham distance is computed from Grantham (1974) own formula and own
   components (AAindex GRAR740101/02/03, PMID 4843792):
   d² = τ(Δc)² + ρ(Δp)² + ν(Δv)², τ=1.833, ρ=0.1018, ν=0.000399
   (unscaled formula value is used as the feature; LR+StandardScaler is
   invariant to the global scale). Runtime cross-check against the Dabos et al.
   Fig. 5B source-data Grantham column (trajectory table grantham column):
   ≥90% of shared pairs must fall within ±10% of the median paper/formula
   ratio (observed ratio ≈ 50.8). The known paper-side outlier is I-T
   (Fig. 5B T92I=33 is inconsistent with the formula under any global scale);
   it is recorded in provenance, never "corrected" in any published table.
4. Δhydropathy = Kyte-Doolittle (1982) mut−wt; Δcharge = formal pH-7 charge
   mut−wt (D/E=−1, K/R=+1, H=+0.1, else 0); Δvolume = Grantham's own volume
   components (GRAR740103) mut−wt.
5. Labels = the 37-member beneficial set, taken from the three-way verified
   ``label`` columns of results/g3b_kpc2/*__kpc2_eval_detail.csv (zs_02 gold
   downstream) AND cross-checked against the unique Fig. 5B substitution set
   embedded in scripts/10_kpc2_directed_evolution.py (FIG5B). The raw gold
   CSV data/raw/kpc2/kpc2_directed_evolution.csv exists only on win4070 on
   this fleet; it is not required here.
6. Bootstrap = paired site-grouped resampling (all 19 substitutions of a
   sampled sequential_pos enter together); scorer and baseline share the same
   resample; single-class replicates are counted and skipped (rv01_prosst_g3b_ci
   口径), never averaged in as NaN.

Output: results/g3b_kpc2/g3b_wtlr_delta_ci_B10000.csv (+ .sha256) with 4
scorers × 3 baselines Δ rows, plus g3b_wtlr_delta_ci_provenance.json (+ .sha256).
Does not modify zs_02 products or any experiment-contract hyperparameter.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parents[1]
G3B_DIR = REPO / "results" / "g3b_kpc2"
ALLELE_FASTA = REPO / "data" / "processed" / "allele_seqs.fa"
BLDB_CSV = REPO / "data" / "processed" / "bldb_mutations.csv"
TRAJECTORY_CSV = REPO / "data" / "processed" / "kpc2_directed_evolution_trajectory.csv"
SCRIPT10 = REPO / "scripts" / "10_kpc2_directed_evolution.py"
OUT_CSV = G3B_DIR / "g3b_wtlr_delta_ci_B10000.csv"
OUT_PROV = G3B_DIR / "g3b_wtlr_delta_ci_provenance.json"

DETAIL_MODELS = ("esm2-650m", "esmc-600m", "esmc-6b")
SCORER_MODELS = ("esm2-650m", "esmc-600m", "esmc-6b", "prosst-2048")
BASELINES = ("onehot_omega_loop", "onehot_known_decision", "wt_lr_family_homology")
OMEGA_LOOP = (164, 182)  # class-A conventional sequential window (zs_02)
KNOWN_DECISION_SITES = (93, 168, 170, 178, 239, 272)
OOF_SEEDS = (42, 43, 44)
OOF_N_SPLITS = 5
FAMILY_MIN_IDENTITY = 0.95
GRANTHAM_MIN_PASS_FRAC = 0.90
WT_LR_DEFINITION_TAG = "wt_lr_family_homology@rerun_plan_2026-10-26.md#4 (as-executed, unconfirmed)"

# --- AAindex GRAR740101/02/03 (Grantham 1974, PMID 4843792) ------------------
_GRANTHAM_C = {
    "A": 0.00, "R": 0.65, "N": 1.33, "D": 1.38, "C": 2.75, "Q": 0.89, "E": 0.92,
    "G": 0.74, "H": 0.58, "I": 0.00, "L": 0.00, "K": 0.33, "M": 0.00, "F": 0.00,
    "P": 0.39, "S": 1.42, "T": 0.71, "W": 0.13, "Y": 0.20, "V": 0.00,
}
_GRANTHAM_P = {
    "A": 8.1, "R": 10.5, "N": 11.6, "D": 13.0, "C": 5.5, "Q": 10.5, "E": 12.3,
    "G": 9.0, "H": 10.4, "I": 5.2, "L": 4.9, "K": 11.3, "M": 5.7, "F": 5.2,
    "P": 8.0, "S": 9.2, "T": 8.6, "W": 5.4, "Y": 6.2, "V": 5.9,
}
_GRANTHAM_V = {
    "A": 31.0, "R": 124.0, "N": 56.0, "D": 54.0, "C": 55.0, "Q": 85.0, "E": 83.0,
    "G": 3.0, "H": 96.0, "I": 111.0, "L": 111.0, "K": 119.0, "M": 105.0, "F": 132.0,
    "P": 32.5, "S": 32.0, "T": 61.0, "W": 170.0, "Y": 136.0, "V": 84.0,
}
_GRANTHAM_TAU, _GRANTHAM_RHO, _GRANTHAM_NU = 1.833, 0.1018, 0.000399

# Kyte & Doolittle (1982) hydropathy index
_KD_HYDROPATHY = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
_FORMAL_CHARGE = {**{aa: 0.0 for aa in _GRANTHAM_C}, "D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.1}

FEATURE_COLUMNS = [
    "blosum62_wt_to_mut",
    "grantham_formula",
    "delta_charge",
    "delta_kd_hydropathy",
    "delta_grantham_volume",
    "family_freq_wt",
    "family_freq_mut",
    "family_entropy",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_mutant(mutant: str) -> tuple[str, int, str]:
    wt, pos, mut = mutant[0], int(mutant[1:-1]), mutant[-1]
    return wt, pos, mut


def grantham_distance(wt: str, mut: str) -> float:
    """Grantham (1974) d = sqrt(τΔc² + ρΔp² + νΔv²); unscaled formula value."""
    d2 = (
        _GRANTHAM_TAU * (_GRANTHAM_C[wt] - _GRANTHAM_C[mut]) ** 2
        + _GRANTHAM_RHO * (_GRANTHAM_P[wt] - _GRANTHAM_P[mut]) ** 2
        + _GRANTHAM_NU * (_GRANTHAM_V[wt] - _GRANTHAM_V[mut]) ** 2
    )
    return math.sqrt(d2)


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    header: str | None = None
    buf: list[str] = []
    for ln in path.read_text().splitlines():
        if ln.startswith(">"):
            if header is not None:
                seqs[header] = "".join(buf)
            header, buf = ln[1:].split()[0], []
        else:
            buf.append(ln.strip())
    if header is not None:
        seqs[header] = "".join(buf)
    return seqs


def qc_family_sequences(
    seqs: dict[str, str], wt_seq: str, min_identity: float = FAMILY_MIN_IDENTITY
) -> tuple[dict[str, str], list[dict[str, object]]]:
    """Keep KPC sequences with >=min_identity identity to WT over the overlap."""
    kept: dict[str, str] = {}
    rejected: list[dict[str, object]] = []
    for name, seq in sorted(seqs.items()):
        if not name.upper().startswith("KPC"):
            continue
        n = min(len(seq), len(wt_seq))
        if n == 0:
            rejected.append({"name": name, "reason": "empty"})
            continue
        ident = sum(seq[i] == wt_seq[i] for i in range(n)) / n
        if ident >= min_identity:
            kept[name] = seq
        else:
            rejected.append(
                {
                    "name": name,
                    "reason": f"identity {ident:.3f} < {min_identity} over overlap {n}",
                    "length": len(seq),
                }
            )
    return kept, rejected


def family_position_stats(
    family_seqs: dict[str, str], n_pos: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Per-position (freq over 20 aa) -> wt/mut lookup arrays + entropy (bits)."""
    aa_order = sorted(_GRANTHAM_C)
    aa_idx = {aa: i for i, aa in enumerate(aa_order)}
    counts = np.zeros((n_pos, 20), dtype=float)
    for seq in family_seqs.values():
        for pos0 in range(min(len(seq), n_pos)):
            aa = seq[pos0]
            if aa in aa_idx:
                counts[pos0, aa_idx[aa]] += 1.0
    totals = counts.sum(axis=1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        freq = np.where(totals > 0, counts / totals, 0.0)
    nz = freq > 0
    freq_safe = np.where(nz, freq, 1.0)  # avoid log2(0) in the masked sum
    entropy = -np.sum(np.where(nz, freq_safe * np.log2(freq_safe), 0.0), axis=1)
    return freq, np.array(aa_order), entropy


def _load_blosum62():
    """BLOSUM62 via biopython, lazy-loaded (AGENTS rule 4: Bio never top-level)."""
    from Bio.Align import substitution_matrices  # lazy per AGENTS rule 4

    return substitution_matrices.load("BLOSUM62")


def build_feature_matrix(df: pd.DataFrame, family_seqs: dict[str, str]) -> pd.DataFrame:
    """8-column WT-relative + family-homology feature matrix (rerun_plan §4)."""
    blosum = _load_blosum62()
    wt_by_pos = df.sort_values("sequential_pos").groupby("sequential_pos")["wt_aa"].first()
    n_pos = int(wt_by_pos.index.max())
    freq, aa_order, entropy = family_position_stats(family_seqs, n_pos)
    aa_pos = {aa: i for i, aa in enumerate(aa_order)}

    rows = []
    for r in df.itertuples(index=False):
        wt, mut = r.wt_aa, r.mut_aa
        p0 = int(r.sequential_pos) - 1
        rows.append(
            {
                "blosum62_wt_to_mut": float(blosum[wt][mut]),
                "grantham_formula": grantham_distance(wt, mut),
                "delta_charge": _FORMAL_CHARGE[mut] - _FORMAL_CHARGE[wt],
                "delta_kd_hydropathy": _KD_HYDROPATHY[mut] - _KD_HYDROPATHY[wt],
                "delta_grantham_volume": _GRANTHAM_V[mut] - _GRANTHAM_V[wt],
                "family_freq_wt": float(freq[p0, aa_pos[wt]]),
                "family_freq_mut": float(freq[p0, aa_pos[mut]]),
                "family_entropy": float(entropy[p0]),
            }
        )
    out = pd.DataFrame(rows, columns=FEATURE_COLUMNS)
    return out


def assert_both_classes(y: np.ndarray, context: str) -> None:
    n_pos = int(np.sum(y))
    if n_pos == 0 or n_pos == len(y):
        raise SystemExit(f"single-class slice ({context}): {n_pos}/{len(y)}")


def oof_wt_lr(
    X: np.ndarray, groups: np.ndarray, y: np.ndarray, seeds=OOF_SEEDS, n_splits: int = OOF_N_SPLITS
) -> np.ndarray:
    """Position-grouped OOF probabilities, averaged over GroupKFold seeds."""
    assert_both_classes(y, "full label vector")
    oof = np.zeros((len(seeds), len(y)), dtype=float)
    covered = np.zeros(len(y), dtype=bool)
    for si, seed in enumerate(seeds):
        gkf = GroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
        for train, test in gkf.split(X, y, groups):
            assert_both_classes(y[train], f"seed {seed} train")
            assert_both_classes(y[test], f"seed {seed} test")
            pipe = Pipeline(
                [
                    ("scaler", StandardScaler()),
                    (
                        "lr",
                        LogisticRegression(
                            class_weight="balanced", max_iter=5000, random_state=seed
                        ),
                    ),
                ]
            )
            pipe.fit(X[train], y[train])
            oof[si, test] = pipe.predict_proba(X[test])[:, 1]
            covered[test] = True
    if not covered.all():
        raise SystemExit("OOF coverage incomplete: some rows never predicted")
    return oof.mean(axis=0)


def grouped_bootstrap_deltas(
    y: np.ndarray,
    scorer_scores: dict[str, np.ndarray],
    baseline_scores: dict[str, np.ndarray],
    groups: np.ndarray,
    n_boot: int,
    seed: int,
) -> dict[tuple[str, str], dict[str, float]]:
    """Paired site-grouped bootstrap of ΔAUROC (scorer − baseline).

    One resample stream shared by all comparisons; single-class replicates
    counted and skipped for every comparison simultaneously.
    """
    uniq, inverse = np.unique(groups, return_inverse=True)
    pos_rows = [np.flatnonzero(inverse == i) for i in range(len(uniq))]
    rng = np.random.default_rng(seed)
    n_pos = len(uniq)
    names = list(scorer_scores) + list(baseline_scores)
    boots = {name: np.full(n_boot, np.nan) for name in names}
    n_degenerate = 0
    for b in range(n_boot):
        draw = rng.integers(0, n_pos, n_pos)
        idx = np.concatenate([pos_rows[d] for d in draw])
        yb = y[idx]
        if yb.sum() == 0 or yb.sum() == len(yb):
            n_degenerate += 1
            continue
        for name in names:
            scores = scorer_scores.get(name, baseline_scores.get(name))
            boots[name][b] = roc_auc_score(yb, scores[idx])

    results: dict[tuple[str, str], dict[str, float]] = {}
    for model in scorer_scores:
        for bl in baseline_scores:
            delta_boots = boots[model] - boots[bl]
            finite = delta_boots[np.isfinite(delta_boots)]
            n_valid = int(finite.size)
            if n_valid:
                lo, hi = (float(v) for v in np.percentile(finite, [2.5, 97.5]))
            else:
                lo, hi = float("nan"), float("nan")
            results[(model, bl)] = {
                "delta_hat": float(roc_auc_score(y, scorer_scores[model]) - roc_auc_score(y, baseline_scores[bl])),
                "ci95_lo": lo,
                "ci95_hi": hi,
                "n_boot_valid": n_valid,
                "n_boot_degenerate": n_degenerate,
            }
    return results


def load_verified_labels(g3b_dir: Path) -> pd.DataFrame:
    """Three-way verified label/one-hot columns from eval-detail CSVs."""
    details = {}
    for m in DETAIL_MODELS:
        p = g3b_dir / f"{m}__kpc2_eval_detail.csv"
        if not p.exists():
            raise SystemExit(f"missing {p}")
        details[m] = pd.read_csv(p)
    ref = details[DETAIL_MODELS[0]]
    for m in DETAIL_MODELS[1:]:
        d = details[m]
        if set(ref["mutant"]) != set(d["mutant"]):
            raise SystemExit(f"{m}: mutant universe differs from {DETAIL_MODELS[0]}")
        j = ref.merge(d, on="mutant", suffixes=("_ref", "_m"))
        for col in ("label", "in_omega_loop", "in_known_decision_region",
                    "sequential_pos", "wt_aa", "mut_aa"):
            if not (j[f"{col}_ref"].astype(str) == j[f"{col}_m"].astype(str)).all():
                raise SystemExit(f"{m}: column {col} disagrees with {DETAIL_MODELS[0]}")
    return ref


def load_fig5b_unique() -> set[str]:
    """Unique Fig. 5B substitution strings embedded in scripts/10 (source xlsx)."""
    spec = importlib.util.spec_from_file_location("kpc2_traj10", SCRIPT10)
    if spec is None or spec.loader is None:
        raise SystemExit(f"cannot import {SCRIPT10}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["kpc2_traj10"] = mod
    spec.loader.exec_module(mod)
    return {sub for sub, _gr, _rnd in mod.FIG5B}


def validate_onehot_definitions(df: pd.DataFrame) -> None:
    lo, hi = OMEGA_LOOP
    expect_omega = ((df["sequential_pos"] >= lo) & (df["sequential_pos"] <= hi)).astype(int)
    if not (df["in_omega_loop"].fillna(0).astype(int) == expect_omega).all():
        raise SystemExit("in_omega_loop column != sequential 164-182 window")
    expect_kd = df["sequential_pos"].isin(KNOWN_DECISION_SITES).astype(int)
    if not (df["in_known_decision_region"].fillna(0).astype(int) == expect_kd).all():
        raise SystemExit("in_known_decision_region column != known-decision sites")


def validate_grantham_against_trajectory(
    trajectory_path: Path, gold_mutants: set[str]
) -> dict[str, object]:
    """Cross-check formula Grantham vs Dabos Fig. 5B source-data column."""
    traj = pd.read_csv(trajectory_path)
    traj = traj[traj["mutation"] != "none"].copy()
    pairs: dict[frozenset[str], float] = {}
    for r in traj.itertuples(index=False):
        g = getattr(r, "grantham", None)
        if g is None or (isinstance(g, float) and math.isnan(g)) or g == "":
            continue
        key = frozenset({r.wt_aa, r.mut_aa})
        pairs[key] = float(g)
    ratios = []
    outliers = []
    for mut in sorted(gold_mutants):
        wt, _pos, mu = parse_mutant(mut)
        key = frozenset({wt, mu})
        if key not in pairs:
            continue
        d = grantham_distance(wt, mu)
        ratio = pairs[key] / d if d > 0 else float("nan")
        ratios.append((mut, ratio))
    if len(ratios) < 10:
        raise SystemExit("granitham cross-check: too few shared pairs with trajectory")
    vals = np.array([r for _m, r in ratios])
    med = float(np.median(vals))
    for mut, ratio in ratios:
        if abs(ratio - med) > 0.10 * med:
            outliers.append({"pair": mut, "paper": round(pairs[frozenset({parse_mutant(mut)[0], parse_mutant(mut)[2]})], 3),
                             "formula": round(grantham_distance(parse_mutant(mut)[0], parse_mutant(mut)[2]), 4),
                             "ratio": round(ratio, 3)})
    pass_frac = (len(ratios) - len(outliers)) / len(ratios)
    if pass_frac < GRANTHAM_MIN_PASS_FRAC:
        raise SystemExit(f"granitham cross-check failed: pass_frac={pass_frac:.3f} outliers={outliers}")
    return {
        "n_shared_pairs": len(ratios),
        "median_paper_over_formula_ratio": med,
        "n_outliers_gt_10pct": len(outliers),
        "outliers": outliers,
        "pass_frac": pass_frac,
    }


def evaluate(args: argparse.Namespace) -> tuple[pd.DataFrame, dict[str, object]]:
    g3b_dir = Path(args.g3b_dir)
    detail = load_verified_labels(g3b_dir)
    if len(detail) != 5567:
        raise SystemExit(f"expected n=5567 full-scan rows, got {len(detail)}")
    if detail["mutant"].duplicated().any():
        raise SystemExit("duplicate mutants in eval detail")
    validate_onehot_definitions(detail)
    for r in detail.itertuples(index=False):
        wt, _pos, mut = parse_mutant(r.mutant)
        if wt != r.wt_aa or mut != r.mut_aa:
            raise SystemExit(f"mutant string/cols mismatch: {r.mutant}")

    detail["label"] = detail["label"].astype(int)
    assert_both_classes(detail["label"].to_numpy(), "gold labels")
    n_beneficial = int(detail["label"].sum())
    if n_beneficial != 37:
        raise SystemExit(f"expected 37 beneficial, got {n_beneficial}")
    gold = set(detail.loc[detail["label"] == 1, "mutant"])
    fig5b = load_fig5b_unique()
    if gold != fig5b:
        raise SystemExit(
            f"gold != FIG5B unique: missing={sorted(fig5b - gold)} extra={sorted(gold - fig5b)}"
        )

    # family alignment QC
    all_seqs = read_fasta(Path(args.allele_fasta))
    wt_seq = (
        detail.sort_values("sequential_pos").groupby("sequential_pos")["wt_aa"].first().tolist()
    )
    wt_seq = "".join(wt_seq)
    if len(wt_seq) != 293:
        raise SystemExit(f"expected WT length 293, got {len(wt_seq)}")
    family_seqs, family_rejected = qc_family_sequences(all_seqs, wt_seq)
    if len(family_seqs) < 10:
        raise SystemExit(f"too few KPC sequences pass QC: kept={len(family_seqs)}")
    if "KPC-2" not in family_seqs:
        raise SystemExit("KPC-2 reference missing from QC-passed family alignment")

    bldb_note = "not used for sequence synthesis (Ambler numbering; no in-repo mapper)"
    if Path(args.bldb_csv).exists():
        bldb = pd.read_csv(args.bldb_csv)
        n_kpc_rows = int((bldb["family"] == "KPC").sum()) if "family" in bldb else 0
    else:
        n_kpc_rows = -1

    grantham_check = validate_grantham_against_trajectory(
        Path(args.trajectory_csv), gold
    )

    # features + WT-LR OOF
    X_df = build_feature_matrix(detail, family_seqs)
    if X_df.isna().any().any():
        raise SystemExit("NaN in feature matrix")
    X = X_df.to_numpy(dtype=float)
    groups = detail["sequential_pos"].to_numpy()
    y = detail["label"].to_numpy(dtype=int)
    oof = oof_wt_lr(X, groups, y)
    wt_lr_auc = float(roc_auc_score(y, oof))

    # scorers (join prosst universe fail-closed)
    scorer_scores: dict[str, np.ndarray] = {}
    for m in SCORER_MODELS:
        scan = pd.read_csv(g3b_dir / f"{m}__kpc2_full_scan.csv")
        if len(scan) != len(detail) or scan["mutant"].duplicated().any():
            raise SystemExit(f"{m}: scan universe is not exactly the 5567 detail rows")
        merged = detail[["mutant"]].merge(
            scan[["mutant", "dllr"]], on="mutant", how="inner", validate="one_to_one"
        )
        if len(merged) != len(detail):
            raise SystemExit(f"{m}: scan join not 1:1 over the 5567 universe")
        scorer_scores[m] = merged["dllr"].to_numpy(dtype=float)

    baseline_scores = {
        "onehot_omega_loop": detail["in_omega_loop"].fillna(0).to_numpy().astype(float),
        "onehot_known_decision": detail["in_known_decision_region"]
        .fillna(0)
        .to_numpy()
        .astype(float),
        "wt_lr_family_homology": oof,
    }
    baseline_abs = {k: float(roc_auc_score(y, v)) for k, v in baseline_scores.items()}

    deltas = grouped_bootstrap_deltas(
        y, scorer_scores, baseline_scores, groups, args.n_boot, args.seed
    )

    rows = []
    for model in SCORER_MODELS:
        for bl in BASELINES:
            d = deltas[(model, bl)]
            rows.append(
                {
                    "model": model,
                    "baseline": bl,
                    "baseline_definition_tag": (
                        WT_LR_DEFINITION_TAG if bl == "wt_lr_family_homology" else bl
                    ),
                    "auroc_scorer": float(roc_auc_score(y, scorer_scores[model])),
                    "auroc_baseline": baseline_abs[bl],
                    "delta_hat": d["delta_hat"],
                    "ci95_lo": d["ci95_lo"],
                    "ci95_hi": d["ci95_hi"],
                    "delta_ci_lo_gt_0": bool(
                        np.isfinite(d["ci95_lo"]) and d["ci95_lo"] > 0
                    ),
                    "n_total": int(len(y)),
                    "n_beneficial": n_beneficial,
                    "n_boot": int(args.n_boot),
                    "n_boot_valid": d["n_boot_valid"],
                    "n_boot_degenerate": d["n_boot_degenerate"],
                    "bootstrap_unit": "sequential_pos_grouped",
                    "bootstrap_seed": int(args.seed),
                }
            )
    table = pd.DataFrame(rows)

    inputs = {
        str(g3b_dir / f"{m}__kpc2_eval_detail.csv"): sha256_file(
            g3b_dir / f"{m}__kpc2_eval_detail.csv"
        )
        for m in DETAIL_MODELS
    }
    for m in SCORER_MODELS:
        p = g3b_dir / f"{m}__kpc2_full_scan.csv"
        inputs[str(p)] = sha256_file(p)
    inputs[str(args.allele_fasta)] = sha256_file(args.allele_fasta)
    inputs[str(args.trajectory_csv)] = sha256_file(args.trajectory_csv)
    inputs[str(SCRIPT10)] = sha256_file(SCRIPT10)

    b6b = table[(table["model"] == "esmc-6b")]
    full_pass = bool(b6b["delta_ci_lo_gt_0"].all())
    verdict = {
        "esmc6b_delta_ci_lo_gt_0_per_baseline": {
            r["baseline"]: bool(r["delta_ci_lo_gt_0"]) for _, r in b6b.iterrows()
        },
        "g3b_full_prereg_pass_under_adopted_definition": full_pass,
        "caveat": (
            "WT-LR operational definition is the rerun_plan §4 suggested design "
            "(docs/known_issues.md P0c: 口径未逐行确认); a True flag remains "
            "conditional on口径 confirmation and does not by itself upgrade any "
            "document status."
        ),
    }
    provenance = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "script": str(Path(__file__).resolve()),
        "n_boot": int(args.n_boot),
        "bootstrap_seed": int(args.seed),
        "bootstrap_unit": "sequential_pos_grouped (paired; single-class replicates skipped+counted)",
        "n_total": int(len(y)),
        "n_beneficial": n_beneficial,
        "label_source": (
            "three-way verified eval_detail label columns; gold == unique Fig.5B "
            "set embedded in scripts/10_kpc2_directed_evolution.py"
        ),
        "features": FEATURE_COLUMNS,
        "feature_sources": {
            "blosum62": "Bio.Align.substitution_matrices BLOSUM62",
            "grantham_formula": (
                "Grantham 1974 formula + AAindex GRAR740101/02/03 components "
                "(PMID 4843792); unscaled d used (LR+StandardScaler scale-invariant)"
            ),
            "delta_kd_hydropathy": "Kyte-Doolittle 1982 mut-wt",
            "delta_charge": "formal pH-7 charge mut-wt (D/E=-1,K/R=+1,H=+0.1)",
            "delta_grantham_volume": "GRAR740103 volume mut-wt",
            "family_homology": (
                "per-position AA frequency + Shannon entropy (bits) over "
                "QC-passed KPC alleles from allele_seqs.fa"
            ),
        },
        "family_alignment": {
            "n_kpc_input": int(sum(1 for k in all_seqs if k.upper().startswith("KPC"))),
            "n_kept": len(family_seqs),
            "kept": sorted(family_seqs),
            "rejected": family_rejected,
            "bldb_kpc_rows_seen": n_kpc_rows,
            "bldb_usage": bldb_note,
        },
        "grantham_validation_vs_fig5b": grantham_check,
        "wt_lr": {
            "estimator": "sklearn LogisticRegression(class_weight=balanced, max_iter=5000, lbfgs)",
            "scaling": "StandardScaler fit per train fold",
            "cv": f"GroupKFold(n_splits={OOF_N_SPLITS}, shuffle=True) by sequential_pos, seeds {OOF_SEEDS}, OOF proba mean",
            "oof_auroc": wt_lr_auc,
            "definition_tag": WT_LR_DEFINITION_TAG,
        },
        "baseline_absolute_auroc": baseline_abs,
        "interpretation_declaration": (
            "WT-LR = rerun_plan_2026-10-26.md §4 suggested design, as-executed; "
            "proposal.md defines G3b only as 'one-hot 编码基线与同源（家族内 WT-LR）' "
            "with no operational detail. Original documents unmodified."
        ),
        "software": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pandas": pd.__version__,
        },
        "inputs_sha256": inputs,
        "verdict": verdict,
    }
    return table, provenance


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--n-boot", type=int, default=10_000)
    p.add_argument("--seed", type=int, default=20_261_015)
    p.add_argument("--g3b-dir", default=str(G3B_DIR))
    p.add_argument("--allele-fasta", default=str(ALLELE_FASTA))
    p.add_argument("--bldb-csv", default=str(BLDB_CSV))
    p.add_argument("--trajectory-csv", default=str(TRAJECTORY_CSV))
    p.add_argument("--out-csv", default=str(OUT_CSV))
    p.add_argument("--out-prov", default=str(OUT_PROV))
    args = p.parse_args()

    import sklearn

    table, provenance = evaluate(args)
    provenance["software"]["scikit_learn"] = sklearn.__version__

    out_csv = Path(args.out_csv)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(out_csv, index=False)
    digest = sha256_file(out_csv)
    out_csv.with_name(out_csv.stem + ".sha256").write_text(f"{digest}  {out_csv.name}\n")

    out_prov = Path(args.out_prov)
    out_prov.write_text(json.dumps(provenance, indent=2, ensure_ascii=False) + "\n")
    prov_digest = sha256_file(out_prov)
    out_prov.with_name(out_prov.stem + ".sha256").write_text(
        f"{prov_digest}  {out_prov.name}\n"
    )

    print("=== G3b WT-LR ΔCI (paired site-grouped bootstrap) ===", flush=True)
    print(table.to_string(index=False), flush=True)
    v = provenance["verdict"]
    print("--- verdict ---", flush=True)
    print(json.dumps(v, indent=2, ensure_ascii=False), flush=True)
    print(f"wrote {out_csv} (+ .sha256) sha256={digest}", flush=True)
    print(f"wrote {out_prov} (+ .sha256)", flush=True)


if __name__ == "__main__":
    main()
