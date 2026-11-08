#!/usr/bin/env python3
"""Research-D2: alternative zero-shot allele scoring schemes (v2 scorer suite).

Builds on the zs_06 joint masked-marginal contract (fusion_01 jobs references,
zs_01 scorer math) with four upgrade axes on the same 92 family-split needed
alleles:

  indep   independent marginal on the jobs family-WT reference:
          d = logP(mut | ref@pos masked) − logP(wt | ref@pos masked)
          (both terms on the reference background; no allele forwards)
  gnn     independent marginal with a global nearest-neighbour reference
          (nearest same-length allele among the full 354 library; falls back
          to the jobs ref_allele when no same-length partner exists)
  cons    independent marginal with a per-family consensus reference
          (column-majority consensus over same-length family members of the
          full library; cross-family consensus is ill-defined, so "global
          consensus" is realised per family; length mismatch -> jobs fallback)
  For gnn/cons on a same-length swapped reference the scored positions are the
  raw indices where allele and reference differ, and wt is the residue actually
  carried by the swapped reference (d = Σ_i logP(allele[i]|mask_i, ref) −
  logP(ref[i]|mask_i, ref)); fallbacks to the jobs reference reuse the
  alignment substitutions (ref_pos rule) with fail-closed residue checks.
  demb    Δembedding projection: (emb(allele) − emb(family WT)) · ŵ / ||ŵ||,
          ŵ = mean(emb) over train-side resistant alleles − mean over
          sensitive alleles, learned per drug from family-split E. coli
          TRAIN genomes only (allele label = majority SIR among train
          carriers; never sees test labels)
  ens     OOF-weighted ensemble: per drug, L2 logistic regression on
          train-genome per-scheme mean z-scores; allele score = Σ w_k z_k(a)
          (intercept dropped — allele tables carry a zero-centred score)

Subcommands (all write sha256 sidecars; existing non-empty outputs are
skipped unless --force):
  refs       ref-plan (global NN + per-family consensus) — CPU only
  marginal   indep/gnn/cons tables for one pLM (shared (ref_seq, pos) cache)
  embed2     esm2-650m mean-pooled allele embeddings (esmc-600m reuses the
             existing results/embeddings/esmc600m_allele.npz cache)
  demb       per-drug Δembedding allele tables from one embedding npz
  ensemble   per-drug OOF ensemble tables + weights report
  manifest   scan the scores dir (+ joint extras) into a zs_09 manifest
  self-check pure-logic synthetic checks (subprocess-testable, no artifacts)

Every allele table uses the zs_06 column contract required downstream:
  allele, gene_family, dllr  (plus scheme/model/method provenance columns).
dllr is the scheme score (not always a log-odds; see method column).

Heavy deps (torch/transformers) load only inside scorer builders so the
refs/demb/ensemble/manifest logic stays importable without them (AGENTS rule
4 lazy idiom). Usage (repo root): .venv/bin/python scripts/zs_08_alt_allele_scores.py
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import read_fasta, sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_JOBS = REPO / "results" / "fusion_features" / "allele_dllr_jobs.csv"
DEFAULT_FASTA = REPO / "data" / "processed" / "allele_seqs.fa"
DEFAULT_LABELS = REPO / "data" / "processed" / "audit_v3" / "labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data" / "processed" / "splits"
DEFAULT_INVENTORY = REPO / "data" / "processed" / "audit_v3" / "gene_inventory.csv"
DEFAULT_NEEDED = REPO / "results" / "zs_rescue" / "needed_alleles.csv"
DEFAULT_V2 = REPO / "results" / "zs_rescue_v2"
DEFAULT_REF_PLAN = DEFAULT_V2 / "ref_plan.csv"
DEFAULT_CONS_FASTA = DEFAULT_V2 / "consensus_family.fa"
DEFAULT_SCORES = DEFAULT_V2 / "scores"
DEFAULT_ESMC600M_EMB = REPO / "results" / "embeddings" / "esmc600m_allele.npz"
DEFAULT_ESM2_EMB = DEFAULT_V2 / "esm2650m_allele.npz"
ESM_REPO = Path.home() / "esm"

SPECIES = "Escherichia coli"
SPLIT = "family"
BLA_PREFIX = "bla"
PROMOTER_MARK = "p_"
MODEL_CHOICES = ("esmc-6b", "esm2-650m", "esmc-600m")
MARGINAL_SCHEMES = ("indep", "gnn", "cons")
CHECKPOINT_EVERY = 1
AA20 = list("ACDEFGHIKLMNPQRSTVWY")
METHODS = {
    "indep": "independent_marginal_family_wt_ref",
    "gnn": "independent_marginal_global_nn_ref",
    "cons": "independent_marginal_family_consensus_ref",
}


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def allele_id(gene_symbol: object) -> str | None:
    sym = str(gene_symbol if gene_symbol is not None else "").strip()
    if not sym.startswith(BLA_PREFIX) or PROMOTER_MARK in sym or len(sym) == len(BLA_PREFIX):
        return None
    return sym[len(BLA_PREFIX):]


def drug_slug(drug: str) -> str:
    return drug.replace("/", "-").replace(" ", "_")


def _check_sidecar(path: Path) -> None:
    # accept both repo conventions: "name.sha256" (replace, zs_06/fusion) and
    # "name.csv.sha256" (append, zs_08 outputs); the hash itself always gates
    candidates = [
        path.with_suffix(path.suffix + ".sha256"),
        path.with_suffix(".sha256"),
    ]
    side = next((c for c in candidates if c.is_file()), None)
    if side is None:
        raise SystemExit(f"missing sha256 sidecar for {path}")
    want = side.read_text().split()[0]
    got = sha256_file(path)
    if want != got:
        raise SystemExit(f"sha256 mismatch for {path.name}: {got} != {want}")


def _write_atomic(frame: pd.DataFrame, path: Path) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    frame.to_csv(tmp, index=False)
    tmp.rename(path)


def _write_csv(frame: pd.DataFrame, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    _write_atomic(frame, path)
    path.with_suffix(path.suffix + ".sha256").write_text(
        f"{sha256_file(path)}  {path.name}\n"
    )
    return path


def _write_provenance(path: Path, payload: dict) -> None:
    prov_path = path.with_suffix(".provenance.json")
    prov_path.write_text(json.dumps(payload, indent=2, default=str) + "\n")
    prov_path.with_suffix(".json.sha256").write_text(
        f"{sha256_file(prov_path)}  {prov_path.name}\n"
    )


def _outputs_done(paths: list[Path], force: bool) -> bool:
    if force:
        return False
    for p in paths:
        if not (p.is_file() and p.stat().st_size > 0):
            return False
        try:
            _check_sidecar(p)
        except SystemExit:
            return False
    return True


# ---------------------------------------------------------------------------
# Pure logic: reference plan (global NN + per-family consensus)
# ---------------------------------------------------------------------------


def same_length_identity(a: str, b: str) -> float | None:
    """Ungapped identity; None when lengths differ."""
    if len(a) != len(b) or not a:
        return None
    matches = sum(1 for x, y in zip(a, b) if x == y)
    return matches / len(a)


def global_nn(allele: str, seqs: dict[str, str], candidates: list[str]) -> tuple[str, float] | None:
    """Nearest same-length candidate by identity; ties -> lexicographic id."""
    best: tuple[str, float] | None = None
    for cand in sorted(candidates):
        if cand == allele:
            continue
        ident = same_length_identity(seqs[allele], seqs[cand])
        if ident is None:
            continue
        if best is None or ident > best[1] + 1e-12 or (
            abs(ident - best[1]) <= 1e-12 and cand < best[0]
        ):
            best = (cand, ident)
    return best


def family_consensus(members: list[str], seqs: dict[str, str]) -> tuple[str, int] | None:
    """Column-majority consensus over same-length members (ties -> 'A' order).

    Members of differing length are dropped to the majority length cohort;
    None when the family has no members.
    """
    if not members:
        return None
    lengths = [len(seqs[m]) for m in members]
    counts: dict[int, int] = {}
    for L in lengths:
        counts[L] = counts.get(L, 0) + 1
    # majority length; tie -> shorter length (deterministic)
    maj_len = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
    cohort = [m for m in members if len(seqs[m]) == maj_len]
    consensus = []
    for pos in range(maj_len):
        votes: dict[str, int] = {}
        for m in cohort:
            aa = seqs[m][pos]
            votes[aa] = votes.get(aa, 0) + 1
        consensus.append(sorted(votes.items(), key=lambda kv: (-kv[1], kv[0]))[0][0])
    return "".join(consensus), len(cohort)


def build_ref_plan(
    needed: pd.DataFrame, jobs: pd.DataFrame, seqs: dict[str, str],
    min_gnn_identity: float = 0.90,
) -> pd.DataFrame:
    """One row per needed allele: family-WT / global-NN / consensus refs.

    A global-NN candidate below min_gnn_identity (the jobs-contract reference
    acceptance bar) is recorded but flagged gnn_fallback=1 so scoring falls
    back to the jobs reference — an 8%-identity "nearest" is not a WT proxy.
    """
    full_fam = dict(zip(jobs.allele, jobs.gene_family))
    rows = []
    for rec in needed.sort_values(["gene_family", "allele"]).to_dict("records"):
        allele = rec["allele"]
        fam = rec["gene_family"]
        if allele not in seqs:
            raise SystemExit(f"needed allele absent from fasta: {allele}")
        fam_members = [a for a, f in full_fam.items() if f == fam and a in seqs]
        nn = global_nn(allele, seqs, list(seqs))
        cons = family_consensus(fam_members, seqs)
        cons_seq = cons[0] if cons else None
        cons_ok = cons_seq is not None and len(cons_seq) == len(seqs[allele])
        gnn_ok = nn is not None and nn[1] >= min_gnn_identity
        rows.append({
            "allele": allele,
            "gene_family": fam,
            "wt_allele": rec["wt_allele"],
            "jobs_ref_allele": rec["ref_allele"],
            "jobs_ref_rule": rec["ref_rule"],
            "gnn_allele": nn[0] if nn else "",
            "gnn_identity": nn[1] if nn else np.nan,
            "gnn_min_identity": min_gnn_identity,
            "gnn_fallback": int(not gnn_ok),
            "consensus_length": len(cons_seq) if cons_seq else -1,
            "consensus_n_members": cons[1] if cons else 0,
            "cons_fallback": int(not cons_ok),
            "allele_length": len(seqs[allele]),
        })
    return pd.DataFrame(rows)


def scheme_ref_choice(row: dict, scheme: str) -> tuple[str, str, str]:
    """(ref_kind, ref_id, position_rule) for one allele x scheme.

    ref_kind: 'allele' -> ref sequence is fasta[ref_id]; position_rule
    'ref_pos' uses the jobs alignment coordinate on the jobs reference,
    'mut_pos' uses the allele coordinate (valid on any same-length ref).
    """
    if scheme == "indep":
        return "allele", str(row["jobs_ref_allele"]), "ref_pos"
    if scheme == "gnn":
        if int(row["gnn_fallback"]) == 0:
            return "allele", str(row["gnn_allele"]), "mut_pos"
        return "allele", str(row["jobs_ref_allele"]), "ref_pos"
    if scheme == "cons":
        if int(row["cons_fallback"]) == 0:
            return "consensus", str(row["gene_family"]), "mut_pos"
        return "allele", str(row["jobs_ref_allele"]), "ref_pos"
    raise ValueError(scheme)


# ---------------------------------------------------------------------------
# Pure logic: z-scoring + ensemble weights
# ---------------------------------------------------------------------------


def zscore_params(values: np.ndarray) -> tuple[float, float]:
    mu = float(np.mean(values))
    sigma = float(np.std(values))
    return mu, sigma


def apply_z(values: np.ndarray, mu: float, sigma: float) -> np.ndarray:
    if sigma <= 0:
        return np.zeros_like(values, dtype=np.float64)
    return (values - mu) / sigma


def fit_ensemble_weights(
    feats: np.ndarray, y: np.ndarray, n_folds: int = 5, seed: int = 42
) -> dict:
    """L2 logistic ensemble weights + stratified OOF AUROC (train side only)."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    from sklearn.model_selection import StratifiedKFold

    if len(np.unique(y)) < 2:
        raise SystemExit("ensemble needs both classes in train labels")
    oof = np.full(len(y), np.nan)
    n_folds_eff = max(2, min(n_folds, int(np.bincount(y.astype(int)).min())))
    if n_folds_eff >= 2:
        splitter = StratifiedKFold(n_splits=n_folds_eff, shuffle=True, random_state=seed)
        for tr_idx, va_idx in splitter.split(feats, y):
            clf = LogisticRegression(C=1.0, max_iter=2000)
            clf.fit(feats[tr_idx], y[tr_idx])
            oof[va_idx] = clf.predict_proba(feats[va_idx])[:, 1]
    clf = LogisticRegression(C=1.0, max_iter=2000)
    clf.fit(feats, y)
    oof_auc = float(roc_auc_score(y, oof)) if np.isfinite(oof).all() else np.nan
    return {
        "coef": [float(c) for c in clf.coef_[0]],
        "intercept": float(clf.intercept_[0]),
        "oof_auroc": oof_auc,
        "n_folds": int(n_folds_eff),
    }


# ---------------------------------------------------------------------------
# refs subcommand
# ---------------------------------------------------------------------------


def cmd_refs(args) -> int:
    _check_sidecar(args.needed)
    _check_sidecar(args.jobs)
    needed = pd.read_csv(args.needed, dtype=str, keep_default_na=False)
    jobs = pd.read_csv(args.jobs, dtype=str, keep_default_na=False)
    if set(needed.allele) - set(jobs.allele):
        missing = sorted(set(needed.allele) - set(jobs.allele))
        raise SystemExit(f"needed alleles missing from jobs: {missing[:5]}")
    seqs = read_fasta(Path(args.fasta))
    plan = build_ref_plan(needed, jobs, seqs, min_gnn_identity=args.min_gnn_identity)

    # consensus sequences for the families actually needed
    full_fam = dict(zip(jobs.allele, jobs.gene_family))
    fam_lines = []
    for fam in sorted(plan.gene_family.unique()):
        members = [a for a, f in full_fam.items() if f == fam and a in seqs]
        cons = family_consensus(members, seqs)
        if cons is None:
            raise SystemExit(f"no consensus for family {fam}")
        fam_lines.append(f">CONS-{fam}\n{cons[0]}")
    cons_path = Path(args.cons_fasta)
    cons_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = cons_path.with_suffix(".fa.tmp")
    tmp.write_text("\n".join(fam_lines) + "\n")
    tmp.rename(cons_path)
    cons_path.with_suffix(".fa.sha256").write_text(
        f"{sha256_file(cons_path)}  {cons_path.name}\n"
    )

    out = _write_csv(plan, Path(args.out))
    _write_provenance(out, {
        "task": "refs",
        "needed": str(args.needed), "needed_sha256": sha256_file(args.needed),
        "jobs": str(args.jobs), "jobs_sha256": sha256_file(args.jobs),
        "fasta": str(args.fasta), "fasta_sha256": sha256_file(args.fasta),
        "consensus_fasta": str(cons_path),
        "consensus_sha256": sha256_file(cons_path),
        "n_alleles": int(len(plan)),
        "n_gnn_fallback": int(plan.gnn_fallback.sum()),
        "n_cons_fallback": int(plan.cons_fallback.sum()),
        "min_gnn_identity": float(args.min_gnn_identity),
        "machine": platform.node(), "python": sys.version.split()[0],
    })
    print(
        f"[refs] {len(plan)} alleles; gnn_fallback={int(plan.gnn_fallback.sum())}, "
        f"cons_fallback={int(plan.cons_fallback.sum())} -> {out}"
    )
    return 0


# ---------------------------------------------------------------------------
# marginal subcommand
# ---------------------------------------------------------------------------


def build_scorer(model_name: str, device: str, dtype_name: str):
    zs01 = load_script("amr_zs01", REPO / "scripts" / "zs_01_masked_marginal.py")
    if model_name not in MODEL_CHOICES:
        raise SystemExit(f"unknown model {model_name}")
    dtype = None
    if dtype_name != "bfloat16":
        import torch

        dtype = torch.float32 if dtype_name == "float32" else None
        if dtype is None:
            raise SystemExit(f"unknown dtype {dtype_name}")
    if model_name == "esmc-600m":
        return zs01.EsmcScorer(model_name, device=device, dtype=dtype)
    if model_name == "esmc-6b":
        return zs01.EsmcScorer(model_name, device=device, dtype=dtype)
    return zs01.Esm2Scorer(model_name, device=device, dtype=dtype)


def cmd_marginal(args) -> int:
    for p, label in ((args.needed, "needed"), (args.jobs, "jobs"), (args.ref_plan, "ref-plan")):
        path = Path(p)
        if not path.is_file():
            raise SystemExit(f"{label} table missing: {path}")
        _check_sidecar(path)
    needed = pd.read_csv(args.needed, dtype=str, keep_default_na=False)
    jobs = pd.read_csv(args.jobs, dtype=str, keep_default_na=False)
    plan = pd.read_csv(args.ref_plan, dtype=str, keep_default_na=False)
    if set(plan.allele) != set(needed.allele):
        raise SystemExit("ref-plan allele set != needed allele set")
    if set(needed.allele) - set(jobs.allele):
        raise SystemExit("needed alleles missing from jobs")
    seqs = read_fasta(Path(args.fasta))
    cons = read_fasta(Path(args.cons_fasta))
    for allele in set(needed.allele) | set(jobs.ref_allele):
        if allele not in seqs:
            raise SystemExit(f"allele absent from fasta: {allele}")
    for fam in set(plan.gene_family):
        if f"CONS-{fam}" not in cons:
            raise SystemExit(f"consensus sequence missing for family {fam}")

    out_dir = Path(args.out_dir)
    out_paths = [out_dir / f"allele_score_{s}_{args.model}.csv" for s in MARGINAL_SCHEMES]
    mut_path = out_dir / f"allele_score_marginal_{args.model}_mutations.csv"
    if _outputs_done(out_paths, args.force):
        print(f"[skip] {out_dir}/allele_score_*_{args.model}.csv exist", flush=True)
        return 0

    # Fail-closed residue checks on every substitution (zs_06 contract).
    jobs_sub = jobs[jobs.allele.isin(set(needed.allele))]
    plan_by_allele = plan.set_index("allele").to_dict("index")
    for rec in jobs_sub.to_dict("records"):
        subs = json.loads(rec["subs"]) if rec["subs"] else []
        ref_seq = seqs[rec["ref_allele"]]
        alt_seq = seqs[rec["allele"]]
        for sub in subs:
            if ref_seq[sub["ref_pos"] - 1] != sub["wt"]:
                raise SystemExit(f"{rec['allele']}: ref residue mismatch at {sub['ref_pos']}")
            if alt_seq[sub["mut_pos"] - 1] != sub["mut"]:
                raise SystemExit(f"{rec['allele']}: allele residue mismatch at {sub['mut_pos']}")

    partial = out_dir / f"allele_score_marginal_{args.model}.csv.partial"
    partial_mut = mut_path.with_suffix(".csv.partial")
    rows: list[dict] = []
    mut_rows: list[dict] = []
    done_keys: set[tuple[str, str]] = set()
    if partial.exists() and partial.stat().st_size > 0 and not args.force:
        prev = pd.read_csv(partial, dtype=str, keep_default_na=False)
        rows = prev.to_dict("records")
        done_keys = {(r["allele"], r["scheme"]) for r in rows}
        if partial_mut.exists() and partial_mut.stat().st_size > 0:
            mut_rows = pd.read_csv(partial_mut, dtype=str, keep_default_na=False).to_dict("records")
        print(f"[resume] {len(rows)} allele-scheme rows from {partial.name}", flush=True)

    t_load = time.time()
    scorer = build_scorer(args.model, args.device, args.dtype)
    print(f"[{args.model}] scorer ready on {args.device} ({time.time() - t_load:.1f}s)", flush=True)

    cache: dict[tuple[str, int], object] = {}

    def logp(seq_key: str, seq: str, pos: int):
        key = (seq_key, pos)
        if key not in cache:
            cache[key] = scorer.log_probs_at_masked_positions(seq, [pos])[pos]
        return cache[key]

    def ref_seq_for(kind: str, ref_id: str) -> str:
        return cons[f"CONS-{ref_id}"] if kind == "consensus" else seqs[ref_id]

    todo = jobs_sub.sort_values(["gene_family", "allele"]).to_dict("records")
    t0 = time.time()
    for i, rec in enumerate(todo, 1):
        allele = rec["allele"]
        subs = json.loads(rec["subs"]) if rec["subs"] else []
        plan_row = plan_by_allele[allele]
        for scheme in MARGINAL_SCHEMES:
            if (allele, scheme) in done_keys:
                continue
            kind, ref_id, pos_rule = scheme_ref_choice(plan_row, scheme)
            rseq = ref_seq_for(kind, ref_id)
            alt_seq = seqs[allele]
            if pos_rule == "ref_pos":
                # jobs reference (may differ in length): alignment substitutions;
                # residue checks against rseq/allele already ran fail-closed above
                pairs = [
                    (int(s["ref_pos"]), int(s["mut_pos"]), s["wt"], s["mut"])
                    for s in subs
                ]
            else:
                # same-length swapped reference: independent marginal over every
                # index where allele and reference differ (colinear coordinates),
                # so wt is the residue actually carried by the swapped reference
                if len(rseq) != len(alt_seq):
                    raise SystemExit(
                        f"{allele}/{scheme}: ref length mismatch "
                        f"L={len(rseq)} vs allele L={len(alt_seq)}"
                    )
                pairs = [
                    (i, i, rseq[i - 1], alt_seq[i - 1])
                    for i in range(1, len(rseq) + 1)
                    if rseq[i - 1] != alt_seq[i - 1]
                ]
            total = 0.0
            n_scored = 0
            for pos, mut_pos, wt_aa, mut_aa in pairs:
                if pos < 1 or pos > len(rseq):
                    raise SystemExit(f"{allele}/{scheme}: pos {pos} out of range L={len(rseq)}")
                lp = logp(f"{kind}:{ref_id}", rseq, pos)
                d = float(lp[scorer.aa_to_id[mut_aa]] - lp[scorer.aa_to_id[wt_aa]])
                if not np.isfinite(d):
                    raise SystemExit(f"{allele}/{scheme}: non-finite dllr at {pos}")
                total += d
                n_scored += 1
                mut_rows.append({
                    "allele": allele, "scheme": scheme, "ref_kind": kind,
                    "ref_id": ref_id, "pos_rule": pos_rule,
                    "ref_pos": pos, "mut_pos": mut_pos,
                    "wt": wt_aa, "mut": mut_aa, "dllr": d,
                    "model": args.model,
                })
            rows.append({
                "allele": allele, "gene_family": rec["gene_family"],
                "wt_allele": rec["wt_allele"], "jobs_ref_allele": rec["ref_allele"],
                "ref_allele": ref_id, "pos_rule": pos_rule,
                "n_mut": int(rec["n_mut"]), "n_indel": int(rec["n_indel"]),
                "n_scored": n_scored,
                "dllr": total, "model": args.model, "scheme": scheme,
                "method": METHODS[scheme],
            })
        if len(rows) % CHECKPOINT_EVERY == 0:
            _write_atomic(pd.DataFrame(rows), partial)
            _write_atomic(pd.DataFrame(mut_rows), partial_mut)
        if i % 10 == 0 or i == len(todo):
            print(f"[{i}/{len(todo)}] {allele} ({time.time() - t0:.0f}s elapsed)", flush=True)

    frame = pd.DataFrame(rows)
    needed_set = set(needed.allele)
    for scheme in MARGINAL_SCHEMES:
        sub = frame[frame.scheme == scheme]
        if set(sub.allele) != needed_set:
            raise SystemExit(f"{scheme}: scored allele set != needed set")
        if not np.isfinite(sub.dllr.astype(float)).all():
            raise SystemExit(f"{scheme}: non-finite dllr")
    mut_frame = pd.DataFrame(mut_rows)
    _write_atomic(mut_frame, mut_path)
    mut_path.with_suffix(".sha256").write_text(f"{sha256_file(mut_path)}  {mut_path.name}\n")

    prov_common = {
        "model": args.model, "device": args.device, "dtype": args.dtype,
        "needed": str(args.needed), "needed_sha256": sha256_file(args.needed),
        "jobs": str(args.jobs), "jobs_sha256": sha256_file(args.jobs),
        "fasta": str(args.fasta), "fasta_sha256": sha256_file(args.fasta),
        "ref_plan": str(args.ref_plan), "ref_plan_sha256": sha256_file(args.ref_plan),
        "consensus_fasta": str(args.cons_fasta),
        "consensus_sha256": sha256_file(args.cons_fasta),
        "n_alleles": int(len(needed_set)),
        "n_mutations": int(len(mut_frame)),
        "cache_entries": len(cache),
        "wall_s": round(time.time() - t0, 1),
        "machine": platform.node(), "python": sys.version.split()[0],
        "contract": "zs_01 log-softmax ΔLLR on swapped references (independent marginal)",
    }
    for scheme, out in zip(MARGINAL_SCHEMES, out_paths):
        sub = frame[frame.scheme == scheme].drop(columns=["scheme"]).copy()
        _write_csv(sub, out)
        _write_provenance(out, {**prov_common, "scheme": scheme,
                                "method": METHODS[scheme]})
        print(f"[done] {out.name} n={len(sub)}", flush=True)
    if partial.exists():
        partial.unlink()
    if partial_mut.exists():
        partial_mut.unlink()
    return 0


# ---------------------------------------------------------------------------
# embed2 subcommand (esm2-650m allele embeddings)
# ---------------------------------------------------------------------------


def cmd_embed2(args) -> int:
    out = Path(args.out)
    fasta_path = Path(args.fasta)
    ids, seqs_list = [], []
    name = None
    for line in fasta_path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            name = line[1:].split()[0]
            ids.append(name)
            seqs_list.append("")
        else:
            seqs_list[-1] += line
    if not ids:
        raise SystemExit("empty fasta")

    if _outputs_done([out], args.force):
        print(f"[skip] {out} exists", flush=True)
        return 0

    import torch
    from transformers import AutoModel, AutoTokenizer

    repo = "facebook/esm2_t33_650M_UR50D"
    t0 = time.time()
    tokenizer = AutoTokenizer.from_pretrained(repo, local_files_only=True)
    model = AutoModel.from_pretrained(repo, local_files_only=True).to(args.device).eval()
    device = torch.device(args.device)
    eos_id = int(tokenizer.eos_token_id)
    emb_dim = int(model.config.hidden_size)

    embs = np.zeros((len(ids), emb_dim), dtype=np.float32)
    batch = int(args.batch)
    with torch.no_grad():
        for start in range(0, len(ids), batch):
            chunk = seqs_list[start:start + batch]
            enc = tokenizer(chunk, return_tensors="pt", padding=True).to(device)
            out_h = model(**enc).last_hidden_state  # (B, L, D)
            attn = enc["attention_mask"].bool()
            # strip cls/eos tokens from the mean-pool
            keep = attn.clone()
            keep[:, 0] = False  # cls
            # first EOS per row (0 when the row has none: keep[:, 0] is already
            # False, so the write is a no-op) — vectorized, no per-sample sync
            first_eos = enc["input_ids"].eq(eos_id).to(torch.uint8).argmax(dim=1)
            keep[torch.arange(keep.shape[0], device=device), first_eos] = False
            # one host transfer per batch: mask+sum/count is the same masked mean
            mask = keep.unsqueeze(-1).to(out_h.dtype)
            pooled = (out_h * mask).sum(dim=1) / mask.sum(dim=1)
            embs[start:start + len(chunk)] = pooled.float().cpu().numpy()
            if (start // batch) % 10 == 0:
                print(f"[embed2] {start + len(chunk)}/{len(ids)}", flush=True)

    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".tmp.npz")
    # np.savez appends ".npz" unless given a file handle — write via handle
    with open(tmp, "wb") as fh:
        np.savez(
            fh, ids=np.array(ids, dtype=np.str_), embedding=embs,
            sha256=np.str_(sha256_file(fasta_path)),
            model=np.str_(repo), pooling=np.str_("mean_residue"),
        )
    tmp.rename(out)
    out.with_suffix(".npz.sha256").write_text(f"{sha256_file(out)}  {out.name}\n")
    _write_provenance(out, {
        "task": "embed2", "model": repo, "device": args.device,
        "pooling": "mean_residue (cls/eos stripped)",
        "fasta": str(fasta_path), "fasta_sha256": sha256_file(fasta_path),
        "n_ids": len(ids), "dim": emb_dim,
        "wall_s": round(time.time() - t0, 1),
        "machine": platform.node(), "python": sys.version.split()[0],
    })
    print(f"[done] {out} n={len(ids)} dim={emb_dim}", flush=True)
    return 0


# ---------------------------------------------------------------------------
# demb subcommand
# ---------------------------------------------------------------------------


def _train_genome_alleles(m16, labels, sp, inventory: pd.DataFrame) -> dict[str, set[str]]:
    """split-train genome -> carried eligible bla alleles (all species)."""
    train_genomes = set(labels.iloc[sp["train_idx"]].genome_id)
    bla = inventory[
        inventory.call_kind.eq("bla_protein")
        & inventory.feature_eligible.str.lower().eq("true")
    ].copy()
    bla["allele"] = bla.gene_symbol.map(allele_id)
    bla = bla.dropna(subset=["allele"])
    carried = (
        bla[bla.genome_id.isin(train_genomes)]
        .groupby("genome_id").allele.apply(lambda s: sorted(set(s))).to_dict()
    )
    return {g: set(v) for g, v in carried.items()}


def _cell_train_rows(labels, sp, drug: str):
    cells = np.flatnonzero(labels.species.eq(SPECIES) & labels.drug.eq(drug))
    tr = sp["train_idx"][np.isin(sp["train_idx"], cells)]
    return tr


def cmd_demb(args) -> int:
    emb_path = Path(args.embeddings)
    if not emb_path.is_file():
        raise SystemExit(f"embeddings missing: {emb_path}")
    z = np.load(emb_path, allow_pickle=False)
    emb_ids = [str(x) for x in z["ids"]]
    emb = z["embedding"].astype(np.float64)
    emb_map = {a: emb[i] for i, a in enumerate(emb_ids)}

    needed = pd.read_csv(args.needed, dtype=str, keep_default_na=False)
    _check_sidecar(args.jobs)
    jobs = pd.read_csv(args.jobs, dtype=str, keep_default_na=False)
    needed_set = set(needed.allele)
    jobs_sub = jobs[jobs.allele.isin(needed_set)]
    if set(jobs_sub.allele) != needed_set:
        raise SystemExit("needed alleles missing from jobs")
    for rec in jobs_sub.to_dict("records"):
        for key in (rec["allele"], rec["wt_allele"]):
            if key not in emb_map:
                raise SystemExit(f"{key} missing from embeddings {emb_path.name}")

    m16 = load_script("amr_16_kmer", REPO / "scripts" / "16_kmer_baseline.py")
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    sp, contract = m16.verified_split(
        Path(args.splits_dir) / (SPLIT + ".npz"), labels, label_sha)
    if contract.get("split") != SPLIT:
        raise SystemExit(f"expected {SPLIT} split, got {contract.get('split')}")
    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    train_alleles = _train_genome_alleles(m16, labels, sp, inventory)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tag = args.tag
    written = []
    prov_rows = []
    for drug in sorted(labels.drug.unique()):
        slug = drug_slug(drug)
        out = out_dir / f"allele_score_demb_{tag}__{slug}.csv"
        tr = _cell_train_rows(labels, sp, drug)
        y_tr = labels.iloc[tr]
        # allele-level labels from train carriers only
        per_allele: dict[str, list[str]] = {a: [] for a in needed_set}
        for genome, sir in zip(y_tr.genome_id, y_tr.sir):
            if sir not in ("R", "S"):
                continue
            for a in train_alleles.get(genome, set()) & needed_set:
                per_allele[a].append(sir)
        r_alleles = [a for a, s in per_allele.items() if s.count("R") > s.count("S")]
        s_alleles = [a for a, s in per_allele.items() if s.count("S") > s.count("R")]
        maj_r, maj_s = len(r_alleles), len(s_alleles)
        method = "delta_embedding_projection"
        rule = "allele_majority_sir"
        if not r_alleles or not s_alleles:
            # declared fallback: allele pools from train-genome carriage — still
            # a train-side allele direction (genome SIR assigns carried alleles
            # to pools); never sees test labels
            r_pool: set[str] = set()
            s_pool: set[str] = set()
            for genome, sir in zip(y_tr.genome_id, y_tr.sir):
                if sir not in ("R", "S"):
                    continue
                carried = train_alleles.get(genome, set()) & needed_set
                (r_pool if sir == "R" else s_pool).update(carried)
            r_alleles, s_alleles = sorted(r_pool), sorted(s_pool)
            method = "delta_embedding_projection_allele_pool_fallback"
            rule = "train_carriage_pool"
        if not r_alleles or not s_alleles:
            skip = out_dir / f"allele_score_demb_{tag}__{slug}.skipped.csv"
            _write_csv(pd.DataFrame([{
                "drug": drug, "reason": "empty_direction_pool",
                "n_majority_R": maj_r, "n_majority_S": maj_s,
                "n_pool_R": len(r_alleles), "n_pool_S": len(s_alleles),
                "tag": tag,
            }]), skip)
            print(f"[demb] skip {drug}: empty direction pool "
                  f"(majority R={maj_r}, S={maj_s}; pools R={len(r_alleles)}, "
                  f"S={len(s_alleles)})", flush=True)
            continue
        w = (np.mean([emb_map[a] for a in r_alleles], axis=0)
             - np.mean([emb_map[a] for a in s_alleles], axis=0))
        w_norm = float(np.linalg.norm(w))
        if not np.isfinite(w_norm) or w_norm == 0:
            raise SystemExit(f"{drug}: degenerate direction (||w||={w_norm})")
        rows = []
        for rec in jobs_sub.sort_values(["gene_family", "allele"]).to_dict("records"):
            a = rec["allele"]
            delta = emb_map[a] - emb_map[rec["wt_allele"]]
            score = float(delta @ w / w_norm)
            if not np.isfinite(score):
                raise SystemExit(f"{a}: non-finite demb score for {drug}")
            rows.append({
                "allele": a, "gene_family": rec["gene_family"],
                "wt_allele": rec["wt_allele"], "dllr": score,
                "model": tag, "scheme": "demb", "drug": drug,
                "method": method,
            })
        frame = pd.DataFrame(rows)
        if set(frame.allele) != needed_set:
            raise SystemExit(f"{drug}: demb allele set != needed set")
        _write_csv(frame, out)
        written.append(out.name)
        prov_rows.append({
            "drug": drug, "n_labeled_R": len(r_alleles), "n_labeled_S": len(s_alleles),
            "n_majority_R": maj_r, "n_majority_S": maj_s,
            "direction_rule": rule, "method": method,
            "n_train_rows": int(len(tr)), "dir_norm": w_norm,
        })
        print(f"[demb] {drug}: R={len(r_alleles)} S={len(s_alleles)} -> {out.name}", flush=True)
    if not written:
        raise SystemExit("demb produced no drug tables")
    _write_provenance(out_dir / f"allele_score_demb_{tag}.csv", {
        "task": "demb", "tag": tag, "embeddings": str(emb_path),
        "embeddings_sha256": sha256_file(emb_path),
        "labels": str(args.labels), "labels_sha256": label_sha,
        "split": SPLIT,
        "split_arrays_sha256": contract.get("arrays_sha256"),
        "needed": str(args.needed), "needed_sha256": sha256_file(args.needed),
        "species_scope": SPECIES + " (direction + allele labels from train only)",
        "n_drugs": len(written), "per_drug": prov_rows,
        "machine": platform.node(), "python": sys.version.split()[0],
    })
    print(f"[demb] {len(written)} drug tables for tag={tag}", flush=True)
    return 0


# ---------------------------------------------------------------------------
# ensemble subcommand
# ---------------------------------------------------------------------------


def _parse_scheme_tokens(tokens: list[str], drug: str | None, out_dir: Path) -> dict[str, Path]:
    """name=path tokens; {drug} placeholder resolved per drug."""
    mapping: dict[str, Path] = {}
    for tok in tokens:
        name, _, raw = tok.partition("=")
        name, raw = name.strip(), raw.strip()
        if not name or not raw:
            raise SystemExit(f"bad scheme token: {tok}")
        path = raw.replace("{drug}", drug) if drug else raw
        p = Path(path)
        if not p.is_absolute():
            p = REPO / p
        mapping[name] = p
    return mapping


def _scheme_z(
    tables: dict[str, Path], needed_set: set[str], train_carried: set[str],
) -> dict[str, dict[str, float]]:
    """Per-scheme train-standardised allele z-scores."""
    out: dict[str, dict[str, float]] = {}
    for name, path in sorted(tables.items()):
        _check_sidecar(path)
        tab = pd.read_csv(path, dtype={"allele": str})
        if set(tab.allele) != needed_set:
            missing = sorted(needed_set - set(tab.allele))
            raise SystemExit(f"{path.name}: missing alleles {missing[:5]}")
        vals = dict(zip(tab.allele, tab.dllr.astype(float)))
        train_vals = np.array([vals[a] for a in sorted(train_carried)], dtype=np.float64)
        mu, sigma = zscore_params(train_vals)
        out[name] = {a: float(v) for a, v in
                     zip(sorted(vals), apply_z(np.array([vals[a] for a in sorted(vals)]), mu, sigma))}
    return out


def _genome_mean(zmap: dict[str, float], alleles: set[str]) -> float:
    if not alleles:
        return 0.0
    return float(np.mean([zmap.get(a, 0.0) for a in alleles]))


def cmd_ensemble(args) -> int:
    needed = pd.read_csv(args.needed, dtype=str, keep_default_na=False)
    needed_set = set(needed.allele)
    agnostic = _parse_scheme_tokens(
        [t for t in args.scheme_agnostic.split(",") if t.strip()], None, Path(args.out_dir))
    drugful = _parse_scheme_tokens(
        [t for t in args.scheme_drug.split(",") if t.strip()], "__DRUG__", Path(args.out_dir))
    if not agnostic and not drugful:
        raise SystemExit("ensemble needs at least one base scheme")

    m16 = load_script("amr_16_kmer", REPO / "scripts" / "16_kmer_baseline.py")
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    sp, contract = m16.verified_split(
        Path(args.splits_dir) / (SPLIT + ".npz"), labels, label_sha)
    if contract.get("split") != SPLIT:
        raise SystemExit(f"expected {SPLIT} split, got {contract.get('split')}")
    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    train_alleles = _train_genome_alleles(m16, labels, sp, inventory)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    weight_rows = []
    drugs_done = []
    for drug in sorted(labels.drug.unique()):
        slug = drug_slug(drug)
        tables = dict(agnostic)
        tables.update({
            name: path.with_name(path.name.replace("__DRUG__", slug))
            for name, path in drugful.items()
        })
        tr = _cell_train_rows(labels, sp, drug)
        y_df = labels.iloc[tr]
        if y_df.sir.nunique() < 2 or len(tr) < 10:
            _write_csv(pd.DataFrame([{
                "drug": drug, "reason": "train_classes_or_size",
                "n_train": int(len(tr)), "n_classes": int(y_df.sir.nunique()),
            }]), out_dir / f"allele_score_ens_6b__{slug}.skipped.csv")
            print(f"[ens] skip {drug}: train rows={len(tr)} classes={y_df.sir.nunique()}",
                  flush=True)
            continue
        carried_union: set[str] = set()
        for genome in y_df.genome_id:
            carried_union |= train_alleles.get(genome, set()) & needed_set
        zmaps = _scheme_z(tables, needed_set, carried_union)
        names = sorted(zmaps)
        feats, ys = [], []
        for genome, sir in zip(y_df.genome_id, y_df.sir):
            carried = train_alleles.get(genome, set()) & needed_set
            feats.append([_genome_mean(zmaps[n], carried) for n in names])
            ys.append(1 if sir == "R" else 0)
        feats_arr = np.asarray(feats, dtype=np.float64)
        y_arr = np.asarray(ys, dtype=int)
        if np.allclose(feats_arr, 0.0):
            _write_csv(pd.DataFrame([{
                "drug": drug, "reason": "all_scheme_means_zero",
                "n_train": int(len(tr)),
            }]), out_dir / f"allele_score_ens_6b__{slug}.skipped.csv")
            print(f"[ens] skip {drug}: all scheme genome-means zero", flush=True)
            continue
        if int(np.bincount(y_arr, minlength=2).min()) < 2:
            # OOF folds need >=2 samples per class; a 1-sample minority cannot
            # be split — declared skip rather than fitting garbage weights
            _write_csv(pd.DataFrame([{
                "drug": drug, "reason": "minority_class_lt_2",
                "n_train": int(len(tr)), "n_train_R": int(y_arr.sum()),
            }]), out_dir / f"allele_score_ens_6b__{slug}.skipped.csv")
            print(f"[ens] skip {drug}: minority class < 2 (R={int(y_arr.sum())})",
                  flush=True)
            continue
        fit = fit_ensemble_weights(feats_arr, y_arr, seed=args.oof_seed)
        coef = np.asarray(fit["coef"], dtype=np.float64)
        rows = []
        for rec in needed.sort_values(["gene_family", "allele"]).to_dict("records"):
            a = rec["allele"]
            score = float(sum(c * zmaps[n][a] for c, n in zip(coef, names)))
            if not np.isfinite(score):
                raise SystemExit(f"{a}: non-finite ensemble score for {drug}")
            rows.append({
                "allele": a, "gene_family": rec["gene_family"],
                "wt_allele": rec["wt_allele"], "dllr": score,
                "model": "ens", "scheme": "ens", "drug": drug,
                "method": "oof_logreg_weighted_scheme_zsum",
            })
        frame = pd.DataFrame(rows)
        if set(frame.allele) != needed_set:
            raise SystemExit(f"{drug}: ensemble allele set != needed set")
        out = out_dir / f"allele_score_ens_6b__{slug}.csv"
        _write_csv(frame, out)
        drugs_done.append(drug)
        for n, c in zip(names, coef):
            weight_rows.append({
                "drug": drug, "scheme": n, "weight": c,
                "oof_auroc": fit["oof_auroc"], "n_folds": fit["n_folds"],
                "intercept_dropped": fit["intercept"],
                "n_train": int(len(tr)), "n_train_R": int(y_arr.sum()),
            })
        print(f"[ens] {drug}: oof_auc={fit['oof_auroc']:.3f} -> {out.name}", flush=True)
    if not drugs_done:
        raise SystemExit("ensemble produced no drug tables")
    wframe = pd.DataFrame(weight_rows)
    _write_csv(wframe, out_dir / "ensemble_weights.csv")
    _write_provenance(out_dir / "allele_score_ens_6b.csv", {
        "task": "ensemble", "bases_agnostic": args.scheme_agnostic,
        "bases_drug": args.scheme_drug,
        "labels": str(args.labels), "labels_sha256": label_sha,
        "split": SPLIT, "split_arrays_sha256": contract.get("arrays_sha256"),
        "needed": str(args.needed), "needed_sha256": sha256_file(args.needed),
        "oof_seed": args.oof_seed, "penalty": "L2 logistic C=1.0, intercept dropped",
        "n_drugs": len(drugs_done),
        "machine": platform.node(), "python": sys.version.split()[0],
    })
    print(f"[ens] {len(drugs_done)} drug tables; weights -> ensemble_weights.csv", flush=True)
    return 0


# ---------------------------------------------------------------------------
# manifest subcommand
# ---------------------------------------------------------------------------


def cmd_manifest(args) -> int:
    scores_dir = Path(args.scores_dir)
    entries: dict[str, dict] = {}
    if scores_dir.is_dir():
        for path in sorted(scores_dir.glob("allele_score_*.csv")):
            if path.name.endswith("_mutations.csv") or ".skipped" in path.name:
                continue
            stem = path.name[len("allele_score_"):-len(".csv")]
            scheme = stem.split("_", 1)[0]
            drug = ""
            name = stem
            if "__" in stem:
                base, _, slug = stem.partition("__")
                scheme = base.split("_", 1)[0]
                drug = slug
                name = base
            if scheme not in ("indep", "gnn", "cons", "demb", "ens"):
                continue
            _check_sidecar(path)
            entries[f"{name}__{drug}" if drug else name] = {
                "name": name, "scheme": scheme, "drug": drug, "path": str(path),
            }
    for tok in [t for t in args.extra.split(",") if t.strip()]:
        name, _, raw = tok.partition("=")
        name, raw = name.strip(), raw.strip()
        path = Path(raw)
        if not path.is_absolute():
            path = REPO / path
        if not path.is_file():
            raise SystemExit(f"extra table missing: {path}")
        _check_sidecar(path)
        scheme = name.split("_", 1)[0]
        if scheme not in ("joint",):
            raise SystemExit(f"extra scheme must start with joint_: {name}")
        entries[name] = {"name": name, "scheme": scheme, "drug": "", "path": str(path)}
    if not entries:
        raise SystemExit(f"no allele score tables found under {scores_dir}")
    frame = pd.DataFrame(sorted(entries.values(), key=lambda r: (r["scheme"], r["name"], r["drug"])))
    out = _write_csv(frame, Path(args.out))
    _write_provenance(out, {
        "task": "manifest", "scores_dir": str(scores_dir),
        "extra": args.extra, "n_entries": int(len(frame)),
        "machine": platform.node(), "python": sys.version.split()[0],
    })
    print(f"[manifest] {len(frame)} tables -> {out}")
    return 0


# ---------------------------------------------------------------------------
# self-check (subprocess tests; synthetic inputs only)
# ---------------------------------------------------------------------------


def cmd_self_check(_args) -> int:
    seqs = {
        "A-1": "ACDE", "A-2": "ACDF", "A-3": "WCDE",
        "B-1": "ACDEGG", "B-2": "ACDEGA",
    }
    # NN: A-1 -> A-2 (0.75) beats A-3 (0.5); tie-break path exercised on A-2/A-3
    nn = global_nn("A-1", seqs, list(seqs))
    assert nn == ("A-2", 0.75), nn
    nn3 = global_nn("A-3", seqs, list(seqs))
    assert nn3 is not None and nn3[0] in ("A-1", "A-2"), nn3
    # no same-length candidate -> None (B family is length 6, candidates are A only)
    lonely = global_nn("B-1", seqs, ["A-1", "A-2", "A-3"])
    assert lonely is None, lonely
    # consensus over A family (majority length 4): pos4 E wins 2:1 over F
    cons = family_consensus(["A-1", "A-2", "A-3"], seqs)
    assert cons is not None and cons[0] == "ACDE" and cons[1] == 3, cons
    # two-member tie: pos1 A vs W -> 'A' order; pos4 F vs E -> 'E' order
    cons2 = family_consensus(["A-2", "A-3"], seqs)
    assert cons2 is not None and cons2[0] == "ACDE", cons2
    # length tie -> shorter cohort; B-1 dropped
    cons3 = family_consensus(["A-1", "B-1"], seqs)
    assert cons3 == ("ACDE", 1), cons3
    # identity
    assert same_length_identity("ACDE", "ACDF") == 0.75
    assert same_length_identity("ACDE", "ACDEGG") is None
    # z-score
    z = apply_z(np.array([1.0, 2.0, 3.0]), 2.0, 1.0)
    assert np.allclose(z, [-1.0, 0.0, 1.0])
    assert np.allclose(apply_z(np.array([1.0, 1.0]), 1.0, 0.0), 0.0)
    # ensemble weights: perfectly separable 1-D feature
    rng = np.random.default_rng(0)
    x = np.concatenate([rng.normal(-1, 0.2, 40), rng.normal(1, 0.2, 40)])
    y = np.concatenate([np.zeros(40, int), np.ones(40, int)])
    fit = fit_ensemble_weights(x.reshape(-1, 1), y)
    assert fit["coef"][0] > 0, fit
    assert fit["oof_auroc"] > 0.9, fit
    # scheme ref choice
    row = {"jobs_ref_allele": "A-1", "gnn_fallback": 0, "gnn_allele": "A-2",
           "gene_family": "A", "cons_fallback": 0}
    assert scheme_ref_choice(row, "indep") == ("allele", "A-1", "ref_pos")
    assert scheme_ref_choice(row, "gnn") == ("allele", "A-2", "mut_pos")
    assert scheme_ref_choice(row, "cons") == ("consensus", "A", "mut_pos")
    row_fb = {**row, "gnn_fallback": 1, "cons_fallback": 1}
    assert scheme_ref_choice(row_fb, "gnn") == ("allele", "A-1", "ref_pos")
    assert scheme_ref_choice(row_fb, "cons") == ("allele", "A-1", "ref_pos")
    # drug slug
    assert drug_slug("piperacillin/tazobactam") == "piperacillin-tazobactam"
    print("SELF-CHECK OK", flush=True)
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("refs", help="global-NN + per-family consensus ref plan (CPU)")
    r.add_argument("--needed", type=Path, default=DEFAULT_NEEDED)
    r.add_argument("--jobs", type=Path, default=DEFAULT_JOBS)
    r.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    r.add_argument("--out", type=Path, default=DEFAULT_REF_PLAN)
    r.add_argument("--cons-fasta", type=Path, default=DEFAULT_CONS_FASTA)
    r.add_argument("--min-gnn-identity", type=float, default=0.90,
                   help="gnn candidates below this identity flag gnn_fallback")
    r.set_defaults(func=cmd_refs)

    m = sub.add_parser("marginal", help="indep/gnn/cons tables for one pLM")
    m.add_argument("--model", required=True, choices=list(MODEL_CHOICES))
    m.add_argument("--needed", type=Path, default=DEFAULT_NEEDED)
    m.add_argument("--jobs", type=Path, default=DEFAULT_JOBS)
    m.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    m.add_argument("--ref-plan", type=Path, default=DEFAULT_REF_PLAN)
    m.add_argument("--cons-fasta", type=Path, default=DEFAULT_CONS_FASTA)
    m.add_argument("--out-dir", type=Path, default=DEFAULT_SCORES)
    m.add_argument("--device", default="cpu")
    m.add_argument("--dtype", default="bfloat16", choices=["bfloat16", "float32"])
    m.add_argument("--force", action="store_true")
    m.set_defaults(func=cmd_marginal)

    e = sub.add_parser("embed2", help="esm2-650m mean-pooled allele embeddings")
    e.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    e.add_argument("--out", type=Path, default=DEFAULT_ESM2_EMB)
    e.add_argument("--device", default="mps")
    e.add_argument("--batch", type=int, default=8)
    e.add_argument("--force", action="store_true")
    e.set_defaults(func=cmd_embed2)

    d = sub.add_parser("demb", help="per-drug Δembedding allele tables")
    d.add_argument("--embeddings", type=Path, default=DEFAULT_ESMC600M_EMB)
    d.add_argument("--tag", default="esmc600m")
    d.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    d.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    d.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    d.add_argument("--needed", type=Path, default=DEFAULT_NEEDED)
    d.add_argument("--jobs", type=Path, default=DEFAULT_JOBS)
    d.add_argument("--out-dir", type=Path, default=DEFAULT_SCORES)
    d.set_defaults(func=cmd_demb)

    ens = sub.add_parser("ensemble", help="per-drug OOF-weighted ensemble tables")
    ens.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ens.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ens.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ens.add_argument("--needed", type=Path, default=DEFAULT_NEEDED)
    ens.add_argument("--scheme-agnostic", required=True,
                     help="comma list name=path (drug-agnostic tables)")
    ens.add_argument("--scheme-drug", default="",
                     help="comma list name=path with {drug} placeholder")
    ens.add_argument("--oof-seed", type=int, default=42)
    ens.add_argument("--out-dir", type=Path, default=DEFAULT_SCORES)
    ens.set_defaults(func=cmd_ensemble)

    mf = sub.add_parser("manifest", help="scan scores dir + joint extras into a manifest")
    mf.add_argument("--scores-dir", type=Path, default=DEFAULT_SCORES)
    mf.add_argument("--extra", default="", help="comma list joint_<tag>=<path>")
    mf.add_argument("--out", type=Path, default=DEFAULT_V2 / "manifest.csv")
    mf.set_defaults(func=cmd_manifest)

    sc = sub.add_parser("self-check", help="pure-logic synthetic checks")
    sc.set_defaults(func=cmd_self_check)

    args = p.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
