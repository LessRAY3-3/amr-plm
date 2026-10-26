#!/usr/bin/env python3
"""Lossless pooled_kmer baseline: rebuild bla protein sequences from variant labels.

gene_sequences.fa (per-locus observed proteins) is unavailable without
re-downloading assemblies. This script rebuilds each allele's true mutant
protein in silico: apply bla_variant_labels.csv ``variant_string``
(sequential coordinates, e.g. ``T3K;R5S;...``) onto the reference allele
sequence from allele_seqs.fa. Non-substitution tokens (``del_*`` / ``ins*``)
are skipped and counted; alleles whose reconstruction fails or disagrees
with the allele's own BLDB/AMRProt sequence use that ``allele_seqs.fa``
ground truth first and only then fall back to the reference sequence (a
mutant allele is never folded onto the reference while its own sequence is
available). Alleles without variant labels use allele_seqs.fa directly.
Non-bla calls have no sequence source and are excluded from k-mer pooling
(presence baseline still covers them).

Genome->allele composition reuses script 16 / audit_v3 gene_inventory
feature_eligible bla_protein rows (identical to presence feature_records);
allele_id extraction reuses 17b allele_id(). Features: sklearn
HashingVectorizer (char_wb, ngram 3-5, 2^18 bits, stateless — no train-only
vocab fit needed). Genome-level pooled vector = mean of its alleles'
length-normalised k-mer profiles, plus an n_alleles column (script 16 parity).

Evaluation: random split on frozen audit_v3 splits, 17 G1 PASS cells,
logreg/rf x seeds 42/43/44, grouped bootstrap B=10,000 — same harness as
script 16 (verified_split / evaluate_cell imported, not copied). Compared
against results/kmer_baseline/metrics.csv presence rows on the full
17 cells x models denominator: an inner join that drops any expected
(species, drug, model) row fails closed. Diagnostic only;
threshold 0.5 is not a clinical operating point.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import read_fasta, sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_VARIANT_LABELS = REPO / "data/processed/bla_variant_labels.csv"
DEFAULT_ALLELE_FA = REPO / "data/processed/allele_seqs.fa"
DEFAULT_G1 = REPO / "data/processed/audit_v3/g1_counts_with_clones.csv"
DEFAULT_PRESENCE = REPO / "results/kmer_baseline/metrics.csv"
DEFAULT_OUT = REPO / "results/kmer_baseline/metrics_kmer_recon_random.csv"
DEFAULT_DELTA = REPO / "results/kmer_baseline/kmer_recon_vs_presence_random.csv"
DEFAULT_RECON_FA = REPO / "results/kmer_baseline/reconstructed_allele_seqs.fa"
DEFAULT_RECON_STATS = REPO / "results/kmer_baseline/recon_stats.json"

SPLIT = "random"
MODELS = ("logreg", "rf")
SEEDS = (42, 43, 44)
N_BOOT = 10_000
N_FEATURES = 2 ** 18
NGRAM_RANGE = (3, 5)
PASS_VERDICTS = ("PASS", "PASS+CLONE_WARNING")

# T3K / R5S / M10T ... (1-based sequential into the reference protein)
_SUB_TOKEN = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY*])(\d+)([ACDEFGHIKLMNPQRSTVWY*])$")
_INDEL_TOKEN = re.compile(r"^(del_|ins)")


def _import_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def _s16():
    return _import_module("kmer16", REPO / "scripts/16_kmer_baseline.py")


def _s17b():
    return _import_module("embed17b", REPO / "scripts/17b_embed_alleles.py")


# ---------------------------------------------------------------- reconstruction

def apply_variant_string(ref: str, variant_string: str) -> tuple[str | None, str | None, int]:
    """Apply substitution tokens onto ``ref``; skip indel tokens.

    Returns (sequence, error, n_indel_skipped). On any substitution failure
    (bad token, reference mismatch, out of bounds) returns (None, err, n).
    """
    seq = list(ref)
    n_indel = 0
    for raw in str(variant_string).split(";"):
        tok = raw.strip()
        if not tok:
            continue
        if _INDEL_TOKEN.match(tok):
            n_indel += 1
            continue
        m = _SUB_TOKEN.match(tok)
        if m is None:
            return None, f"bad_token:{tok}", n_indel
        ref_aa, pos_s, mut_aa = m.group(1), m.group(2), m.group(3)
        pos = int(pos_s)
        if pos < 1 or pos > len(seq):
            return None, f"out_of_bounds:{tok}:len={len(seq)}", n_indel
        if seq[pos - 1] != ref_aa:
            return None, f"ref_mismatch:{tok}:actual={seq[pos - 1]}", n_indel
        seq[pos - 1] = mut_aa
    return "".join(seq), None, n_indel


RECON_FA_DIFFERS_MAX = 0.05  # recon-vs-fa disagreement rate above which labels are untrustworthy


def rebuild_allele_sequences(
    variant_labels: pd.DataFrame,
    allele_seqs: dict[str, str],
) -> tuple[dict[str, str], dict[str, str], dict]:
    """allele_id -> (sequence, status). Statuses:
    recon_ok          variant_string applied cleanly (no indels involved) and
                      used as the sequence
    recon_indel_skipped  substitutions applied but indels skipped; sequence
                         differs in content from the true allele -> allele_seqs.fa ground truth when available
    recon_differs_fa  reconstruction disagrees with allele_seqs.fa ground
                      truth (non-indel) -> fa wins
    fallback_ref      reconstruction failed and no fa ground truth -> reference sequence (last resort)
    fallback_allele   reconstruction failed / no reference -> allele_seqs.fa ground truth
    no_sequence       neither reconstruction nor any sequence source
    """
    seqs: dict[str, str] = {}
    status: dict[str, str] = {}
    stats = {
        "n_variant_labeled": 0,
        "n_recon_ok": 0,
        "n_recon_indel_skipped": 0,
        "n_fallback_ref": 0,
        "n_fallback_allele": 0,
        "n_unlabeled_direct_fa": 0,
        "n_no_sequence": 0,
        "recon_errors": [],
        "n_recon_matches_fa": 0,
        "n_recon_differs_fa": 0,
    }
    for rec in variant_labels.to_dict("records"):
        allele = str(rec["allele"])
        ref_allele = str(rec["reference_allele"])
        stats["n_variant_labeled"] += 1
        ref_seq = allele_seqs.get(ref_allele)
        allele_fa = allele_seqs.get(allele)
        if ref_seq is None:
            if allele_fa is not None:
                seqs[allele] = allele_fa
                status[allele] = "fallback_allele"
                stats["n_fallback_allele"] += 1
            else:
                status[allele] = "no_sequence"
                stats["n_no_sequence"] += 1
            stats["recon_errors"].append({"allele": allele, "error": "missing_reference",
                                          "reference": ref_allele})
            continue
        recon, err, n_indel = apply_variant_string(ref_seq, rec["variant_string"])
        if err is not None:
            # fallback order: allele_seqs.fa ground truth -> reference sequence
            if allele_fa is not None:
                seqs[allele] = allele_fa
                status[allele] = "fallback_allele"
                stats["n_fallback_allele"] += 1
            else:
                seqs[allele] = ref_seq
                status[allele] = "fallback_ref"
                stats["n_fallback_ref"] += 1
            stats["recon_errors"].append({"allele": allele, "error": err,
                                          "reference": ref_allele})
            continue
        if recon is None:
            raise ValueError(f"apply_variant_string returned no sequence for {allele}")
        if allele_fa is not None and recon != allele_fa:
            # ground truth wins whenever the reconstruction disagrees with it
            stats["n_recon_differs_fa"] += 1
            seqs[allele] = allele_fa
            status[allele] = "recon_indel_skipped" if n_indel > 0 else "recon_differs_fa"
        else:
            if allele_fa is not None:
                stats["n_recon_matches_fa"] += 1
            seqs[allele] = recon
            status[allele] = "recon_indel_skipped" if n_indel > 0 else "recon_ok"
        if n_indel > 0:
            stats["n_recon_indel_skipped"] += 1
        elif status[allele] == "recon_ok":
            stats["n_recon_ok"] += 1
    labeled = set(status)
    for allele, seq in allele_seqs.items():
        if allele not in labeled:
            seqs[allele] = seq
            status[allele] = "unlabeled_direct_fa"
            stats["n_unlabeled_direct_fa"] += 1
    stats["n_alleles_with_sequence"] = len(seqs)
    stats["n_alleles_total"] = len(seqs) + stats["n_no_sequence"]
    stats["n_unique_sequences"] = len(set(seqs.values()))
    # recon vs allele_seqs.fa agreement gate: fa already won every disagreement,
    # but a high disagreement rate means the variant labels/reference are wrong
    compared = stats["n_recon_matches_fa"] + stats["n_recon_differs_fa"]
    stats["n_recon_compared_fa"] = compared
    stats["recon_differs_fa_rate"] = (
        stats["n_recon_differs_fa"] / compared if compared else 0.0
    )
    if stats["n_recon_differs_fa"] and stats["recon_differs_fa_rate"] > RECON_FA_DIFFERS_MAX:
        raise ValueError(
            f"reconstruction disagrees with allele_seqs.fa on "
            f"{stats['n_recon_differs_fa']}/{compared} alleles "
            f"({stats['recon_differs_fa_rate']:.1%} > {RECON_FA_DIFFERS_MAX:.0%}); "
            "fa is preferred per allele, but the variant labels/reference are untrustworthy"
        )
    return seqs, status, stats


def write_recon_fasta(seqs: dict[str, str], status: dict[str, str], path: Path) -> None:
    lines = []
    for allele in sorted(seqs):
        lines.append(f">{allele} status={status[allele]}")
        s = seqs[allele]
        lines.extend(s[i:i + 60] for i in range(0, len(s), 60))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")


def qc_spot_checks(
    variant_labels: pd.DataFrame,
    allele_seqs: dict[str, str],
    recon: dict[str, str],
    status: dict[str, str],
    n: int = 3,
) -> list[dict]:
    """Pick up to n recon_ok alleles and verify variant_string <-> sequence."""
    checks = []
    cand = variant_labels[
        variant_labels["allele"].map(lambda a: status.get(a) == "recon_ok")
    ].head(n)
    for rec in cand.to_dict("records"):
        allele = rec["allele"]
        ref_seq = allele_seqs[rec["reference_allele"]]
        out = recon[allele]
        diffs = [
            (i + 1, a, b) for i, (a, b) in enumerate(zip(ref_seq, out)) if a != b
        ]
        tokens = [t.strip() for t in rec["variant_string"].split(";") if t.strip()]
        token_pos = {(int(_SUB_TOKEN.match(t).group(2)), _SUB_TOKEN.match(t).group(3))
                     for t in tokens if _SUB_TOKEN.match(t)}
        seq_pos = {(p, b) for p, _, b in diffs}
        ok = (
            len(out) == len(ref_seq)
            and token_pos == seq_pos
            and all(ref_seq[p - 1] == a for p, a, _ in diffs)
        )
        checks.append({
            "allele": allele,
            "reference": rec["reference_allele"],
            "n_tokens": len(tokens),
            "n_seq_diffs": len(diffs),
            "token_pos_set_equals_seq_diffs": token_pos == seq_pos,
            "length_preserved": len(out) == len(ref_seq),
            "qc_pass": bool(ok),
        })
    return checks


# ---------------------------------------------------------------- features

def genome_composition(inventory: pd.DataFrame, allele_id_fn) -> tuple[dict[str, list[str]], dict]:
    """genome_id -> [allele_id] for feature_eligible bla_protein rows, plus row QC.

    Identical row filter to script 16 presence feature_records (call_kind /
    feature_eligible), restricted to bla_protein so only rebuilt sequences
    enter the pool. Rows whose gene_symbol yields no allele_id are counted in
    the returned info dict (they used to be dropped silently).
    """
    inv = inventory
    inv = inv[inv["call_kind"].astype(str).eq("bla_protein")]
    inv = inv[inv["feature_eligible"].astype(str).str.lower().eq("true")]
    comp: dict[str, list[str]] = {}
    n_allele_id_none = 0
    for genome, symbol in zip(inv["genome_id"], inv["gene_symbol"]):
        allele = allele_id_fn(symbol)
        if allele is None:
            n_allele_id_none += 1
            continue
        comp.setdefault(str(genome), []).append(str(allele))
    info = {
        "n_feature_eligible_bla_rows": int(len(inv)),
        "n_allele_id_none_rows": n_allele_id_none,
    }
    return comp, info


def pooled_hash_features(
    genome_ids: list[str],
    composition: dict[str, list[str]],
    allele_seqs: dict[str, str],
    n_features: int = N_FEATURES,
) -> tuple[object, dict]:
    """Sparse (n_genomes, n_features+1) pooled k-mer matrix + QC info."""
    from sklearn.feature_extraction.text import HashingVectorizer

    hv = HashingVectorizer(
        analyzer="char_wb",
        ngram_range=NGRAM_RANGE,
        n_features=n_features,
        alternate_sign=False,
        norm=None,
        lowercase=False,
    )
    used_alleles = sorted(
        {a for g in genome_ids for a in composition.get(g, [])}
    )
    missing = [a for a in used_alleles if a not in allele_seqs]
    if missing:
        raise ValueError(
            f"{len(missing)} eligible alleles lack a sequence "
            f"(e.g. {missing[:5]}); no nearest-allele substitution allowed"
        )
    seq_matrix = hv.transform([allele_seqs[a] for a in used_alleles])
    # length-normalise each allele profile (frequency), script 16 kmer_features parity
    row_sum = np.asarray(seq_matrix.sum(axis=1)).ravel()
    scale = np.zeros_like(row_sum)
    nz = row_sum > 0
    scale[nz] = 1.0 / row_sum[nz]
    seq_matrix = seq_matrix.multiply(scale[:, None]).tocsr()

    from scipy import sparse as sp

    index = {a: i for i, a in enumerate(used_alleles)}
    counts = np.zeros(len(genome_ids), dtype=np.float64)
    g_idx, a_idx = [], []
    for i, genome in enumerate(genome_ids):
        alleles = composition.get(genome, [])
        counts[i] = len(alleles)
        for a in alleles:
            g_idx.append(i)
            a_idx.append(index[a])
    n_rows = len(genome_ids)
    # incidence (n_genomes x n_alleles) @ allele profiles -> pooled sums; sparse throughout
    ones = np.ones(len(g_idx), dtype=np.float64)
    incidence = sp.csr_matrix(
        (ones, (g_idx, a_idx)), shape=(n_rows, len(used_alleles))
    )
    pooled = incidence @ seq_matrix  # sparse (n_genomes, n_features)
    scale = np.zeros(n_rows, dtype=np.float64)
    nz = counts > 0
    scale[nz] = 1.0 / counts[nz]
    pooled = pooled.multiply(scale[:, None]).tocsr()
    matrix = sp.hstack([pooled, sp.csr_matrix(counts.reshape(-1, 1))], format="csr")
    info = {
        "n_genomes": n_rows,
        "n_features": n_features,
        "matrix_shape": list(matrix.shape),
        "n_alleles_vectorized": len(used_alleles),
        "n_genomes_with_bla": int((counts > 0).sum()),
        "n_genomes_zero_bla": int((counts == 0).sum()),
        "max_alleles_per_genome": int(counts.max()) if len(counts) else 0,
        "mean_alleles_per_genome": float(counts.mean()) if len(counts) else 0.0,
    }
    return matrix, info


# ---------------------------------------------------------------- evaluation

def pass_cells(g1_path: Path) -> set[tuple[str, str]]:
    g1 = pd.read_csv(g1_path, dtype=str, keep_default_na=False)
    ok = g1[g1["verdict"].isin(PASS_VERDICTS)]
    return {(r["species"], r["drug"]) for r in ok.to_dict("records")}


def run_eval(
    s16,
    labels: pd.DataFrame,
    splits_dir: Path,
    label_sha: str,
    cells: set[tuple[str, str]],
    matrix,
    genome_ids_all: list[str],
    models=MODELS,
    seeds=SEEDS,
    n_boot: int = N_BOOT,
) -> pd.DataFrame:
    """Random-split eval on the precomputed pooled matrix (16 harness)."""
    pos = {g: i for i, g in enumerate(genome_ids_all)}
    sp_data, contract = s16.verified_split(splits_dir / f"{SPLIT}.npz", labels, label_sha)
    rows = []
    for species, drug in sorted(cells):
        print(f"[eval] {species} | {drug}", flush=True)
        cell_mask = labels["species"].eq(species) & labels["drug"].eq(drug)
        cells_idx = np.flatnonzero(cell_mask.to_numpy())
        tr = sp_data["train_idx"][np.isin(sp_data["train_idx"], cells_idx)]
        te = sp_data["test_idx"][np.isin(sp_data["test_idx"], cells_idx)]
        y_tr = labels.iloc[tr]["sir"].eq("R").to_numpy(dtype=int)
        y_te = labels.iloc[te]["sir"].eq("R").to_numpy(dtype=int)
        summary = {
            "split": SPLIT, "species": species, "drug": drug,
            "feature_mode": "pooled_kmer_recon",
            "n_train": len(tr), "n_test": len(te),
            "n_train_R": int(y_tr.sum()), "n_test_R": int(y_te.sum()),
            "n_test_S": int(len(te) - y_te.sum()),
            "bootstrap_unit": contract["group_key"],
            "n_test_groups": len(set(sp_data["group_ids"][te])),
            "labels_sha256": label_sha,
        }
        if len(tr) == 0 or len(te) == 0 or len(set(y_tr)) < 2:
            for model in models:
                rows.append({**summary, "model": model, "status": "UNAVAILABLE_CLASS_COUNTS"})
            continue
        genomes_tr = [labels.iloc[i]["genome_id"] for i in tr]
        genomes_te = [labels.iloc[i]["genome_id"] for i in te]
        try:
            rows_tr = [pos[g] for g in genomes_tr]
            rows_te = [pos[g] for g in genomes_te]
        except KeyError as exc:
            raise ValueError(f"label genome missing from pooled matrix: {exc}") from exc
        X_tr = matrix[rows_tr]
        X_te = matrix[rows_te]
        if X_tr.shape[1] != matrix.shape[1]:
            raise ValueError(f"cell feature width mismatch: {X_tr.shape} vs {matrix.shape}")
        if X_tr.shape[0] != len(tr) or X_te.shape[0] != len(te):
            raise ValueError(
                f"cell row mismatch: X_tr rows {X_tr.shape[0]} != n_train {len(tr)} "
                f"or X_te rows {X_te.shape[0]} != n_test {len(te)}"
            )
        if X_tr.shape[1] == 0:
            raise ValueError("no training features in this cell")
        for row in s16.evaluate_cell(
            X_tr, y_tr, X_te, y_te, models, seeds,
            s16.THRESHOLD, n_boot, "logreg",
            groups=sp_data["group_ids"][te],
        ):
            status = "OK" if len(set(y_te)) == 2 else "SINGLE_CLASS_TEST"
            rows.append({**row, **summary, "status": status})
    return pd.DataFrame(rows)


def expected_join_keys(cells, models=MODELS) -> set[tuple[str, str, str]]:
    """Every (species, drug, model) the delta table must cover after the join."""
    return {(sp, dr, m) for sp, dr in cells for m in models}


def assert_complete_join(got_keys, expected_keys,
                         label: str = "kmer_recon_vs_presence") -> None:
    """Fail-closed inner-join denominator: no silently dropped comparison rows.

    ``17 G1 PASS cells x models`` is the published denominator; an inner join
    that quietly loses a cell/model (missing presence row, non-OK kmer row)
    must abort instead of shrinking the comparison set.
    """
    got = {(str(sp), str(dr), str(m)) for sp, dr, m in got_keys}
    expected = {(str(sp), str(dr), str(m)) for sp, dr, m in expected_keys}
    missing = sorted(expected - got)
    extra = sorted(got - expected)
    if missing or extra:
        raise ValueError(
            f"{label}: inner-join denominator mismatch: got {len(got)} rows, "
            f"expected {len(expected)}; missing={missing[:5]} unexpected={extra[:5]}"
        )


def compare_presence(kmer: pd.DataFrame, presence_csv: Path,
                     cells) -> pd.DataFrame:
    """kmer-recon vs presence metrics on the full expected cell x model grid."""
    pres = pd.read_csv(presence_csv)
    pres = pres[pres["split"].eq(SPLIT) & pres["model"].isin(MODELS)]
    keep = ["species", "drug", "model", "auroc_mean", "auprc_mean", "mcc_mean", "ece_mean"]
    pres = pres[keep].rename(columns={
        c: f"presence_{c}" for c in keep if c not in ("species", "drug", "model")
    })
    k = kmer[kmer["status"].eq("OK") & kmer["model"].isin(MODELS)][
        ["species", "drug", "model", "auroc_mean", "auprc_mean", "mcc_mean", "ece_mean",
         "n_train", "n_test"]
    ].rename(columns={
        c: f"kmer_{c}" for c in ("auroc_mean", "auprc_mean", "mcc_mean", "ece_mean")
    })
    merged = k.merge(pres, on=["species", "drug", "model"], how="inner")
    assert_complete_join(
        zip(merged["species"], merged["drug"], merged["model"]),
        expected_join_keys(cells),
    )
    for metric in ("auroc", "auprc", "mcc", "ece"):
        merged[f"delta_{metric}"] = merged[f"kmer_{metric}_mean"] - merged[f"presence_{metric}_mean"]
    return merged.sort_values(["species", "drug", "model"]).reset_index(drop=True)


# ---------------------------------------------------------------- main

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--variant-labels", type=Path, default=DEFAULT_VARIANT_LABELS)
    ap.add_argument("--allele-fa", type=Path, default=DEFAULT_ALLELE_FA)
    ap.add_argument("--g1", type=Path, default=DEFAULT_G1)
    ap.add_argument("--presence-metrics", type=Path, default=DEFAULT_PRESENCE)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--out-delta", type=Path, default=DEFAULT_DELTA)
    ap.add_argument("--out-recon-fa", type=Path, default=DEFAULT_RECON_FA)
    ap.add_argument("--out-stats", type=Path, default=DEFAULT_RECON_STATS)
    ap.add_argument("--n-features", type=int, default=N_FEATURES)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--models", default="logreg,rf")
    ap.add_argument("--seeds", default="42,43,44")
    args = ap.parse_args(argv)

    s16 = _s16()
    s17b = _s17b()
    models = tuple(args.models.split(","))
    seeds = tuple(int(s) for s in args.seeds.split(","))

    labels, _ = s16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    # fail-closed: contract check before any compute
    s16.verified_split(args.splits_dir / f"{SPLIT}.npz", labels, label_sha)

    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    variant_labels = pd.read_csv(args.variant_labels, dtype=str, keep_default_na=False)
    allele_seqs = read_fasta(args.allele_fa)
    AA = set("ACDEFGHIKLMNPQRSTVWY")
    for a, s in allele_seqs.items():
        if set(s.upper()) - AA:
            raise ValueError(f"noncanonical residue in allele_seqs.fa: {a}")

    recon_seqs, recon_status, stats = rebuild_allele_sequences(variant_labels, allele_seqs)
    checks = qc_spot_checks(variant_labels, allele_seqs, recon_seqs, recon_status)
    stats["qc_spot_checks"] = checks
    if not all(c["qc_pass"] for c in checks):
        raise ValueError(f"QC spot check failed: {checks}")
    write_recon_fasta(recon_seqs, recon_status, args.out_recon_fa)

    comp, comp_info = genome_composition(inventory, s17b.allele_id)
    stats.update(comp_info)
    genome_ids_all = sorted(comp)
    matrix, feat_info = pooled_hash_features(
        genome_ids_all, comp, recon_seqs, n_features=args.n_features,
    )
    stats["feature_info"] = feat_info
    stats["reconstruction_rate"] = (
        stats["n_recon_ok"] / stats["n_variant_labeled"]
        if stats["n_variant_labeled"] else float("nan")
    )

    cells = pass_cells(args.g1)
    if len(cells) != 17:
        raise ValueError(f"expected 17 PASS cells, got {len(cells)}")
    # every label genome must have a pooled row
    label_genomes = set(labels["genome_id"].astype(str))
    missing_g = label_genomes - set(genome_ids_all)
    # genomes without any eligible bla are still rows (zero vector) — only
    # genomes absent from composition dict entirely need an explicit zero row
    all_label_genomes = sorted(label_genomes)
    extra_zeros = sorted(missing_g)
    if extra_zeros:
        # extend matrix with zero rows for genomes that carry no eligible bla
        from scipy import sparse as sp
        zero = sp.csr_matrix((len(extra_zeros), args.n_features + 1), dtype=np.float64)
        matrix = sp.vstack([matrix, zero], format="csr")
        genome_ids_all = genome_ids_all + extra_zeros
        feat_info["n_genomes_zero_bla"] += len(extra_zeros)
        stats["feature_info"] = feat_info
    still_missing = set(all_label_genomes) - set(genome_ids_all)
    if still_missing:
        raise ValueError(
            f"label genomes still missing from pooled matrix: {sorted(still_missing)[:5]}"
        )

    metrics = run_eval(
        s16, labels, args.splits_dir, label_sha, cells,
        matrix, genome_ids_all, models=models, seeds=seeds, n_boot=args.n_boot,
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    metrics.to_csv(args.out, index=False)
    delta = compare_presence(metrics, args.presence_metrics, cells)
    delta.to_csv(args.out_delta, index=False)

    stats.update({
        "labels_sha256": label_sha,
        "inventory_sha256": sha256_file(args.inventory),
        "variant_labels_sha256": sha256_file(args.variant_labels),
        "allele_fa_sha256": sha256_file(args.allele_fa),
        "n_pass_cells": len(cells),
        "n_metric_rows": int(len(metrics)),
        "n_delta_rows": int(len(delta)),
        "n_features": args.n_features,
        "ngram_range": list(NGRAM_RANGE),
        "models": list(models),
        "seeds": list(seeds),
        "n_boot": args.n_boot,
    })
    args.out_stats.write_text(json.dumps(stats, indent=2) + "\n")

    print("=== reconstruction ===")
    for key in ("n_variant_labeled", "n_recon_ok", "n_recon_indel_skipped",
                "n_fallback_ref", "n_fallback_allele", "n_unlabeled_direct_fa",
                "n_no_sequence", "n_alleles_with_sequence", "n_unique_sequences",
                "n_recon_matches_fa", "n_recon_differs_fa", "n_recon_compared_fa",
                "recon_differs_fa_rate", "n_feature_eligible_bla_rows",
                "n_allele_id_none_rows", "reconstruction_rate"):
        print(f"  {key}: {stats[key]}")
    print(f"  qc_spot_checks: {checks}")
    print("=== features ===")
    for k, v in feat_info.items():
        print(f"  {k}: {v}")
    print(f"=== metrics: {len(metrics)} rows -> {args.out}")
    print(f"=== delta vs presence: {len(delta)} rows -> {args.out_delta}")
    if len(delta):
        by = delta.groupby("model")["delta_auroc"].agg(["mean", "median", "min", "max"])
        print(by.to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
