#!/usr/bin/env python3
"""Freeze genome-level splits with immutable input/config fingerprints (v4).

random is the only seeded split -- it is the only contract that records a
`seed`; the deterministic splits carry `requested_seed` (run-config
fingerprint for drift detection, never used to build the split). random is
diagnostic only. genome_clonal is the MLST ST-clone split: it requires an
externally verified (genome_id,cluster_id) CSV (column clone_group is also
accepted), typically species-prefixed ST groups from scripts/18. It is NOT
40% identity isolation (that optional protein-homology diagnostic is
mmseqs2_40 below). Genomes absent from the clone CSV keep a singleton group
each (recorded as unmapped_singletons in the contract). family uses pure
TEM/SHV versus pure CTX-M genomes; co-carriers are excluded. time is
collection_year <= cutoff (--time-cutoff, default 2017, signed boundary)
versus cutoff+1..2023; missing years stay excluded and an empty side fails.
mmseqs2_40 is an OPTIONAL protein-homology diagnostic, not clone control;
genomes connected through any protein cluster are assigned together.
dedup95 is the 95%-identity allele/protein-cluster sensitivity split
(prepared by experiments/dedup95_prepare.sh): genome groups come from the
17b canonical bla protein-allele rows (amrfinder_variants.csv via
--variants; allele_id is the id space of allele_seqs.fa that gets
clustered) joined to the cluster TSV through the same union-find closure;
contract inputs record min_seq_id=0.95 so a 0.40 TSV can never masquerade
as the near-duplicate freeze. Zero allele-cluster coverage of the
development genomes aborts.
dedup95_purged is the fair-comparison sensitivity split: it keeps a frozen
base split's test set verbatim (--base-split, default random, from
--base-split-dir) and drops from that train every genome sharing a 95%
allele cluster with a test genome (moved to excluded). The base npz is
verified against its contract (labels_sha256 + arrays_sha256) and a
genome-level partition check before anything is derived.
genome_dedup95_purged is the whole-genome near-duplicate counterpart: its
--cluster-tsv member/rep IDs are genome_ids or BV-BRC contig accessions
whose genome is the prefix before '.con.' (562.100605.con.0017 ->
562.100605; ids without '.con.' pass through) and map straight to groups
with no variants/allele join -- contigs of one genome collapse onto that
genome before grouping, so several contigs of the same genome merge their
clusters naturally. The two purged branches are NOT interchangeable:
dedup95_purged consumes the allele95 TSV
(allele_id id space via --variants) while this branch consumes a
whole-genome TSV (genome_id / contig-accession id space) -- never feed one
branch the other's TSV (a wrong id space aborts on zero coverage) and never
mix clustering runs/thresholds across them. Same fair-comparison contract as
dedup95_purged: --base-split (default random) test_idx and the base excluded
rows stay verbatim; only train genomes sharing a whole-genome 95% cluster
with a test genome move to excluded (minimal purge); genomes absent from the
TSV stay singleton groups on their base side. The recorded identity
threshold is --min-seq-id (default 0.95; the Mash ANI99 prep passes 0.99),
so a TSV from another threshold can be caught in the contract. Zero cluster
coverage, residual train/test cluster sharing, or a base arrays_sha256
mismatch abort.
genome_ani99_grouped is the grouped-bootstrap companion of the genome
caliber splits: it freezes the SAME verified base split (--base-split,
default random) with train/test/excluded kept verbatim -- NO purge, not a
single row removed or moved -- and only attaches the 99% whole-genome
cluster roots (direct_genome_groups; genome_id or '.con.' contig-accession
TSV, e.g. the Mash genome99_cluster.tsv) as group_ids so downstream
resampling can treat near-identical genomes as one unit. Because the base
partition is kept, train and test MAY share a cluster here: validate_arrays
skips its group-leakage abort only when the arrays carry
purpose=clustered_bootstrap (clusters are a resampling unit, not an
isolation claim); every other purpose and every pre-existing split keep the
strict check, and only this branch writes the purpose key into the npz.
Contract: group_key=cluster_id, purpose=clustered_bootstrap, inputs record
base_split/base_arrays_sha256/cluster_tsv/min_seq_id (--min-seq-id, default
0.99 for this branch). Zero cluster coverage or a base arrays_sha256
mismatch abort.
dedup95_balanced is the preferred sensitivity split: whole 95% allele
clusters stay on one side while a deterministic multi-start greedy + single-
cluster hill climb (seed 42, 128 restarts) matches the base split's per-
(species,drug) test row counts and R/S shares as closely as the cluster
structure allows — train coverage stays near the base instead of the purged
shrink. The base split's excluded rows (e.g. time's missing-year genomes)
stay excluded verbatim; only base train+test rows are allocated, so the
optimizer can never pull excluded genomes back into train/test. The
contract records the optimization summary (algorithm, restarts, iterations,
objective initial/final, weights, test fractions over the allocatable pool,
max per-cell count/R-S deviations). Non-convergence fails closed; the base
is verified exactly like dedup95_purged.

Unavailable splits abort by default. --allow-unavailable records their reasons
for a data-readiness audit; it does not certify a completed benchmark.
Existing outputs are compared BEFORE any write. Changed data/config require a
new versioned --out-dir. KPC case-reserved genomes never enter development
splits.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import sha256_file, arrays_sha256

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_VARIANTS = REPO / "data/processed/amrfinder_variants.csv"
DEFAULT_OUT_DIR = REPO / "data/processed/splits"
DEFAULT_BASE_SPLIT_DIR = REPO / "data/processed/splits"
# dedup95_balanced optimizer: deterministic, bounded, pure numpy.
BALANCED_SEED = 42
BALANCED_RESTARTS = 128
BALANCED_MAX_STEPS = 5000
BALANCED_WEIGHTS = {"overall": 1.0, "cell_count": 1.0, "cell_rs": 1.0}
_BAL_EPS = 1e-12
ALL_SPLITS = ("random", "genome_clonal", "family", "time")
PAIR_COLS = ["genome_id", "species", "families", "collection_year", "holdout_reason"]


def load_labels(path):
    labels = pd.read_csv(path, dtype=str, keep_default_na=False)
    required = set(PAIR_COLS) | {"drug", "sir"}
    if required - set(labels):
        raise ValueError(f"genome labels missing {sorted(required - set(labels))}; old pair labels are unsupported")
    if labels.empty or labels.duplicated(["genome_id", "drug"]).any():
        raise ValueError("empty labels or duplicate genome x drug labels")
    if not set(labels.sir) <= {"S", "R"}:
        raise ValueError("binary development labels must be S/R only")
    for col in PAIR_COLS[1:]:
        if labels.groupby("genome_id")[col].nunique().gt(1).any():
            raise ValueError(f"inconsistent genome metadata: {col}")
    genomes = labels[PAIR_COLS].drop_duplicates("genome_id").sort_values("genome_id").reset_index(drop=True)
    return labels, genomes


def split_random(genomes, seed=42):
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(genomes))
    n = math.ceil(len(genomes) * 0.2)
    return {"train": order[n:], "test": order[:n], "excluded": np.array([], dtype=int)}


def split_time(genomes, cutoff=2017, test_max=2023):
    years = pd.to_numeric(genomes.collection_year, errors="coerce")
    return {"train": np.flatnonzero(years.le(cutoff)),
            "test": np.flatnonzero(years.gt(cutoff) & years.le(test_max)),
            "excluded": np.flatnonzero(years.isna() | years.gt(test_max))}


def split_family(genomes):
    families = [set(s.split(";")) - {""} for s in genomes.families]
    tr = [i for i, f in enumerate(families) if f and f <= {"TEM", "SHV"}]
    te = [i for i, f in enumerate(families) if f == {"CTX-M"}]
    return {"train": np.array(tr, dtype=int), "test": np.array(te, dtype=int),
            "excluded": np.array(sorted(set(range(len(genomes))) - set(tr) - set(te)), dtype=int)}


def load_cluster_tsv(path):
    """MMseqs native TSV: representative TAB member -> member: representative."""
    clusters = {}
    for line in Path(path).read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 2:
            raise ValueError("expected native MMseqs representative/member TSV")
        rep, member = fields
        if member in clusters and clusters[member] != rep:
            raise ValueError(f"member in multiple clusters: {member}")
        clusters[member] = rep
    return clusters


def run_mmseqs(fasta, out_tsv, mmseqs_bin="mmseqs", workdir=None, min_seq_id=0.4):
    binary = shutil.which(mmseqs_bin)
    if binary is None:
        raise ValueError(f"mmseqs2 binary unavailable: {mmseqs_bin}")
    with tempfile.TemporaryDirectory(dir=workdir, prefix="amr_mmseqs_") as tmp:
        prefix = Path(tmp) / "clusters"
        subprocess.run([binary, "easy-linclust", str(fasta), str(prefix), str(Path(tmp) / "tmp"),
                        "--min-seq-id", str(min_seq_id), "--cov-mode", "1", "-c", "0.8"], check=True)
        # easy-linclust takes an OUTPUT PREFIX, not the TSV filename.
        shutil.copyfile(str(prefix) + "_cluster.tsv", out_tsv)


def connected_genome_groups(inventory, clusters, genome_ids):
    """Transitive closure preserves both genome and protein-cluster isolation."""
    parent = {g: g for g in genome_ids}

    def find(g):
        while parent[g] != g:
            parent[g] = parent[parent[g]]
            g = parent[g]
        return g

    seen = {}
    covered = set()
    for rec in inventory.to_dict("records"):
        g = rec["genome_id"]
        if g not in parent or rec["sequence_id"] not in clusters:
            continue
        covered.add(g)
        c = clusters[rec["sequence_id"]]
        if c in seen:
            a, b = sorted((find(g), find(seen[c])))
            parent[b] = a
        else:
            seen[c] = g
    return {g: find(g) for g in covered}


_M17 = None


def allele_module():
    """Load 17b_embed_alleles for the shared canonical bla-allele row filter."""
    global _M17
    if _M17 is None:
        path = Path(__file__).resolve().parent / "17b_embed_alleles.py"
        spec = importlib.util.spec_from_file_location("amr_17b_alleles", path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        _M17 = module
    return _M17


def connected_allele_groups(variants, clusters, genome_ids):
    """Transitive closure over 95% allele clusters -> genome groups (dedup95).

    Same union-find semantics as connected_genome_groups, but the membership
    key is the 17b ``allele_id`` (gene_symbol minus the bla prefix; promoter
    and POINT rows excluded by protein_allele_rows) from amrfinder_variants
    --variants: the id space of data/processed/allele_seqs.fa that gets
    clustered. The inventory sequence_id space never intersects that fasta.
    """
    rows = allele_module().protein_allele_rows(variants)
    parent = {g: g for g in genome_ids}

    def find(g):
        while parent[g] != g:
            parent[g] = parent[parent[g]]
            g = parent[g]
        return g

    seen = {}
    covered = set()
    for rec in rows.to_dict("records"):
        g = rec["genome_id"]
        if g not in parent or rec["allele_id"] not in clusters:
            continue
        covered.add(g)
        c = clusters[rec["allele_id"]]
        if c in seen:
            a, b = sorted((find(g), find(seen[c])))
            parent[b] = a
        else:
            seen[c] = g
    return {g: find(g) for g in covered}


def _contig_genome_id(seq_id):
    """BV-BRC contig accession -> genome_id (prefix before '.con.')."""
    return seq_id.split(".con.", 1)[0] if ".con." in seq_id else seq_id


def direct_genome_groups(clusters, genome_ids):
    """Whole-genome 95% cluster TSV -> genome groups (genome_dedup95_purged).

    Member/rep IDs are either genome_ids directly or BV-BRC contig
    accessions whose genome is the prefix before '.con.'
    ('562.100605.con.0017' -> '562.100605'; ids without '.con.' pass
    through). Each ID is normalized to its genome first, so several contigs
    of one genome collapse onto a single genome node and naturally merge
    the clusters those contigs belong to; the representative's genome
    becomes the group root that development genomes map onto (rep-rooted
    union-find). No variants/allele or inventory join is involved (contrast
    connected_allele_groups, which maps the allele_id id space). Genomes
    absent from the TSV stay unmapped and become singleton groups
    downstream. The allele id space must never be mixed in: ids that are
    neither '.con.' accessions nor development genomes contribute nothing,
    so an allele95 TSV here still yields zero coverage and aborts.
    """
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def attach(genome, root):  # rep-rooted: the representative's genome wins
        a, b = find(genome), find(root)
        if a != b:
            parent[a] = b

    covered = set()
    for member, rep in clusters.items():
        m_g = _contig_genome_id(member)
        if m_g not in genome_ids:
            continue
        covered.add(m_g)
        attach(m_g, _contig_genome_id(rep))
    for rep in clusters.values():  # a development rep joins its own cluster
        r_g = _contig_genome_id(rep)  # even when the TSV omits its self-line
        if r_g in genome_ids:
            covered.add(r_g)
    return {g: find(g) for g in covered}


def grouped_sides(genomes, group_of):
    groups = {}
    excluded = []
    for i, g in enumerate(genomes.genome_id):
        if g not in group_of:
            excluded.append(i)
        else:
            groups.setdefault(group_of[g], []).append(i)
    tr, te, assigned = [], [], 0
    for name in sorted(groups, key=lambda c: (-len(groups[c]), c)):
        members = groups[name]
        n = len(members)
        if abs((len(tr) + n) / (assigned + n) - 0.8) <= abs(len(tr) / (assigned + n) - 0.8):
            tr.extend(members)
        else:
            te.extend(members)
        assigned += n
    return {"train": np.array(tr, dtype=int), "test": np.array(te, dtype=int),
            "excluded": np.array(excluded, dtype=int)}


def load_verified_base(labels, args):
    """Frozen base split for the dedup95 sensitivity splits (fail-closed).

    Verifies the base contract against --labels (labels_sha256), the npz's
    internal labels_sha256, the contract's arrays_sha256 over the full array
    set, and that train/test/excluded partition the label rows genome-
    consistently. Returns (base_arrays, base_contract, partition_sets,
    genome_side).
    """
    base_npz = args.base_split_dir / f"{args.base_split}.npz"
    base_meta = args.base_split_dir / f"{args.base_split}.json"
    if not base_npz.is_file() or not base_meta.is_file():
        raise ValueError(f"dedup95 sensitivity needs frozen base split {args.base_split} in {args.base_split_dir}")
    saved = json.loads(base_meta.read_text())
    labels_sha = sha256_file(args.labels)
    if saved.get("split") != args.base_split or saved.get("labels_sha256") != labels_sha:
        raise ValueError("dedup95 sensitivity base contract does not match --base-split/--labels")
    with np.load(base_npz, allow_pickle=False) as base:
        base_arrays = {k: base[k].copy() for k in base.files}
    if not {"train_idx", "test_idx", "excluded_idx", "labels_sha256"} <= set(base_arrays):
        raise ValueError("dedup95 sensitivity base arrays incomplete")
    if str(base_arrays["labels_sha256"]) != labels_sha:
        raise ValueError("dedup95 sensitivity base npz labels_sha256 mismatch")
    if saved.get("arrays_sha256") != arrays_sha256(base_arrays):
        raise ValueError("dedup95 sensitivity base arrays_sha256 mismatch")
    base_parts = []
    for key in ("train_idx", "test_idx", "excluded_idx"):
        arr = np.asarray(base_arrays[key])
        if arr.ndim != 1 or arr.dtype.kind not in "iu" or ((arr < 0) | (arr >= len(labels))).any():
            raise ValueError(f"dedup95 sensitivity base invalid array: {key}")
        if len(set(arr.tolist())) != len(arr):
            raise ValueError(f"dedup95 sensitivity base duplicate index: {key}")
        base_parts.append(set(arr.tolist()))
    if sum(map(len, base_parts)) != len(set().union(*base_parts)) \
            or len(set().union(*base_parts)) != len(labels):
        raise ValueError("dedup95 sensitivity base arrays do not partition the labels")
    if not base_parts[1]:
        raise ValueError("dedup95 sensitivity base split has an empty test set")
    gside = {}
    for side, part in zip(("train", "test", "excluded"), base_parts, strict=True):
        for r in part:
            g = labels.genome_id.iloc[r]
            if gside.setdefault(g, side) != side:
                raise ValueError("dedup95 sensitivity base split is not genome-consistent")
    return base_arrays, saved, base_parts, gside


def balanced_objective(test_cn, test_cr, target_n, target_r, weights=None):
    """Split-quality objective for one or many test-cell count vectors.

    test_cn/test_cr are (n_cells,) or (batch, n_cells) row counts the test
    side would hold; target_* come from the base split. Three weighted,
    scale-free terms (weights explainable, default all 1.0):
      overall    |test rows - base test rows| / base test rows
      cell_count mean |test_c - base_c| / max(base_c, 1) over all cells
      cell_rs    mean |R-share(test_c) - R-share(base_c)| over base-positive cells
    """
    if weights is None:
        weights = BALANCED_WEIGHTS
    cn = np.asarray(test_cn, dtype=np.float64)
    cr = np.asarray(test_cr, dtype=np.float64)
    single = cn.ndim == 1
    if single:
        cn, cr = cn[None, :], cr[None, :]
    n_t = np.asarray(target_n, dtype=np.float64)
    r_t = np.asarray(target_r, dtype=np.float64)
    total_target = float(n_t.sum())
    overall = np.abs(cn.sum(axis=1) - total_target) / max(total_target, 1.0)
    cell_count = (np.abs(cn - n_t) / np.maximum(n_t, 1.0)).mean(axis=1)
    pos = n_t > 0
    share = cr / np.maximum(cn, 1.0)
    rs = np.where(pos, np.abs(share - r_t / np.maximum(n_t, 1.0)), 0.0)
    cell_rs = rs[:, pos].mean(axis=1) if pos.any() else np.zeros(len(cn))
    value = (weights["overall"] * overall + weights["cell_count"] * cell_count
             + weights["cell_rs"] * cell_rs)
    return float(value[0]) if single else value


def _swap_climb(mask, cn, cr, Cmat, Rmat, target_n, target_r, max_passes=100):
    """Exchange one test cluster for one train cluster while it lowers the
    objective — fine cell-composition moves the single-flip climb cannot
    make without disturbing the overall test count. Deterministic scan,
    bounded refinement (the flip climbs carry the convergence contract)."""
    n_t = np.asarray(target_n, dtype=np.float64)
    r_t = np.asarray(target_r, dtype=np.float64)
    cur = balanced_objective(cn, cr, n_t, r_t)
    swaps = 0
    for _ in range(max_passes):
        improved = False
        for i in np.flatnonzero(mask):
            cand_cn = cn[None, :] - Cmat[i] + Cmat
            cand_cr = cr[None, :] - Rmat[i] + Rmat
            cand_obj = balanced_objective(cand_cn, cand_cr, n_t, r_t)
            cand_obj[mask] = np.inf  # partner must currently sit in train
            j_best = int(np.argmin(cand_obj))
            if cand_obj[j_best] < cur - _BAL_EPS:
                mask[i] = False
                mask[j_best] = True
                cn, cr = cand_cn[j_best], cand_cr[j_best]
                cur = float(cand_obj[j_best])
                swaps += 1
                improved = True
                break
        if not improved:
            break
    return mask, cn, cr, cur, swaps


def optimize_cluster_split(Cmat, Rmat, target_n, target_r, seed=BALANCED_SEED,
                           restarts=BALANCED_RESTARTS, max_steps=BALANCED_MAX_STEPS):
    """Assign whole clusters to test to match the base cell targets.

    Deterministic multi-start (restart 0 = size-descending greedy, the rest =
    seeded shuffles), each followed by a single-cluster hill climb that only
    accepts strict improvements; ties resolve to the lowest cluster index.
    Returns (test_mask, optimization_record). Fails closed when no restart
    converges to a two-sided assignment.
    """
    K, n_cells = Cmat.shape
    if K < 2:
        raise ValueError("dedup95_balanced needs at least two allele clusters")
    if (Cmat.sum(axis=1) == 0).any():
        raise ValueError("dedup95_balanced empty cluster in Cmat")
    n_t = np.asarray(target_n, dtype=np.float64)
    r_t = np.asarray(target_r, dtype=np.float64)
    sizes = Cmat.sum(axis=1)
    orders = [np.argsort(-sizes, kind="stable")]
    for k in range(1, restarts):
        orders.append(np.random.default_rng(seed + k).permutation(K))
    best_mask, best_obj = None, np.inf
    init_obj, total_steps, any_converged = None, 0, False
    for order in orders:
        mask = np.zeros(K, dtype=bool)
        cn = np.zeros(n_cells)
        cr = np.zeros(n_cells)
        cur = balanced_objective(cn, cr, n_t, r_t)
        for k in order:  # constructive pass: join test only when it helps
            cand = balanced_objective(cn + Cmat[k], cr + Rmat[k], n_t, r_t)
            if cand < cur - _BAL_EPS:
                mask[k] = True
                cn = cn + Cmat[k]
                cr = cr + Rmat[k]
                cur = cand
        if init_obj is None:
            init_obj = cur
        steps = 0
        converged = False
        while steps < max_steps:
            sign = np.where(mask[:, None], -1.0, 1.0)
            cand_cn = cn[None, :] + sign * Cmat
            cand_cr = cr[None, :] + sign * Rmat
            cand_obj = balanced_objective(cand_cn, cand_cr, n_t, r_t)
            k_best = int(np.argmin(cand_obj))
            if cand_obj[k_best] >= cur - _BAL_EPS:
                converged = True
                break
            cur = float(cand_obj[k_best])
            mask[k_best] = not mask[k_best]
            cn, cr = cand_cn[k_best], cand_cr[k_best]
            steps += 1
            total_steps += 1
        any_converged = any_converged or converged
        if converged and mask.any() and not mask.all() and cur < best_obj:
            best_mask, best_obj = mask.copy(), cur
    if not any_converged:
        raise ValueError("dedup95_balanced optimization did not converge")
    if best_mask is None:
        raise ValueError("dedup95_balanced found no two-sided cluster assignment")
    # Swap-climb the best flip solution for cell composition at fixed overall.
    cn = (best_mask @ Cmat).astype(np.float64)
    cr = (best_mask @ Rmat).astype(np.float64)
    best_mask, _, _, best_obj, swaps = _swap_climb(
        best_mask.copy(), cn, cr, Cmat, Rmat, n_t, r_t)
    total_steps += swaps
    if not best_mask.any() or best_mask.all():
        raise ValueError("dedup95_balanced swap phase collapsed a side")
    record = {"algorithm": "greedy_multi_start_flip_swap_climb", "seed": seed,
              "restarts": restarts, "iterations": total_steps,
              "objective_initial": init_obj, "objective_final": best_obj,
              "weights": dict(BALANCED_WEIGHTS)}
    return best_mask, record


def validate_arrays(labels, arrays):
    n = len(labels)
    parts = []
    for key in ("train_idx", "test_idx", "excluded_idx"):
        if key not in arrays:
            raise ValueError(f"missing split array: {key}")
        arr = np.asarray(arrays[key])
        if arr.ndim != 1 or arr.dtype.kind not in "iu" or ((arr < 0) | (arr >= n)).any():
            raise ValueError(f"invalid indices: {key}")
        parts.append(set(arr.tolist()))
        if len(parts[-1]) != len(arr):
            raise ValueError("duplicate split index")
    if sum(map(len, parts)) != len(set().union(*parts)) or len(set().union(*parts)) != n:
        raise ValueError("split indices overlap or do not cover labels")
    tr, te = (labels.iloc[arrays[k]] for k in ("train_idx", "test_idx"))
    if tr.empty or te.empty:
        raise ValueError(f"empty split: train={len(tr)} test={len(te)}")
    if set(tr.genome_id) & set(te.genome_id):
        raise ValueError("genome leakage between train and test")
    ex = labels.iloc[arrays["excluded_idx"]]
    if (set(tr.genome_id) | set(te.genome_id)) & set(ex.genome_id):
        raise ValueError("genome leakage between excluded and train/test")
    if tr.holdout_reason.ne("").any() or te.holdout_reason.ne("").any():
        raise ValueError("reserved clinical-case genome entered development split")
    if "exact_group_ids" in arrays:
        exact = np.asarray(arrays["exact_group_ids"])
        if exact.ndim != 1 or len(exact) != n or any(not str(x) for x in exact):
            raise ValueError("invalid exact sequence group ids")
        if set(exact[arrays["train_idx"]]) & set(exact[arrays["test_idx"]]):
            raise ValueError("exact sequence leakage between train and test")
        # This guard is intentionally NOT waived for clustered bootstrap.
        for side in ("train_idx", "test_idx"):
            frame = labels.iloc[arrays[side]].assign(exact=exact[arrays[side]])
            if frame.groupby("exact").genome_id.nunique().gt(1).any():
                raise ValueError("duplicate exact sequence representative within side")
    if "group_ids" in arrays:
        group_ids = np.asarray(arrays["group_ids"])
        if len(group_ids) != n:
            raise ValueError("bootstrap group ids do not match labels")
        # clustered_bootstrap: the clusters are a resampling unit, not an
        # isolation claim, so train/test may share one; every other purpose
        # (or none) keeps the strict leakage abort.
        purpose = str(arrays["purpose"]) if "purpose" in arrays else ""
        if purpose != "clustered_bootstrap" and \
                set(group_ids[arrays["train_idx"]]) & set(group_ids[arrays["test_idx"]]):
            raise ValueError("group leakage between train and test")


def _normalize_contract(contract: dict, split: str) -> dict:
    """Canonical contract view for frozen-compare.

    Pre-fix freezes recorded `seed` on every split although only random is
    seeded; on deterministic splits that key is read as the run-config
    fingerprint (`requested_seed`) so the real frozen artifacts stay
    verifiable. Values must still match exactly: any --seed drift keeps
    aborting a re-freeze as "frozen contract changed".
    """
    out = dict(contract)
    if split != "random" and "seed" in out:
        out["requested_seed"] = out.pop("seed")
    return out


def freeze(out_dir, name, arrays, index, contract):
    """An existing frozen split is read-only, including its provenance."""
    npz, csv, meta = (out_dir / (name + suffix) for suffix in (".npz", ".csv", ".json"))
    exists = [p.exists() for p in (npz, csv, meta)]
    if any(exists):
        if not all(exists):
            raise ValueError(f"incomplete frozen split {name}; use a new output directory")
        saved = _normalize_contract(json.loads(meta.read_text()), name)
        if saved != _normalize_contract(contract, name):
            raise ValueError(f"frozen contract changed for {name}; use a new output directory")
        with np.load(npz, allow_pickle=False) as saved:
            if set(saved.files) != set(arrays) or any(not np.array_equal(saved[k], v) for k, v in arrays.items()):
                raise ValueError(f"frozen indices changed for {name}")
        actual = pd.read_csv(csv, dtype=str, keep_default_na=False)
        if not actual.equals(index.astype(str)):
            raise ValueError(f"frozen index CSV changed for {name}")
        return
    out_dir.mkdir(parents=True, exist_ok=True)
    # A failed multi-file publication is detected as incomplete on the next run.
    np.savez(npz, **arrays)
    index.to_csv(csv, index=False)
    meta.write_text(json.dumps(contract, sort_keys=True, indent=2) + "\n")


def make_split(name, labels, genomes, args):
    development = genomes[genomes.holdout_reason.eq("")].reset_index(drop=True)
    group_of = dict(zip(development.genome_id, development.genome_id, strict=True))
    input_hashes = {}
    n_unmapped = 0
    if name == "random":
        sides = split_random(development, args.seed)
    elif name == "family":
        sides = split_family(development)
    elif name == "time":
        sides = split_time(development, args.time_cutoff, args.time_test_max)
    elif name == "genome_clonal":
        if args.clone_groups is None or not args.clone_groups.is_file():
            raise ValueError("genome_clonal requires a verified --clone-groups genome_id,cluster_id CSV")
        c = pd.read_csv(args.clone_groups, dtype=str, keep_default_na=False)
        group_col = "cluster_id" if "cluster_id" in c else "clone_group" if "clone_group" in c else None
        if group_col is None or not {"genome_id", group_col} <= set(c) \
                or c.genome_id.duplicated().any() or c[group_col].eq("").any():
            raise ValueError("invalid clone groups")
        group_of.update(dict(zip(c.genome_id, c[group_col], strict=True)))
        input_hashes["clone_groups"] = sha256_file(args.clone_groups)
        n_unmapped = len(set(development.genome_id) - set(c.genome_id))
        sides = grouped_sides(development, group_of)
    elif name == "mmseqs2_40":
        if args.cluster_tsv is None or args.inventory is None:
            raise ValueError("mmseqs2_40 needs --cluster-tsv native MMseqs output and --inventory")
        inv = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
        group_of = connected_genome_groups(inv, load_cluster_tsv(args.cluster_tsv), set(development.genome_id))
        input_hashes = {"cluster_tsv": sha256_file(args.cluster_tsv), "inventory": sha256_file(args.inventory)}
        sides = grouped_sides(development, group_of)
    elif name == "dedup95":
        if args.cluster_tsv is None or args.variants is None or not args.variants.is_file():
            raise ValueError("dedup95 needs --cluster-tsv native MMseqs 0.95 output and --variants amrfinder CSV")
        var = pd.read_csv(args.variants, dtype=str, keep_default_na=False)
        group_of = connected_allele_groups(var, load_cluster_tsv(args.cluster_tsv),
                                            set(development.genome_id))
        if not group_of:
            raise ValueError("dedup95 allele clusters cover no development genome "
                             "(variants allele_id vs cluster TSV members)")
        input_hashes = {"cluster_tsv": sha256_file(args.cluster_tsv), "variants": sha256_file(args.variants),
                        "min_seq_id": 0.95}
        sides = grouped_sides(development, group_of)
    elif name == "dedup95_purged":
        if args.cluster_tsv is None or args.variants is None or not args.variants.is_file():
            raise ValueError("dedup95_purged needs --cluster-tsv native MMseqs 0.95 output and --variants amrfinder CSV")
        _, saved, base_parts, gside = load_verified_base(labels, args)
        var = pd.read_csv(args.variants, dtype=str, keep_default_na=False)
        group_of = connected_allele_groups(var, load_cluster_tsv(args.cluster_tsv), set(development.genome_id))
        if not group_of:
            raise ValueError("dedup95_purged allele clusters cover no development genome "
                             "(variants allele_id vs cluster TSV members)")
        test_roots = {group_of[g] for g, s in gside.items() if s == "test" and g in group_of}
        purged = {g for g, s in gside.items()
                  if s == "train" and g in group_of and group_of[g] in test_roots}
        tr, te, ex = [], [], []
        for i, g in enumerate(development.genome_id):
            side = gside.get(g)
            if side == "test":
                te.append(i)
            elif side == "train" and g in purged:
                ex.append(i)
            elif side == "train":
                tr.append(i)
            else:
                ex.append(i)
        if not tr or not te:
            raise ValueError(f"dedup95_purged leaves an empty side: train={len(tr)} test={len(te)}")
        sides = {"train": np.array(tr, dtype=int), "test": np.array(te, dtype=int),
                 "excluded": np.array(ex, dtype=int)}
        input_hashes = {"base_split": args.base_split, "base_arrays_sha256": str(saved["arrays_sha256"]),
                        "cluster_tsv": sha256_file(args.cluster_tsv), "variants": sha256_file(args.variants),
                        "min_seq_id": 0.95}
    elif name == "genome_dedup95_purged":
        # Whole-genome near-duplicate purge: cluster TSV member/rep IDs are
        # genome_ids or BV-BRC contig accessions (see direct_genome_groups),
        # NOT allele_ids, and need no --variants. Never mix its TSV with the
        # allele-caliber dedup95_purged/dedup95_balanced branches.
        if args.cluster_tsv is None or not args.cluster_tsv.is_file():
            raise ValueError("genome_dedup95_purged needs --cluster-tsv native MMseqs "
                             "0.95 whole-genome output (member/rep are genome_ids "
                             "or .con. contig accessions)")
        _, saved, base_parts, gside = load_verified_base(labels, args)
        group_of = direct_genome_groups(load_cluster_tsv(args.cluster_tsv),
                                        set(development.genome_id))
        if not group_of:
            raise ValueError("genome_dedup95_purged clusters cover no development genome "
                             "(member/rep are genome_ids or .con. contig accessions, "
                             "not allele ids)")
        test_roots = {group_of[g] for g, s in gside.items() if s == "test" and g in group_of}
        purged = {g for g, s in gside.items()
                  if s == "train" and g in group_of and group_of[g] in test_roots}
        tr, te, ex = [], [], []
        for i, g in enumerate(development.genome_id):
            side = gside.get(g)
            if side == "test":
                te.append(i)
            elif side == "train" and g in purged:
                ex.append(i)
            elif side == "train":
                tr.append(i)
            else:
                ex.append(i)
        if not tr or not te:
            raise ValueError(f"genome_dedup95_purged leaves an empty side: "
                             f"train={len(tr)} test={len(te)}")

        def _root(g):
            return group_of.get(g, g)

        # fail closed: no surviving train genome may share a cluster root with test
        train_roots = {_root(g) for g in development.genome_id.iloc[tr]}
        side_roots = {_root(g) for g in development.genome_id.iloc[te]}
        if train_roots & side_roots:
            raise ValueError("genome_dedup95_purged cross-side cluster sharing survives the purge")
        sides = {"train": np.array(tr, dtype=int), "test": np.array(te, dtype=int),
                 "excluded": np.array(ex, dtype=int)}
        input_hashes = {"base_split": args.base_split, "base_arrays_sha256": str(saved["arrays_sha256"]),
                        "cluster_tsv": sha256_file(args.cluster_tsv),
                        "min_seq_id": 0.95 if args.min_seq_id is None else args.min_seq_id}
    elif name == "genome_ani99_grouped":
        # Grouped-bootstrap companion: the verified base partition is kept
        # verbatim (NO purge) and only the 99% whole-genome cluster roots are
        # attached as group_ids for cluster-aware resampling. Train/test MAY
        # share a cluster here — validate_arrays allows it only because the
        # arrays carry purpose=clustered_bootstrap.
        if args.cluster_tsv is None or not args.cluster_tsv.is_file():
            raise ValueError("genome_ani99_grouped needs --cluster-tsv native 0.99 "
                             "whole-genome output (member/rep are genome_ids "
                             "or .con. contig accessions)")
        _, saved, base_parts, gside = load_verified_base(labels, args)
        group_of = direct_genome_groups(load_cluster_tsv(args.cluster_tsv),
                                        set(development.genome_id))
        if not group_of:
            raise ValueError("genome_ani99_grouped clusters cover no development genome "
                             "(member/rep are genome_ids or .con. contig accessions, "
                             "not allele ids)")
        tr, te, ex = [], [], []
        for i, g in enumerate(development.genome_id):
            side = gside.get(g)
            if side == "test":
                te.append(i)
            elif side == "train":
                tr.append(i)
            else:
                ex.append(i)
        if not tr or not te:
            raise ValueError(f"genome_ani99_grouped leaves an empty side: "
                             f"train={len(tr)} test={len(te)}")
        # base partition kept verbatim — no purge, no reallocation
        sides = {"train": np.array(tr, dtype=int), "test": np.array(te, dtype=int),
                 "excluded": np.array(ex, dtype=int)}
        input_hashes = {"base_split": args.base_split, "base_arrays_sha256": str(saved["arrays_sha256"]),
                        "cluster_tsv": sha256_file(args.cluster_tsv),
                        "min_seq_id": 0.99 if args.min_seq_id is None else args.min_seq_id}
    elif name == "dedup95_balanced":
        if args.cluster_tsv is None or args.variants is None or not args.variants.is_file():
            raise ValueError("dedup95_balanced needs --cluster-tsv native MMseqs 0.95 output and --variants amrfinder CSV")
        _, saved, base_parts, gside = load_verified_base(labels, args)
        var = pd.read_csv(args.variants, dtype=str, keep_default_na=False)
        group_of = connected_allele_groups(var, load_cluster_tsv(args.cluster_tsv), set(development.genome_id))
        if not group_of:
            raise ValueError("dedup95_balanced allele clusters cover no development genome "
                             "(variants allele_id vs cluster TSV members)")
        # Allocation universe = base train+test genomes only; base excluded rows
        # (e.g. time's missing-year genomes) stay excluded verbatim and can
        # never be pulled back into train/test to inflate coverage.
        alloc_genomes = sorted(g for g, s in gside.items() if s in ("train", "test"))
        alloc_set = set(alloc_genomes)
        alloc_row = labels.genome_id.isin(alloc_set).to_numpy()
        cells = sorted(set(zip(labels.species[alloc_row], labels.drug[alloc_row])))
        cell_ix = {c: j for j, c in enumerate(cells)}
        row_cell = np.array([cell_ix[(s, d)] for s, d in zip(labels.species, labels.drug)])
        row_is_r = labels.sir.eq("R").to_numpy()
        cluster_key = {g: group_of.get(g, g) for g in alloc_genomes}
        roots = sorted(set(cluster_key.values()))
        root_ix = {r: i for i, r in enumerate(roots)}
        cid_of = {g: root_ix[cluster_key[g]] for g in alloc_genomes}
        dev_cid = np.array([cid_of.get(g, -1) for g in development.genome_id])
        gcode, uniq = pd.factorize(labels.genome_id)
        dev_pos = {g: i for i, g in enumerate(development.genome_id)}
        code_dev = np.array([dev_pos.get(g, -1) for g in uniq])
        rows = np.flatnonzero(alloc_row)
        n_cells = len(cells)
        flat = dev_cid[code_dev[gcode][rows]] * n_cells + row_cell[rows]
        Cmat = np.bincount(flat, minlength=len(roots) * n_cells).reshape(len(roots), n_cells)
        Rmat = np.bincount(flat[row_is_r[rows]], minlength=len(roots) * n_cells).reshape(len(roots), n_cells)
        test_rows = sorted(base_parts[1])
        n_t = np.bincount(row_cell[test_rows], minlength=n_cells)
        r_t = np.bincount(row_cell[test_rows][row_is_r[test_rows]], minlength=n_cells)
        test_mask, opt_record = optimize_cluster_split(Cmat.astype(np.float64),
                                                        Rmat.astype(np.float64), n_t, r_t)
        alloc_dev = np.flatnonzero(dev_cid >= 0)
        is_test = np.zeros(len(development), dtype=bool)
        is_test[alloc_dev] = test_mask[dev_cid[alloc_dev]]
        te = np.flatnonzero(is_test)
        tr = alloc_dev[~is_test[alloc_dev]]
        ex = np.flatnonzero(dev_cid < 0)  # development genomes base-excluded
        if not len(te) or not len(tr):
            raise ValueError(f"dedup95_balanced leaves an empty side: train={len(tr)} test={len(te)}")
        sides = {"train": tr, "test": te, "excluded": ex}
        cn_final = test_mask @ Cmat
        cr_final = test_mask @ Rmat
        pos = n_t > 0
        opt_record.update({
            "base_split": args.base_split,
            "test_fraction_target": len(test_rows) / len(rows),
            "test_fraction_actual": float(cn_final.sum()) / len(rows),
            "cell_count_max_rel_dev": float(np.max(np.abs(cn_final - n_t) / np.maximum(n_t, 1.0))),
            "cell_rs_max_abs_dev": (float(np.max(np.abs(cr_final[pos] / np.maximum(cn_final[pos], 1.0)
                                                     - r_t[pos] / n_t[pos]))) if pos.any() else 0.0),
        })
        input_hashes = {"base_split": args.base_split, "base_arrays_sha256": str(saved["arrays_sha256"]),
                        "cluster_tsv": sha256_file(args.cluster_tsv), "variants": sha256_file(args.variants),
                        "min_seq_id": 0.95}
    else:
        raise ValueError(f"unknown split {name}")
    assignment = {g: "excluded" for g in genomes.genome_id}
    for side, indices in sides.items():
        assignment.update({g: side for g in development.iloc[indices].genome_id})
    index = genomes.copy()
    index["split"] = index.genome_id.map(assignment)
    index["group_id"] = index.genome_id.map(lambda g: group_of.get(g, g))
    arrays = {side + "_idx": np.flatnonzero(labels.genome_id.map(assignment).eq(side))
              for side in ("train", "test", "excluded")}
    arrays["group_ids"] = np.array([str(group_of.get(g, g)) for g in labels.genome_id])
    arrays["labels_sha256"] = np.str_(sha256_file(args.labels))
    if name == "genome_ani99_grouped":
        # carried in the npz so validate_arrays can tell a resampling
        # grouping (shared clusters allowed) from an isolation claim
        arrays["purpose"] = np.str_("clustered_bootstrap")
    validate_arrays(labels, arrays)
    contract = {"schema_version": 2, "split": name, "sample_unit": "genome_id x drug",
                "labels_sha256": str(arrays["labels_sha256"]), "inputs": input_hashes,
                "time_cutoff": args.time_cutoff,
                "time_test_max": args.time_test_max, "test_fraction": 0.2,
                "holdout_policy": "exclude all nonempty holdout_reason",
                "family_policy": "pure TEM/SHV vs pure CTX-M; exclude co-carriers",
                "group_key": "cluster_id" if name in
                {"genome_clonal", "mmseqs2_40", "dedup95", "dedup95_purged",
                 "dedup95_balanced", "genome_dedup95_purged",
                 "genome_ani99_grouped"} else "genome_id",
                "purpose": ("clone_generalization" if name == "genome_clonal"
                            else "clustered_bootstrap" if name == "genome_ani99_grouped"
                            else "diagnostic")}
    if name == "random":
        # random is the only split the seed actually builds; only its contract
        # records `seed`.
        contract["seed"] = args.seed
    else:
        # Deterministic split: keep --seed only as a run-config fingerprint so
        # any CLI drift still aborts a re-freeze; it never seeds this split.
        contract["requested_seed"] = args.seed
    if name == "genome_clonal":
        contract["unmapped_singletons"] = n_unmapped
        contract["unmapped_policy"] = "genomes absent from clone groups form singleton groups"
    if name == "dedup95_balanced":
        contract["optimization"] = opt_record
    contract["arrays_sha256"] = arrays_sha256(arrays)
    return arrays, index, contract


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--splits", default=",".join(ALL_SPLITS))
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--time-cutoff", type=int, default=2017)
    ap.add_argument("--time-test-max", type=int, default=2023)
    ap.add_argument("--clone-groups", type=Path)
    ap.add_argument("--cluster-tsv", type=Path)
    ap.add_argument("--inventory", type=Path)
    ap.add_argument("--variants", type=Path, default=DEFAULT_VARIANTS,
                    help="amrfinder variants CSV (dedup95 allele_id mapping)")
    ap.add_argument("--base-split", default="random",
                    help="frozen base split name whose test set dedup95_purged / "
                         "genome_dedup95_purged keep verbatim")
    ap.add_argument("--base-split-dir", type=Path, default=DEFAULT_BASE_SPLIT_DIR)
    ap.add_argument("--min-seq-id", type=float, default=None,
                    help="identity threshold recorded in the genome-caliber "
                         "contract inputs (defaults: 0.95 genome_dedup95_purged, "
                         "0.99 genome_ani99_grouped; allele branches ignore it)")
    ap.add_argument("--allow-unavailable", action="store_true")
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.time_cutoff >= args.time_test_max:
        raise ValueError("time cutoff must precede test window end")
    labels, genomes = load_labels(args.labels)
    ready, status = {}, {}
    for name in args.splits.split(","):
        try:
            ready[name] = make_split(name, labels, genomes, args)
            arrays, _, _ = ready[name]
            status[name] = {"status": "READY", **{k: len(arrays[k + "_idx"]) for k in ("train", "test", "excluded")}}
        except (ValueError, FileNotFoundError) as exc:
            status[name] = {"status": "UNAVAILABLE", "reason": str(exc)}
            if not args.allow_unavailable:
                raise ValueError(f"{name}: {exc}") from exc
    for name, (arrays, index, contract) in ready.items():
        freeze(args.out_dir, name, arrays, index, contract)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    report = {"labels_sha256": sha256_file(args.labels), "splits": status,
              "benchmark_ready": all(s["status"] == "READY" for s in status.values()) and
              set(ALL_SPLITS) <= set(status)}
    (args.out_dir / "availability.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
