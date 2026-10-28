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
    if "group_ids" in arrays:
        group_ids = np.asarray(arrays["group_ids"])
        if len(group_ids) != n:
            raise ValueError("bootstrap group ids do not match labels")
        if set(group_ids[arrays["train_idx"]]) & set(group_ids[arrays["test_idx"]]):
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
        base_npz = args.base_split_dir / f"{args.base_split}.npz"
        base_meta = args.base_split_dir / f"{args.base_split}.json"
        if not base_npz.is_file() or not base_meta.is_file():
            raise ValueError(f"dedup95_purged needs frozen base split {args.base_split} in {args.base_split_dir}")
        saved = json.loads(base_meta.read_text())
        labels_sha = sha256_file(args.labels)
        if saved.get("split") != args.base_split or saved.get("labels_sha256") != labels_sha:
            raise ValueError("dedup95_purged base contract does not match --base-split/--labels")
        with np.load(base_npz, allow_pickle=False) as base:
            base_arrays = {k: base[k].copy() for k in base.files}
        if not {"train_idx", "test_idx", "excluded_idx", "labels_sha256"} <= set(base_arrays):
            raise ValueError("dedup95_purged base arrays incomplete")
        if str(base_arrays["labels_sha256"]) != labels_sha:
            raise ValueError("dedup95_purged base npz labels_sha256 mismatch")
        if saved.get("arrays_sha256") != arrays_sha256(base_arrays):
            raise ValueError("dedup95_purged base arrays_sha256 mismatch")
        base_parts = []
        for key in ("train_idx", "test_idx", "excluded_idx"):
            arr = np.asarray(base_arrays[key])
            if arr.ndim != 1 or arr.dtype.kind not in "iu" or ((arr < 0) | (arr >= len(labels))).any():
                raise ValueError(f"dedup95_purged base invalid array: {key}")
            if len(set(arr.tolist())) != len(arr):
                raise ValueError(f"dedup95_purged base duplicate index: {key}")
            base_parts.append(set(arr.tolist()))
        if sum(map(len, base_parts)) != len(set().union(*base_parts)) \
                or len(set().union(*base_parts)) != len(labels):
            raise ValueError("dedup95_purged base arrays do not partition the labels")
        if not base_parts[1]:
            raise ValueError("dedup95_purged base split has an empty test set")
        gside = {}
        for side, part in zip(("train", "test", "excluded"), base_parts, strict=True):
            for r in part:
                g = labels.genome_id.iloc[r]
                if gside.setdefault(g, side) != side:
                    raise ValueError("dedup95_purged base split is not genome-consistent")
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
    validate_arrays(labels, arrays)
    contract = {"schema_version": 2, "split": name, "sample_unit": "genome_id x drug",
                "labels_sha256": str(arrays["labels_sha256"]), "inputs": input_hashes,
                "time_cutoff": args.time_cutoff,
                "time_test_max": args.time_test_max, "test_fraction": 0.2,
                "holdout_policy": "exclude all nonempty holdout_reason",
                "family_policy": "pure TEM/SHV vs pure CTX-M; exclude co-carriers",
                "group_key": "cluster_id" if name in
                {"genome_clonal", "mmseqs2_40", "dedup95", "dedup95_purged"} else "genome_id",
                "purpose": "clone_generalization" if name == "genome_clonal" else "diagnostic"}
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
                    help="frozen base split name whose test set dedup95_purged keeps")
    ap.add_argument("--base-split-dir", type=Path, default=DEFAULT_BASE_SPLIT_DIR)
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
