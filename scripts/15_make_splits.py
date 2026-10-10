#!/usr/bin/env python3
"""Stage 4 step 2: four frozen train/test splits over gene-genome pairs.

Input: data/processed/labels_gene_drug.csv (scripts/14_build_labels.py).
Unit of splitting = gene-genome pair (gene_seq_id); every drug row of a pair
lands on the same side. Outputs per split, in data/processed/splits/:

  {split}.npz   train_idx / test_idx / excluded_idx : int row indices into the
                labels csv (row order at save time) + labels_sha256 for
                integrity; {split}.csv : pair-level index
                (gene_seq_id, species, family, collection_year, split).

Splits (proposal s5):
  random      80/20 over pairs, seeded shuffle (test = ceil(0.2 * n)).
  mmseqs2_40  whole-cluster split at 40% identity -- mmseqs2 easy-linclust
              --min-seq-id 0.4 --cov-mode 1 -c 0.8 over the gene FASTA
              (headers = gene_seq_id); greedy largest-cluster-first fill of the
              20% test bucket. Sequences/clusters come from --fasta; a
              precomputed member\\tcluster TSV can be passed via --cluster-tsv
              (or reused from the cache) when mmseqs2 is unavailable.
  family      train = TEM + SHV, test = CTX-M; all other families excluded.
  time        collection_year <= 2023 train, 2024-2026 test, missing/out-of-
              window years excluded from the split.

Frozen-split reproducibility (QSAR gnn_01 style): every split is rebuilt a
second time from the same inputs and compared against the files on disk --
array mismatch, csv mismatch or a changed labels file aborts the run with a
non-zero exit (no silent continuation).

Usage (repo root):
  .venv/bin/python scripts/15_make_splits.py
  .venv/bin/python scripts/15_make_splits.py --splits random,family
  .venv/bin/python scripts/15_make_splits.py --cluster-tsv precomputed.tsv
"""

from __future__ import annotations

import argparse
import hashlib
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data" / "processed" / "labels_gene_drug.csv"
DEFAULT_OUT_DIR = REPO / "data" / "processed" / "splits"
DEFAULT_FASTA = REPO / "data" / "processed" / "gene_sequences.fa"
ALL_SPLITS = ("random", "mmseqs2_40", "family", "time")

RANDOM_SEED = 42
TEST_FRAC = 0.2
MMSEQS_MIN_ID = 0.4
MMSEQS_COV_MODE = 1
MMSEQS_COV = 0.8
TRAIN_FAMILIES = ("TEM", "SHV")
TEST_FAMILIES = ("CTX-M",)
TIME_TRAIN_MAX = 2023
TIME_TEST_MAX = 2026

PAIR_COLS = ["gene_seq_id", "species", "family", "collection_year"]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_labels(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(labels rows, pair-level table in first-appearance order).

    Aborts if family/collection_year disagree between rows of one pair --
    a pair must be splittable as one unit.
    """
    labels = pd.read_csv(path, dtype=str, keep_default_na=False)
    for col in ("gene_seq_id", "family", "collection_year"):
        if col not in labels.columns:
            raise SystemExit(f"frozen split input '{path}' lacks column '{col}'")
    pair = labels.drop_duplicates("gene_seq_id", keep="first")[PAIR_COLS].reset_index(drop=True)

    fam_sets = labels.groupby("gene_seq_id")["family"].agg(lambda s: set(s))
    bad_fam = [gid for gid, s in fam_sets.items() if len(s) > 1]
    year_sets = labels.groupby("gene_seq_id")["collection_year"].agg(
        lambda s: {y for y in s if y}
    )
    bad_year = [gid for gid, s in year_sets.items() if len(s) > 1]
    if bad_fam or bad_year:
        raise SystemExit(
            f"pair-level metadata inconsistent (family: {bad_fam[:5]}, "
            f"year: {bad_year[:5]}) -- aborting"
        )
    return labels, pair


def _parse_year(text: str) -> int | None:
    text = (text or "").strip()
    if not text:
        return None
    try:
        return int(float(text))
    except ValueError:
        return None


def split_random(pair: pd.DataFrame, seed: int = RANDOM_SEED) -> dict[str, np.ndarray]:
    n = len(pair)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)
    n_test = math.ceil(TEST_FRAC * n)
    return {
        "train": np.sort(perm[n_test:]),
        "test": np.sort(perm[:n_test]),
        "excluded": np.array([], dtype=np.int64),
    }


def split_family(pair: pd.DataFrame) -> dict[str, np.ndarray]:
    fam = pair["family"].to_numpy()
    train = np.flatnonzero(np.isin(fam, TRAIN_FAMILIES))
    test = np.flatnonzero(np.isin(fam, TEST_FAMILIES))
    if len(train) == 0 or len(test) == 0:
        raise SystemExit(
            f"family split empty (train={len(train)} test={len(test)}) -- "
            f"need {'+'.join(TRAIN_FAMILIES)} and {'+'.join(TEST_FAMILIES)} pairs"
        )
    excluded = np.setdiff1d(np.arange(len(pair)), np.concatenate([train, test]))
    return {"train": train, "test": test, "excluded": excluded}


def split_time(pair: pd.DataFrame) -> dict[str, np.ndarray]:
    years = [_parse_year(y) for y in pair["collection_year"]]
    train, test, excluded = [], [], []
    for i, year in enumerate(years):
        if year is None or year > TIME_TEST_MAX:
            excluded.append(i)
        elif year <= TIME_TRAIN_MAX:
            train.append(i)
        else:  # 2024..TIME_TEST_MAX
            test.append(i)
    if len(train) == 0 or len(test) == 0:
        raise SystemExit(
            f"time split empty (train={len(train)} test={len(test)}) -- "
            "check collection_year coverage"
        )
    return {
        "train": np.asarray(train, dtype=np.int64),
        "test": np.asarray(test, dtype=np.int64),
        "excluded": np.asarray(excluded, dtype=np.int64),
    }


# ---------------------------------------------------------------- mmseqs2

def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name, chunks = None, []
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name, chunks = line[1:].split()[0], []
            elif name is not None:
                chunks.append(line)
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


def load_cluster_tsv(path: Path) -> dict[str, str]:
    """member -> cluster id (col1 member, col2 representative; extra cols ok)."""
    clusters: dict[str, str] = {}
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 2:
                raise SystemExit(f"cluster tsv needs >=2 columns: {path}")
            clusters[fields[0]] = fields[1]
    return clusters


def run_mmseqs(fasta: Path, out_tsv: Path, mmseqs_bin: str, workdir: Path) -> None:
    """mmseqs2 easy-linclust at 40% identity (cluster-split parameters)."""
    binary = shutil.which(mmseqs_bin)
    if binary is None:
        raise SystemExit(
            f"mmseqs2 binary '{mmseqs_bin}' not found and no --cluster-tsv / "
            "cached clusters available -- install mmseqs2 or pass a TSV"
        )
    tmp = workdir / "mmseqs_tmp"
    cmd = [
        binary, "easy-linclust", str(fasta), str(out_tsv), str(tmp),
        "--min-seq-id", str(MMSEQS_MIN_ID),
        "--cov-mode", str(MMSEQS_COV_MODE),
        "-c", str(MMSEQS_COV),
    ]
    print(f"[15] running: {' '.join(cmd)}")
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(
            f"mmseqs2 failed (rc={proc.returncode}): {proc.stderr[-2000:]}"
        )


def greedy_cluster_split(
    cluster_of: dict[str, str], ordered_ids: list[str], test_frac: float = TEST_FRAC
) -> dict[str, list[str]]:
    """Whole-cluster assignment, largest cluster first, closest to 1-test_frac.

    Deterministic: clusters sorted by (-size, cluster_id); ties prefer train.
    """
    groups: dict[str, list[str]] = {}
    for gid in ordered_ids:
        cid = cluster_of.get(gid)
        if cid is not None:
            groups.setdefault(cid, []).append(gid)
    train: list[str] = []
    test: list[str] = []
    assigned = 0
    target_train = 1.0 - test_frac
    for cid in sorted(groups, key=lambda c: (-len(groups[c]), c)):
        members = groups[cid]
        size = len(members)
        frac_if_train = (len(train) + size) / (assigned + size)
        frac_if_test = len(train) / (assigned + size)
        if abs(frac_if_train - target_train) <= abs(frac_if_test - target_train):
            train.extend(members)
        else:
            test.extend(members)
        assigned += size
    return {"train": train, "test": test}


def split_mmseqs(
    pair: pd.DataFrame,
    fasta: Path,
    cluster_tsv: Path | None,
    cache_tsv: Path,
    mmseqs_bin: str,
    recluster: bool,
) -> dict[str, np.ndarray]:
    """Cluster-level split; sequences not in the FASTA/cluster TSV are excluded."""
    if cluster_tsv is not None:
        clusters = load_cluster_tsv(cluster_tsv)
    elif cache_tsv.is_file() and not recluster:
        print(f"[15] using cached clusters {cache_tsv}")
        clusters = load_cluster_tsv(cache_tsv)
    else:
        if not fasta.is_file():
            raise SystemExit(f"gene FASTA required for mmseqs2_40 split: {fasta}")
        cache_tsv.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="mmseqs15_") as work:
            run_mmseqs(fasta, cache_tsv, mmseqs_bin, Path(work))
        clusters = load_cluster_tsv(cache_tsv)

    ordered = pair["gene_seq_id"].tolist()
    eligible = [gid for gid in ordered if gid in clusters]
    excluded = [i for i, gid in enumerate(ordered) if gid not in clusters]
    sides = greedy_cluster_split(clusters, eligible, TEST_FRAC)
    pos = {gid: i for i, gid in enumerate(ordered)}
    return {
        "train": np.asarray([pos[g] for g in sides["train"]], dtype=np.int64),
        "test": np.asarray([pos[g] for g in sides["test"]], dtype=np.int64),
        "excluded": np.asarray(sorted(excluded), dtype=np.int64),
    }


# ---------------------------------------------------------------- io / verify

def pair_sides(pair: pd.DataFrame, sides: dict[str, np.ndarray]) -> pd.DataFrame:
    out = pair.copy()
    label = np.full(len(pair), "excluded", dtype=object)
    label[sides["train"]] = "train"
    label[sides["test"]] = "test"
    out["split"] = label
    return out


def rows_for_pairs(labels: pd.DataFrame, pair: pd.DataFrame,
                   sides: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Expand pair positions to label-row indices (order = labels csv order)."""
    pair_pos_of_row = labels["gene_seq_id"].map(
        {gid: i for i, gid in enumerate(pair["gene_seq_id"])}
    ).to_numpy()
    out = {}
    for name, idx in sides.items():
        keep = np.isin(pair_pos_of_row, idx)
        out[name] = np.flatnonzero(keep).astype(np.int64)
    return out


def check_disjoint(n_rows: int, row_idx: dict[str, np.ndarray]) -> None:
    sizes = sum(len(v) for v in row_idx.values())
    union = set().union(*(set(v.tolist()) for v in row_idx.values()))
    if sizes != len(union) or len(union) != n_rows:
        raise SystemExit(
            f"splits overlap or leave rows out: sizes={sizes}, union={len(union)}, "
            f"n_rows={n_rows} -- aborting"
        )


def write_split(out_dir: Path, name: str, pair: pd.DataFrame,
                sides: dict[str, np.ndarray], row_idx: dict[str, np.ndarray],
                labels_sha: str) -> tuple[Path, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    npz_path = out_dir / f"{name}.npz"
    csv_path = out_dir / f"{name}.csv"
    np.savez(
        npz_path,
        train_idx=row_idx["train"],
        test_idx=row_idx["test"],
        excluded_idx=row_idx["excluded"],
        labels_sha256=np.str_(labels_sha),
    )
    pair_sides(pair, sides).to_csv(csv_path, index=False)
    return npz_path, csv_path


def verify_split(out_dir: Path, name: str, expected_rows: dict[str, np.ndarray],
                 expected_csv: pd.DataFrame, labels_sha: str) -> None:
    """Reload from disk and abort on any mismatch (frozen-split contract)."""
    npz_path = out_dir / f"{name}.npz"
    csv_path = out_dir / f"{name}.csv"
    if not npz_path.is_file() or not csv_path.is_file():
        raise SystemExit(f"frozen split '{name}' missing on disk ({npz_path}) -- aborting")
    saved = np.load(npz_path)
    for key in ("train_idx", "test_idx", "excluded_idx"):
        if not np.array_equal(saved[key], expected_rows[key]):
            raise SystemExit(
                f"frozen split '{name}' reproducibility check FAILED ({key}): "
                "rebuilt indices differ from the saved file -- aborting"
            )
    if str(saved["labels_sha256"]) != labels_sha:
        raise SystemExit(
            f"frozen split '{name}': labels file sha256 changed since the split "
            "was frozen -- rebuild all splits (or restore the labels) -- aborting"
        )
    saved_csv = pd.read_csv(csv_path, dtype=str, keep_default_na=False)
    if not expected_csv.reset_index(drop=True).equals(saved_csv):
        raise SystemExit(
            f"frozen split '{name}' reproducibility check FAILED (csv): "
            "rebuilt pair-level index differs from the saved file -- aborting"
        )
    print(f"[15] {name}: verify OK "
          f"train={len(expected_rows['train_idx'])} "
          f"test={len(expected_rows['test_idx'])} "
          f"excluded={len(expected_rows['excluded_idx'])} rows")


# ---------------------------------------------------------------- main

def build_split(name: str, pair: pd.DataFrame, args: argparse.Namespace,
                cache_tsv: Path) -> dict[str, np.ndarray]:
    if name == "random":
        return split_random(pair, args.seed)
    if name == "family":
        return split_family(pair)
    if name == "time":
        return split_time(pair)
    if name == "mmseqs2_40":
        return split_mmseqs(pair, args.fasta, args.cluster_tsv, cache_tsv,
                            args.mmseqs_bin, args.recluster)
    raise SystemExit(f"unknown split '{name}'")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="build four frozen splits (stage 4 step 15)")
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--fasta", type=Path, default=DEFAULT_FASTA,
                    help="gene FASTA, headers = gene_seq_id (mmseqs2_40 input)")
    ap.add_argument("--cluster-tsv", type=Path, default=None,
                    help="precomputed member<TAB>cluster TSV instead of running mmseqs2")
    ap.add_argument("--mmseqs-bin", default="mmseqs")
    ap.add_argument("--recluster", action="store_true", help="ignore cached clusters")
    ap.add_argument("--seed", type=int, default=RANDOM_SEED)
    ap.add_argument("--splits", default=",".join(ALL_SPLITS),
                    help="comma-separated subset of: " + ",".join(ALL_SPLITS))
    args = ap.parse_args(argv)

    if not args.labels.is_file():
        print(f"ERROR: labels not found: {args.labels} (run scripts/14 first)", file=sys.stderr)
        return 2
    requested = [s.strip() for s in args.splits.split(",") if s.strip()]
    unknown = [s for s in requested if s not in ALL_SPLITS]
    if unknown:
        print(f"ERROR: unknown split(s): {unknown}; choices {list(ALL_SPLITS)}",
              file=sys.stderr)
        return 2

    labels, pair = load_labels(args.labels)
    labels_sha = sha256_file(args.labels)
    cache_tsv = args.out_dir / "mmseqs2_40_clusters.tsv"
    n_rows = len(labels)
    print(f"[15] labels={n_rows} rows, {len(pair)} gene-genome pairs, "
          f"sha256={labels_sha[:12]}")

    for name in requested:
        sides = build_split(name, pair, args, cache_tsv)          # build #1
        row_idx = rows_for_pairs(labels, pair, sides)
        check_disjoint(n_rows, row_idx)
        write_split(args.out_dir, name, pair, sides, row_idx, labels_sha)

        sides2 = build_split(name, pair, args, cache_tsv)         # build #2 (re-run)
        row_idx2 = rows_for_pairs(labels, pair, sides2)
        for key in ("train", "test", "excluded"):
            if not np.array_equal(row_idx[key], row_idx2[key]):
                raise SystemExit(
                    f"frozen split '{name}' reproducibility check FAILED "
                    f"({key} not deterministic) -- aborting"
                )
        verify_split(
            args.out_dir, name,
            {"train_idx": row_idx["train"], "test_idx": row_idx["test"],
             "excluded_idx": row_idx["excluded"]},
            pair_sides(pair, sides), labels_sha,
        )
        print(f"[15] {name}: saved {args.out_dir / (name + '.npz')} "
              f"+ {name}.csv (pairs: train={len(sides['train'])} "
              f"test={len(sides['test'])} excluded={len(sides['excluded'])})")
    print("[15] all requested splits frozen and verified")
    return 0


if __name__ == "__main__":
    sys.exit(main())
