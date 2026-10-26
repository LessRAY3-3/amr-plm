#!/usr/bin/env python3
"""Pool per-allele ESMC embeddings into per-genome features (stage 4 pLM half).

Inputs:
  results/embeddings/esmc600m_allele.npz   (ids + 1152-dim embeddings + sha256)
  data/processed/amrfinder_variants.csv     (bla protein-allele calls per genome)
  data/processed/audit_v3/labels_genome_drug.csv  (genome universe, optional;
                          pass --labels '' to disable it explicitly)

Feature contract per genome: mean of the embeddings of its observed bla
allele ids (deduplicated per genome). Genomes with no bla protein call get a
zero vector with has_bla=0; genomes with bla calls whose alleles are all
absent from the cache get a zero vector with has_bla=1 and
n_alleles_used=0 (never silently averaged over a partial subset without a
count). Output npz keeps genome_ids + features + flags + input sha256 chain.

No torch needed (reads the embed_01 cache only).
Usage (repo root): .venv/bin/python scripts/embed_02_genome_pool.py
"""
from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_ALLELE_NPZ = REPO / "results/embeddings/esmc600m_allele.npz"
DEFAULT_VARIANTS = REPO / "data/processed/amrfinder_variants.csv"
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_OUT = REPO / "results/embeddings/genome_features_esmc600m.npz"

_M17 = None


def allele_module():
    """Load 17b_embed_alleles for the shared bla-allele row filter."""
    global _M17
    if _M17 is None:
        path = Path(__file__).resolve().parent / "17b_embed_alleles.py"
        spec = importlib.util.spec_from_file_location("amr_17b_alleles", path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        _M17 = module
    return _M17


def load_allele_cache(path: Path) -> tuple[list[str], np.ndarray, str]:
    with np.load(path, allow_pickle=False) as data:
        ids = data["ids"].astype(str).tolist()
        embedding = data["embedding"].astype(np.float32)
        sha = str(data["sha256"])
    if embedding.ndim != 2 or embedding.shape[0] != len(ids):
        raise ValueError("allele cache id/embedding shape mismatch")
    if len(set(ids)) != len(ids):
        raise ValueError("duplicate ids in allele cache")
    if not sha:
        raise ValueError("allele cache missing sha256")
    return ids, embedding, sha


def genome_universe(variants: pd.DataFrame, labels_path: Path | None) -> list[str]:
    """Sorted union of label genomes and variant-table genomes."""
    genomes = set(variants["genome_id"].astype(str))
    if labels_path is not None:
        labels = pd.read_csv(labels_path, dtype=str, keep_default_na=False,
                             usecols=["genome_id"])
        genomes |= set(labels["genome_id"])
    return sorted(genomes)


def pool_genome_features(
    allele_ids: list[str],
    embeddings: np.ndarray,
    pairs: list[tuple[str, str]],
    universe: list[str],
) -> dict[str, np.ndarray]:
    """Mean-pool allele embeddings per genome over the given id universe.

    pairs: (genome_id, allele_id) rows of bla protein-allele calls.
    """
    if embeddings.ndim != 2 or embeddings.shape[0] != len(allele_ids):
        raise ValueError("embeddings shape must be (n_alleles, dim) aligned to allele_ids")
    dim = embeddings.shape[1]
    lookup = {allele: embeddings[i] for i, allele in enumerate(allele_ids)}
    index = {genome: i for i, genome in enumerate(universe)}
    if len(index) != len(universe):
        raise ValueError("duplicate genome ids in universe")

    present: dict[str, set[str]] = {g: set() for g in universe}
    for genome, allele in pairs:
        if genome in present:
            present[genome].add(allele)

    features = np.zeros((len(universe), dim), dtype=np.float32)
    has_bla = np.zeros(len(universe), dtype=np.int64)
    n_alleles = np.zeros(len(universe), dtype=np.int64)
    n_used = np.zeros(len(universe), dtype=np.int64)
    for genome, alleles in present.items():
        if not alleles:
            continue
        i = index[genome]
        used = [lookup[a] for a in sorted(alleles) if a in lookup]
        has_bla[i] = 1
        n_alleles[i] = len(alleles)
        n_used[i] = len(used)
        if used:
            features[i] = np.mean(np.stack(used), axis=0).astype(np.float32)
    return {
        "genome_ids": np.asarray(universe, dtype=np.str_),
        "features": features,
        "has_bla": has_bla,
        "n_alleles": n_alleles,
        "n_alleles_used": n_used,
    }


def save_pool(path: Path, pool: dict[str, np.ndarray], allele_sha: str,
              variants_sha: str, labels_sha: str) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "wb") as fh:
        np.savez(
            fh,
            **pool,
            sha256=np.str_(allele_sha),
            variants_sha256=np.str_(variants_sha),
            labels_sha256=np.str_(labels_sha),
        )
    tmp.replace(path)


def pool_is_fresh(path: Path, allele_sha: str, variants_sha: str, n_genomes: int) -> bool:
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        return False
    try:
        with np.load(path, allow_pickle=False) as data:
            return (
                str(data["sha256"]) == allele_sha
                and str(data["variants_sha256"]) == variants_sha
                and len(data["genome_ids"]) == n_genomes
            )
    except Exception:
        return False


def build(
    allele_npz: Path = DEFAULT_ALLELE_NPZ,
    variants_path: Path = DEFAULT_VARIANTS,
    labels_path: Path | None = DEFAULT_LABELS,
    out_path: Path = DEFAULT_OUT,
) -> dict:
    m17 = allele_module()
    allele_ids, embeddings, _fasta_sha = load_allele_cache(allele_npz)
    variants = pd.read_csv(variants_path, dtype=str, keep_default_na=False)
    rows = m17.protein_allele_rows(variants)
    pairs = list(zip(rows["genome_id"].astype(str), rows["allele_id"].astype(str), strict=True))
    universe = genome_universe(variants, labels_path)

    pool = pool_genome_features(allele_ids, embeddings, pairs, universe)
    allele_sha = sha256_file(allele_npz)
    variants_sha = sha256_file(variants_path)
    labels_sha = sha256_file(labels_path) if labels_path is not None else ""
    save_pool(out_path, pool, allele_sha, variants_sha, labels_sha)
    return {
        "n_genomes": len(universe),
        "n_with_bla": int(pool["has_bla"].sum()),
        "n_without_bla": int((pool["has_bla"] == 0).sum()),
        "n_zero_despite_bla": int(((pool["has_bla"] == 1) & (pool["n_alleles_used"] == 0)).sum()),
        "dim": int(pool["features"].shape[1]),
        "out": str(out_path),
        "out_sha256": sha256_file(out_path),
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--allele-npz", type=Path, default=DEFAULT_ALLELE_NPZ)
    ap.add_argument("--variants", type=Path, default=DEFAULT_VARIANTS)
    ap.add_argument("--labels", default=str(DEFAULT_LABELS),
                    help="labels CSV defining the genome universe "
                         "(pass '' to disable the labels universe)")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args(argv)

    for path in (args.allele_npz, args.variants):
        if not path.is_file():
            raise SystemExit(f"input not found: {path}")
    labels_path: Path | None = Path(args.labels) if args.labels else None
    if labels_path is not None and not labels_path.is_file():
        raise SystemExit(f"labels not found: {labels_path}")

    allele_sha = sha256_file(args.allele_npz)
    variants_sha = sha256_file(args.variants)
    n_universe = len(genome_universe(
        pd.read_csv(args.variants, dtype=str, keep_default_na=False,
                    usecols=["genome_id"]),
        labels_path,
    ))
    if not args.force and pool_is_fresh(args.out, allele_sha, variants_sha, n_universe):
        print(f"[embed_02] cache fresh, skip: {args.out}", flush=True)
        return 0

    stats = build(args.allele_npz, args.variants, labels_path, args.out)
    print(
        "[embed_02] genomes={n_genomes} has_bla={n_with_bla} no_bla={n_without_bla} "
        "zero_despite_bla={n_zero_despite_bla} dim={dim} sha256={out_sha256}".format(**stats),
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
