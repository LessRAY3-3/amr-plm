#!/usr/bin/env python3
"""Pool ESMC-6B allele embeddings into per-genome features (dedup-aware).

Reuses embed_02_genome_pool.pool_genome_features / save_pool / universe
logic and the 17b_embed_alleles.protein_allele_rows call filter. The 6B
allele cache (embed_01_extract_esmc6b) stores one row per unique sequence
(342 of 354; first-id-wins), but genomes may still call the 12 dropped twin
ids (e.g. KPC-3 shares its sequence with KPC), so every FASTA id is
re-expanded to its unique-sequence representative embedding before pooling.
With the expansion, n_alleles_used matches the 600M convention (all 354 ids
resolve); zero-despite-bla must stay 0.

No torch needed (reads the 6B allele cache only).
Usage (repo root): .venv/bin/python scripts/embed_02_genome_pool_esmc6b.py
"""
from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import read_fasta, sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_ALLELE_NPZ = REPO / "results/embeddings/esmc6b_allele.npz"
DEFAULT_FASTA = REPO / "data/processed/allele_seqs.fa"
DEFAULT_VARIANTS = REPO / "data/processed/amrfinder_variants.csv"
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_OUT = REPO / "results/embeddings/genome_features_esmc6b.npz"


def _load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def expand_to_fasta(allele_ids: list[str], embeddings: np.ndarray,
                    records: dict[str, str]) -> tuple[list[str], np.ndarray]:
    """Map every FASTA id to the embedding of its unique-sequence representative."""
    lookup = dict(zip(allele_ids, embeddings))
    missing_in_cache = [i for i in allele_ids if i not in records]
    if missing_in_cache:
        raise ValueError(f"cache ids not present in FASTA: {missing_in_cache[:10]}")
    seq_to_rep: dict[str, str] = {}
    for i in allele_ids:  # cache order is first-id-wins dedup -> first rep wins
        seq_to_rep.setdefault(records[i], i)
    full_ids = list(records)
    expanded: list[np.ndarray] = []
    for fid in full_ids:
        rep = seq_to_rep.get(records[fid])
        if rep is None:
            raise ValueError(f"FASTA id has no unique-sequence representative: {fid}")
        expanded.append(lookup[rep])
    return full_ids, np.stack(expanded).astype(np.float32)


def build(
    allele_npz: Path = DEFAULT_ALLELE_NPZ,
    fasta_path: Path = DEFAULT_FASTA,
    variants_path: Path = DEFAULT_VARIANTS,
    labels_path: Path | None = DEFAULT_LABELS,
    out_path: Path = DEFAULT_OUT,
) -> dict:
    m02 = _load_script("amr_02_pool", Path(__file__).resolve().parent
                       / "embed_02_genome_pool.py")
    m17 = m02.allele_module()
    with np.load(allele_npz, allow_pickle=False) as data:
        cache_ids = data["ids"].astype(str).tolist()
        embeddings = data["embedding"].astype(np.float32)
        cache_sha = str(data["sha256"])
        model = str(data["model"]) if "model" in data.files else ""
    if embeddings.ndim != 2 or embeddings.shape[0] != len(cache_ids):
        raise ValueError("allele cache id/embedding shape mismatch")
    if len(set(cache_ids)) != len(cache_ids):
        raise ValueError("duplicate ids in allele cache")
    records = read_fasta(fasta_path)
    fasta_sha = sha256_file(fasta_path)
    if cache_sha != fasta_sha:
        raise ValueError(f"allele cache sha {cache_sha[:12]} != FASTA sha {fasta_sha[:12]}")
    full_ids, full_emb = expand_to_fasta(cache_ids, embeddings, records)

    variants = pd.read_csv(variants_path, dtype=str, keep_default_na=False)
    rows = m17.protein_allele_rows(variants)
    pairs = list(zip(rows["genome_id"].astype(str), rows["allele_id"].astype(str), strict=True))
    universe = m02.genome_universe(variants, labels_path)

    pool = m02.pool_genome_features(full_ids, full_emb, pairs, universe)
    m02.save_pool(out_path, pool, sha256_file(allele_npz), sha256_file(variants_path),
                  sha256_file(labels_path) if labels_path is not None else "")
    n_partial = int(((pool["has_bla"] == 1) & (pool["n_alleles_used"] < pool["n_alleles"])).sum())
    return {
        "model": model,
        "n_allele_cache_rows": len(cache_ids),
        "n_allele_fasta_ids": len(full_ids),
        "n_genomes": len(universe),
        "n_with_bla": int(pool["has_bla"].sum()),
        "n_without_bla": int((pool["has_bla"] == 0).sum()),
        "n_zero_despite_bla": int(((pool["has_bla"] == 1) & (pool["n_alleles_used"] == 0)).sum()),
        "n_partial_despite_bla": n_partial,
        "dim": int(pool["features"].shape[1]),
        "out": str(out_path),
        "out_sha256": sha256_file(out_path),
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--allele-npz", type=Path, default=DEFAULT_ALLELE_NPZ)
    ap.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    ap.add_argument("--variants", type=Path, default=DEFAULT_VARIANTS)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args(argv)

    for path in (args.allele_npz, args.fasta, args.variants):
        if not path.is_file():
            raise SystemExit(f"input not found: {path}")
    labels_path: Path | None = args.labels if str(args.labels) else None
    if labels_path is not None and not labels_path.is_file():
        raise SystemExit(f"labels not found: {labels_path}")

    stats = build(args.allele_npz, args.fasta, args.variants, labels_path, args.out)
    print(
        "[embed_02_6b] cache_rows={n_allele_cache_rows} fasta_ids={n_allele_fasta_ids} "
        "genomes={n_genomes} has_bla={n_with_bla} no_bla={n_without_bla} "
        "zero_despite_bla={n_zero_despite_bla} partial_despite_bla={n_partial_despite_bla} "
        "dim={dim} sha256={out_sha256}".format(**stats),
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
