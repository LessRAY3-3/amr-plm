#!/usr/bin/env python3
"""Bla-family ablation pools: no-bla / bla-only genome feature npz (mechanism check).

Rebuilds two variant feature sets with embed_02_genome_pool.pool_genome_features
over the same inputs (17b protein_allele_rows from amrfinder_variants.csv +
results/embeddings/esmc600m_allele.npz):

  no_bla   — pool only NON-bla-family alleles (bla-family calls excluded)
  bla_only — pool only bla-family alleles

Family definition (data recon 2026-10-24): 17b protein_allele_rows are 100%
class BETA-LACTAM (gene_symbol prefix "bla", 43,255 rows, 355 unique
allele_ids). Family token = leading alphabetic run of allele_id, uppercased
("CTX-M-15"->"CTX", "OKP-B-6"->"OKP"). BLA_FAMILIES enumerates all 33 tokens
observed in the allele universe; every token is a β-lactamase family (BLDB /
AMRFinder BETA-LACTAM), so bla_only reproduces the full pool bitwise and
no_bla retains zero alleles. has_bla and the genome universe stay identical to
the full pool (QC contract: only the pooling composition differs);
n_alleles / n_alleles_used recount the retained subset.

Outputs (same key structure as genome_features_esmc600m.npz):
  results/embeddings/genome_features_esmc600m_no_bla.npz
  results/embeddings/genome_features_esmc600m_bla_only.npz
plus <stem>.sha256 sidecars (sha256sum format). No torch; cache read only.
Usage (repo root): ~/miniforge3/envs/amr/bin/python scripts/embed_02_bla_ablation_pool.py
"""
from __future__ import annotations

import argparse
import importlib.util
import re
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_ALLELE_NPZ = REPO / "results/embeddings/esmc600m_allele.npz"
DEFAULT_VARIANTS = REPO / "data/processed/amrfinder_variants.csv"
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_FULL = REPO / "results/embeddings/genome_features_esmc600m.npz"
DEFAULT_OUT_NO = REPO / "results/embeddings/genome_features_esmc600m_no_bla.npz"
DEFAULT_OUT_ONLY = REPO / "results/embeddings/genome_features_esmc600m_bla_only.npz"

# All 33 family tokens observed among the 355 unique 17b allele_ids (2026-10-24
# recon of amrfinder_variants.csv); every token is a β-lactamase family.
BLA_FAMILIES = frozenset({
    "ACC", "ACT", "ADC", "BEL", "BKC", "CARB", "CMY", "CTX", "DHA", "EC",
    "FONA", "FOX", "GES", "HER", "IMP", "KPC", "KLUC", "LAP", "LEN", "MOX",
    "NDM", "OKP", "OXA", "OXY", "PER", "PLA", "SCO", "SHV", "SFO", "TEM",
    "VEB", "VIM", "Z",
})

_TOKEN_RE = re.compile(r"([A-Za-z]+)")


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def family_token(allele_id: str) -> str:
    m = _TOKEN_RE.match(str(allele_id))
    return m.group(1).upper() if m else ""


def is_bla_family(allele_id: str) -> bool:
    return family_token(allele_id) in BLA_FAMILIES


def write_sha_sidecar(npz_path: Path) -> Path:
    sidecar = npz_path.with_suffix(".sha256")
    sidecar.write_text(f"{sha256_file(npz_path)}  {npz_path.name}\n")
    return sidecar


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--allele-npz", type=Path, default=DEFAULT_ALLELE_NPZ)
    ap.add_argument("--variants", type=Path, default=DEFAULT_VARIANTS)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--full", type=Path, default=DEFAULT_FULL,
                    help="canonical full-pool npz (reference has_bla / QC)")
    ap.add_argument("--out-no-bla", type=Path, default=DEFAULT_OUT_NO)
    ap.add_argument("--out-bla-only", type=Path, default=DEFAULT_OUT_ONLY)
    args = ap.parse_args(argv)

    for path in (args.allele_npz, args.variants, args.full):
        if not path.is_file():
            raise SystemExit(f"input not found: {path}")
    if not args.labels.is_file():
        raise SystemExit(f"labels not found: {args.labels}")

    m02 = load_script("amr_embed02", REPO / "scripts/embed_02_genome_pool.py")
    m17 = load_script("amr_17b_alleles", REPO / "scripts/17b_embed_alleles.py")

    allele_ids, embeddings, _ = m02.load_allele_cache(args.allele_npz)
    variants = pd.read_csv(args.variants, dtype=str, keep_default_na=False)
    rows = m17.protein_allele_rows(variants)
    if not rows["class"].astype(str).eq("BETA-LACTAM").all():
        raise ValueError("17b protein_allele_rows contain non-BETA-LACTAM rows")
    pairs = list(zip(rows["genome_id"].astype(str), rows["allele_id"].astype(str), strict=True))
    universe = m02.genome_universe(variants, args.labels)

    with np.load(args.full, allow_pickle=False) as data:
        full_has_bla = data["has_bla"].astype(np.int64)
        full_features = data["features"].astype(np.float32)
        full_gids = data["genome_ids"].astype(str).tolist()
    if full_gids != universe:
        raise ValueError("full npz genome universe mismatch with rebuild")

    unknown = sorted({a for _, a in pairs if not is_bla_family(a)})
    pairs_no = [(g, a) for g, a in pairs if not is_bla_family(a)]
    pairs_only = [(g, a) for g, a in pairs if is_bla_family(a)]

    pool_no = m02.pool_genome_features(allele_ids, embeddings, pairs_no, universe)
    pool_only = m02.pool_genome_features(allele_ids, embeddings, pairs_only, universe)

    # QC contract: only pooling composition differs — genome universe and
    # has_bla (genome carries any bla call) stay identical to the full pool.
    for pool in (pool_no, pool_only):
        if pool["genome_ids"].astype(str).tolist() != full_gids:
            raise ValueError("ablation universe mismatch")
        pool["has_bla"] = full_has_bla.copy()

    if not np.array_equal(pool_only["features"], full_features):
        raise ValueError("bla_only features not bitwise-identical to full pool")
    if not np.array_equal(pool_only["n_alleles"], np.load(
            args.full, allow_pickle=False)["n_alleles"].astype(np.int64)):
        raise ValueError("bla_only n_alleles mismatch vs full")
    if pairs_no:
        raise ValueError(f"unexpected non-bla alleles survived filter: {unknown[:10]}")
    if pool_no["features"].any():
        raise ValueError("no_bla features are not all-zero despite 0 retained alleles")

    allele_sha = sha256_file(args.allele_npz)
    variants_sha = sha256_file(args.variants)
    labels_sha = sha256_file(args.labels)
    m02.save_pool(args.out_no_bla, pool_no, allele_sha, variants_sha, labels_sha)
    m02.save_pool(args.out_bla_only, pool_only, allele_sha, variants_sha, labels_sha)
    side_no = write_sha_sidecar(args.out_no_bla)
    side_only = write_sha_sidecar(args.out_bla_only)

    print(
        f"[bla_ablation] families={len(BLA_FAMILIES)} tokens; "
        f"unique_alleles={len(set(a for _, a in pairs))} "
        f"kept_bla_only={len(set(a for _, a in pairs_only))} "
        f"kept_no_bla={len(set(a for _, a in pairs_no))} unknown={unknown}"
    )
    print(
        f"[bla_ablation] genomes={len(universe)} has_bla={int(full_has_bla.sum())} "
        f"(identical across full/no_bla/bla_only)"
    )
    for tag, path, side, pool in (
        ("no_bla", args.out_no_bla, side_no, pool_no),
        ("bla_only", args.out_bla_only, side_only, pool_only),
    ):
        print(
            f"[bla_ablation] {tag}: n_alleles_used_sum={int(pool['n_alleles_used'].sum())} "
            f"sha256={sha256_file(path)} sidecar={side}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
