#!/usr/bin/env python3
"""Leave-one-family-out (LOFO) genome feature pools for family-split attribution.

For each selected bla family F, rebuild the genome feature npz while dropping
every 17b protein-allele row whose family token equals F (other families kept).
Mirrors embed_02_bla_ablation_pool.py: same inputs, same QC contract — genome
universe and has_bla stay identical to the canonical full pool; only pooling
composition (n_alleles / n_alleles_used / features) differs.

Family token = leading alphabetic run of allele_id, uppercased
("CTX-M-15"->"CTX", "OKP-B-6"->"OKP") — same rule as the bla ablation driver.

Default family list is empty; pass --families TEM,SHV,CTX (recon: family split
is pure TEM/SHV train vs pure CTX-M test; only these three cover >2% of the
three win-cells' train∪test genomes — see family_lofo_attribution.md).

Outputs: results/embeddings/genome_features_esmc600m_lofo_<FAMILY>.npz
plus <stem>.sha256 sidecars. No torch; cache read only.
Usage (repo root): ~/miniforge3/envs/amr/bin/python scripts/embed_02_family_lofo_pool.py \
    --families TEM,SHV,CTX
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
DEFAULT_OUT_DIR = REPO / "results/embeddings"

_TOKEN_RE = re.compile(r"([A-Za-z]+)")


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def family_token(allele_id: str) -> str:
    m = _TOKEN_RE.match(str(allele_id))
    return m.group(1).upper() if m else ""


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
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--families", default="",
                    help="comma-separated family tokens to leave out (e.g. TEM,SHV,CTX)")
    args = ap.parse_args(argv)

    families = [f.strip().upper() for f in args.families.split(",") if f.strip()]
    if not families:
        raise SystemExit("--families is required (e.g. --families TEM,SHV,CTX)")
    if len(set(families)) != len(families):
        raise SystemExit("duplicate families in --families")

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
        full_gids = data["genome_ids"].astype(str).tolist()
    if full_gids != universe:
        raise ValueError("full npz genome universe mismatch with rebuild")

    observed = sorted({family_token(a) for _, a in pairs})
    unknown = [f for f in families if f not in observed]
    if unknown:
        raise SystemExit(f"families not observed in allele universe: {unknown}")

    allele_sha = sha256_file(args.allele_npz)
    variants_sha = sha256_file(args.variants)
    labels_sha = sha256_file(args.labels)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    print(
        f"[lofo_pool] pairs={len(pairs)} unique_alleles={len(set(a for _, a in pairs))} "
        f"universe={len(universe)} families={families}"
    )
    for fam in families:
        pairs_kept = [(g, a) for g, a in pairs if family_token(a) != fam]
        n_dropped = len(pairs) - len(pairs_kept)
        pool = m02.pool_genome_features(allele_ids, embeddings, pairs_kept, universe)
        if pool["genome_ids"].astype(str).tolist() != full_gids:
            raise ValueError(f"LOFO({fam}) universe mismatch")
        # QC contract: has_bla stays the canonical "genome carries any bla call"
        # flag from the full pool; only pooling composition differs.
        pool["has_bla"] = full_has_bla.copy()
        out = args.out_dir / f"genome_features_esmc600m_lofo_{fam}.npz"
        m02.save_pool(out, pool, allele_sha, variants_sha, labels_sha)
        side = write_sha_sidecar(out)
        print(
            f"[lofo_pool] {fam}: dropped_pairs={n_dropped} kept_pairs={len(pairs_kept)} "
            f"n_alleles_used_sum={int(pool['n_alleles_used'].sum())} "
            f"has_bla={int(pool['has_bla'].sum())} "
            f"sha256={sha256_file(out)} sidecar={side}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
