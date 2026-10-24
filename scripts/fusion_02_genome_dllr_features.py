#!/usr/bin/env python3
"""Task-B fusion step 2: genome-level dllr statistics from carried alleles.

Per genome, over the carried eligible bla_protein alleles (audit_v3
gene_inventory, same feature_eligible filter as 16_kmer_baseline.
feature_records):

  dllr_max / dllr_mean  max/mean joint ΔLLR over carried alleles that have a
                        fusion_01 score (no carried scored allele -> 0.0);
  n_alleles             number of carried alleles with a dllr score;
  n_oov                 carried alleles whose presence feature key
                        ('bla_protein:<gene_symbol>') is absent from the
                        family-split train vocabulary — presence cannot see
                        them, dllr still scores them (the selling point);
  n_alleles_no_dllr     carried alleles missing from the dllr table (sanity).

Genome universe = every genome appearing in the family split train or test
(any species); genomes with no carried scored allele get all-zero features
and are never dropped (same zero-fill accounting as 20_embed_baseline).

Usage (repo root): .venv/bin/python scripts/fusion_02_genome_dllr_features.py
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_DLLR = REPO / "results/fusion_features/allele_dllr_600m.csv"
DEFAULT_OUT = REPO / "results/fusion_features/genome_dllr_features.csv"

BLA_PREFIX = "bla"
PROMOTER_RE = re.compile(r"p_")


def allele_id(gene_symbol: object) -> str | None:
    """'blaTEM-1' -> 'TEM-1'; None for non-bla / promoter / empty symbols."""
    sym = str(gene_symbol if gene_symbol is not None else "").strip()
    if not sym.startswith(BLA_PREFIX) or PROMOTER_RE.search(sym) or len(sym) == len(BLA_PREFIX):
        return None
    return sym[len(BLA_PREFIX):]


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--split", default="family")
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--dllr", type=Path, default=DEFAULT_DLLR)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args(argv)

    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    labels, _ = m16.split_module().load_labels(args.labels)
    label_sha = sha256_file(args.labels)
    sp, contract = m16.verified_split(args.splits_dir / (args.split + ".npz"),
                                      labels, label_sha)

    dllr = pd.read_csv(args.dllr, dtype=str, keep_default_na=False)
    dllr_map = dict(zip(dllr.allele, dllr.dllr.astype(float)))

    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    split_genomes = set(labels.iloc[np.concatenate([sp["train_idx"], sp["test_idx"]])]
                        .genome_id)
    train_genomes = set(labels.iloc[sp["train_idx"]].genome_id)
    vocab = {key for g in train_genomes for key in records.get(g, {})}

    bla = inventory[inventory.call_kind.eq("bla_protein")
                    & inventory.feature_eligible.str.lower().eq("true")].copy()
    bla["allele_id"] = bla.gene_symbol.map(allele_id)
    bla = bla[bla.allele_id.notna()]
    carried = bla.groupby("genome_id").agg(
        symbols=("gene_symbol", lambda s: sorted(set(s))),
        alleles=("allele_id", lambda s: sorted(set(s))),
    )

    rows = []
    n_no_dllr = 0
    for genome in sorted(split_genomes):
        rec = carried.loc[genome] if genome in carried.index else None
        symbols = rec["symbols"] if rec is not None else []
        alleles = rec["alleles"] if rec is not None else []
        scored = [dllr_map[a] for a in alleles if a in dllr_map]
        n_no_dllr += sum(1 for a in alleles if a not in dllr_map)
        n_oov = sum(1 for sym in symbols if f"bla_protein:{sym}" not in vocab)
        rows.append({
            "genome_id": genome,
            "dllr_max": float(max(scored)) if scored else 0.0,
            "dllr_mean": float(sum(scored) / len(scored)) if scored else 0.0,
            "n_alleles": len(scored),
            "n_oov": n_oov,
        })
    frame = pd.DataFrame(rows)
    out = args.out
    out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(out, index=False)
    out.with_suffix(".sha256").write_text(f"{sha256_file(out)}  {out.name}\n")

    provenance = {
        "split": args.split,
        "labels_sha256": label_sha,
        "inventory_sha256": sha256_file(args.inventory),
        "dllr_sha256": sha256_file(args.dllr),
        "n_genomes": int(len(frame)),
        "n_genomes_with_alleles": int((frame.n_alleles > 0).sum()),
        "train_vocab_size": len(vocab),
        "n_carried_alleles_without_dllr": n_no_dllr,
        "oov_definition": ("carried allele whose 'bla_protein:<gene_symbol>' key is "
                           "absent from the family-split train presence vocabulary"),
        "zero_fill": "genomes without scored alleles -> dllr_max=dllr_mean=0, counts 0",
    }
    out.with_suffix(".json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(f"[genome features] {len(frame)} genomes -> {out} "
          f"(with alleles: {provenance['n_genomes_with_alleles']}, "
          f"no-dllr carried: {n_no_dllr})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
