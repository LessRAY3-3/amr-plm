#!/usr/bin/env python3
"""C4.3 follow-up: allele-reconstruction PROXY keyed by locus, for a fair A/B.

`scripts/16_kmer_baseline.py --feature-mode pooled_kmer` consumes a FASTA keyed
by ``sequence_id`` (per-locus), and `data/processed/gene_sequences.fa` (35号)
now supplies the real observed proteins. The channel that C4.3 had to use
before that is allele-level: the 27号 deterministic reconstruction
(``rebuild_allele_sequences``) maps a gene symbol to ONE sequence, so every
locus of the same allele collapses onto the same k-mer profile no matter what
the genome actually carries.

To measure how much that collapse costs, this script re-expresses the proxy in
the per-locus FASTA format: for every locus that gene_sequences.fa covers, the
proxy sequence is the reconstruction result for that locus's allele id
(``17b.allele_id(gene_symbol)``). The locus set, k, models, seeds and splits
are then identical between the two runs, so the difference in metrics is
attributable to the sequence source alone.

Outputs (under --out-dir):
  proxy_loci.fa (+ .sha256)            sequence_id -> proxy allele sequence
  proxy_loci.provenance.json (+ .sha256)
  proxy_loci_collapsed.csv (+ .sha256) loci whose canonical protein differs
                                        from the proxy sequence

Usage:
  .venv/bin/python scripts/35b_proxy_loci_fasta.py
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
DEFAULT_CANONICAL = REPO / "data" / "processed" / "gene_sequences.fa"
DEFAULT_INVENTORY = REPO / "data" / "processed" / "audit_v3" / "gene_inventory.csv"
DEFAULT_VARIANT_LABELS = REPO / "data" / "processed" / "bla_variant_labels.csv"
DEFAULT_ALLELE_FA = REPO / "data" / "processed" / "allele_seqs.fa"
DEFAULT_RECON_FA = REPO / "data" / "processed" / "kmer_baseline" / "reconstructed_allele_seqs.fa"
DEFAULT_OUT_DIR = REPO / "results" / "gene_sequences"
COLLAPSED_COLUMNS = ["sequence_id", "genome_id", "gene_symbol", "allele_id",
                     "canonical_aa_length", "proxy_aa_length", "canonical_sha256",
                     "proxy_sha256", "differs"]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def write_sidecar(path: Path) -> str:
    digest = sha256_file(path)
    path.with_suffix(path.suffix + ".sha256").write_text(f"{digest}  {path.name}\n")
    return digest


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    parts: list[str] = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(parts)
                name = line[1:].split()[0]
                parts = []
            elif name is not None:
                parts.append(line.upper())
            else:
                raise SystemExit(f"{path}: sequence line before any header")
    if name is not None:
        seqs[name] = "".join(parts)
    return seqs


def load_script(tag: str, path: Path):
    spec = importlib.util.spec_from_file_location(tag, path)
    if spec is None or spec.loader is None:
        raise SystemExit(f"cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[tag] = module
    spec.loader.exec_module(module)
    return module


def now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    ap.add_argument("--canonical", type=Path, default=DEFAULT_CANONICAL)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--variant-labels", type=Path, default=DEFAULT_VARIANT_LABELS)
    ap.add_argument("--allele-fa", type=Path, default=DEFAULT_ALLELE_FA)
    ap.add_argument("--recon-fa", type=Path, default=DEFAULT_RECON_FA)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    args = ap.parse_args(argv)

    for path in (args.canonical, args.inventory, args.variant_labels, args.allele_fa):
        if not path.is_file():
            raise SystemExit(f"input missing: {path}")

    m27 = load_script("amr_27_recon", REPO / "scripts" / "27_kmer_recon_baseline.py")
    m17b = load_script("amr_17b_alleles", REPO / "scripts" / "17b_embed_alleles.py")

    # --- the exact proxy sequence table C4.3 used, rebuilt and byte-checked ---
    # The proxy table is exactly what C4.3 fed to pooled_hash_features:
    # rebuild_allele_sequences(variant_labels, allele_seqs) -> recon_seqs.
    allele_seqs = read_fasta(args.allele_fa)
    variant_labels = pd.read_csv(args.variant_labels, dtype=str, keep_default_na=False)
    proxy, recon_status, recon_stats = m27.rebuild_allele_sequences(variant_labels, allele_seqs)
    byte_check: dict[str, object]
    if args.recon_fa.is_file():
        import tempfile

        with tempfile.TemporaryDirectory() as td:
            tmp_fa = Path(td) / "recon.fa"
            m27.write_recon_fasta(proxy, recon_status, tmp_fa)
            rebuilt_sha = sha256_file(tmp_fa)
        stored_sha = sha256_file(args.recon_fa)
        byte_check = {"stored": str(args.recon_fa), "stored_sha256": stored_sha,
                      "rebuilt_sha256": rebuilt_sha, "byte_identical": rebuilt_sha == stored_sha,
                      "n_alleles": len(proxy)}
        if not byte_check["byte_identical"]:
            raise SystemExit(
                f"proxy sequence table is not byte-identical to the stored artifact "
                f"({rebuilt_sha[:12]} != {stored_sha[:12]}) — the C4.3 anchor would fail")
    else:
        byte_check = {"stored": None, "n_alleles": len(proxy),
                      "note": "no stored reconstruction artifact to compare"}

    canonical = read_fasta(args.canonical)
    inv = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    elig = inv[inv.call_kind.eq("bla_protein")
               & inv.feature_eligible.astype(str).str.lower().eq("true")]
    by_seq_id = elig.drop_duplicates("sequence_id").set_index("sequence_id")

    proxy_fa: dict[str, str] = {}
    collapsed: list[dict] = []
    n_no_allele_id = 0
    n_no_proxy_seq = 0
    for sid, prot in canonical.items():
        if sid not in by_seq_id.index:
            raise SystemExit(f"{sid}: in gene_sequences.fa but not in the eligible inventory")
        row = by_seq_id.loc[sid]
        allele = m17b.allele_id(row["gene_symbol"])
        if allele is None:
            n_no_allele_id += 1
            continue
        pseq = proxy.get(allele)
        if pseq is None:
            n_no_proxy_seq += 1
            continue
        proxy_fa[sid] = pseq
        differs = pseq != prot
        if differs:
            collapsed.append({
                "sequence_id": sid, "genome_id": row["genome_id"],
                "gene_symbol": row["gene_symbol"], "allele_id": allele,
                "canonical_aa_length": len(prot), "proxy_aa_length": len(pseq),
                "canonical_sha256": sha256_text(prot)[:16],
                "proxy_sha256": sha256_text(pseq)[:16], "differs": bool(differs),
            })
    if n_no_allele_id or n_no_proxy_seq:
        raise SystemExit(
            f"proxy channel incomplete: {n_no_allele_id} loci without an allele id, "
            f"{n_no_proxy_seq} alleles without a sequence")

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    fa_path = out_dir / "proxy_loci.fa"
    tmp = fa_path.with_suffix(".fa.tmp")
    with open(tmp, "w") as handle:
        for key in sorted(proxy_fa):
            handle.write(f">{key}\n")
            seq = proxy_fa[key]
            for i in range(0, len(seq), 60):
                handle.write(seq[i:i + 60] + "\n")
    os.replace(tmp, fa_path)
    fa_sha = write_sidecar(fa_path)

    col_path = out_dir / "proxy_loci_collapsed.csv"
    frame = pd.DataFrame(collapsed, columns=COLLAPSED_COLUMNS)
    tmp = col_path.with_suffix(".csv.tmp")
    frame.to_csv(tmp, index=False)
    os.replace(tmp, col_path)
    col_sha = write_sidecar(col_path)

    # how many distinct sequences each channel actually offers, per allele family
    canon_unique = len({canonical[k] for k in proxy_fa})
    proxy_unique = len({proxy_fa[k] for k in proxy_fa})
    provenance = {
        "artifact": str(fa_path), "produced_utc": now(),
        "machine": {"host": platform.node(), "python": platform.python_version()},
        "script": {"path": str(Path(__file__).resolve()),
                   "sha256": sha256_file(Path(__file__).resolve())},
        "purpose": "express the 27号 allele-level proxy in per-locus FASTA form so "
                   "16号 pooled_kmer can run on identical loci/k/models and differ "
                   "only in sequence source",
        "inputs": {"canonical_fasta": {"path": str(args.canonical),
                                        "sha256": sha256_file(args.canonical),
                                        "n_loci": len(canonical)},
                   "inventory": {"path": str(args.inventory),
                                  "sha256": sha256_file(args.inventory)},
                   "variant_labels": {"path": str(args.variant_labels),
                                       "sha256": sha256_file(args.variant_labels)},
                   "allele_fasta": {"path": str(args.allele_fa),
                                     "sha256": sha256_file(args.allele_fa)},
                   "proxy_rebuild_stats": {k: v for k, v in recon_stats.items()
                                            if k != "recon_errors"}},
        "proxy_byte_anchor": byte_check,
        "counts": {"loci_in_both_channels": len(proxy_fa),
                   "loci_canonical_only_excluded": len(canonical) - len(proxy_fa),
                   "n_loci_differing_from_proxy": len(collapsed),
                   "fraction_loci_differing": round(len(collapsed) / max(1, len(proxy_fa)), 6),
                   "unique_canonical_sequences": canon_unique,
                   "unique_proxy_sequences": proxy_unique,
                   "collapse_ratio": round(canon_unique / max(1, proxy_unique), 4)},
        "hashes": {"proxy_fasta_sha256": fa_sha, "collapsed_sha256": col_sha},
    }
    prov_path = out_dir / "proxy_loci.provenance.json"
    prov_path.write_text(json.dumps(provenance, indent=2, default=str) + "\n")
    write_sidecar(prov_path)
    print(json.dumps(provenance["counts"], indent=2), flush=True)
    print(f"[proxy] wrote {fa_path} ({fa_sha[:16]}…)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
