#!/usr/bin/env python3
"""Canonical-vs-proxy A/B for the gene_sequences.fa sequence channel (C4.3 follow-up).

`data/processed/gene_sequences.fa` (35号) carries the real observed per-locus
proteins cut from the assemblies at AMRFinder coordinates; `proxy_loci.fa`
(35b号) re-expresses the 27号 allele-level reconstruction that C4.3 had to use in
the same per-locus FASTA form. Both are fed to
`scripts/16_kmer_baseline.py --feature-mode pooled_kmer` with identical loci, k,
splits, models, seeds and bootstrap settings, so any metric difference is
attributable to the sequence source alone.

This script wraps that comparison so the artifact is reproducible and
hash-anchored:

  * with --rerun it re-invokes 16号 for both channels and requires the freshly
    produced metrics to be byte-identical to the stored ones (a regeneration
    anchor; it fails closed rather than overwriting);
  * it then joins the two metrics tables cell-for-cell, refusing to compare
    cells whose evaluation contract differs (split/species/drug/model,
    n_train/n_test, labels_sha256, bootstrap_unit);
  * it writes the per-cell comparison, a per-model/per-species macro summary,
    provenance, and a .sha256 sidecar for every file it touches.

Outputs (under --out-dir):
  metrics_pooled_kmer_canonical.csv (+ .sha256, only with --rerun: sidecar added)
  metrics_pooled_kmer_proxy.csv     (+ .sha256)
  pooled_kmer_canonical_vs_proxy.csv (+ .sha256)
  pooled_kmer_channel_ab_summary.csv (+ .sha256)
  gene_sequences_channel_ab.provenance.json (+ .sha256)

Usage:
  .venv/bin/python scripts/35c_gene_sequences_channel_ab.py --rerun
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
K16 = REPO / "scripts" / "16_kmer_baseline.py"
DEFAULT_CANONICAL_FA = REPO / "data" / "processed" / "gene_sequences.fa"
DEFAULT_PROXY_FA = REPO / "results" / "gene_sequences" / "proxy_loci.fa"
DEFAULT_OUT_DIR = REPO / "results" / "gene_sequences"
DEFAULT_SPLITS_DIR = REPO / "data" / "processed" / "splits_era_matched"
DEFAULT_LABELS = REPO / "data" / "processed" / "audit_v3" / "labels_genome_drug.csv"
DEFAULT_INVENTORY = REPO / "data" / "processed" / "audit_v3" / "gene_inventory.csv"
COMPARISON_KEY = ["split", "species", "drug", "model"]
# columns that must agree between the two runs or the cells are not comparable.
# `status` is deliberately NOT here: one channel can be unable to evaluate a cell
# the other can (missing loci -> UNAVAILABLE_CLASS_COUNTS), and that difference is
# a finding, not a contract violation; cells are only compared when both are OK.
CONTRACT_COLUMNS = ["n_train", "n_test", "threshold", "seeds", "n_boot", "feature_mode",
                    "bootstrap_unit", "labels_sha256"]
DELTA_COLUMNS = ["auroc_mean", "auprc_mean", "mcc_mean", "ece_mean", "auroc_ci_lo"]
SUMMARY_COLUMNS = ["model", "species", "n_cells_compared", "macro_auroc_canonical",
                   "macro_auroc_proxy", "delta_macro_auroc", "n_cells_canonical_higher",
                   "n_cells_proxy_higher", "n_cells_tied", "min_delta", "max_delta"]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_sidecar(path: Path) -> str:
    digest = sha256_file(path)
    path.with_suffix(path.suffix + ".sha256").write_text(f"{digest}  {path.name}\n")
    return digest


def now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def k16_command(args: argparse.Namespace, fasta: Path, out: Path) -> list[str]:
    return [sys.executable, str(K16), "--labels", str(args.labels),
            "--splits-dir", str(args.splits_dir), "--inventory", str(args.inventory),
            "--feature-mode", "pooled_kmer", "--fasta", str(fasta), "--out", str(out),
            "--splits", args.splits, "--models", args.models, "--seeds", args.seeds,
            "--n-boot", str(args.n_boot)]


def run_channel(args: argparse.Namespace, fasta: Path, out: Path, log: Path) -> None:
    cmd = k16_command(args, fasta, out)
    proc = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
    log.write_text(f"$ {' '.join(cmd)}\n--- stdout ---\n{proc.stdout}\n--- stderr ---\n{proc.stderr}\n")
    if proc.returncode != 0:
        raise SystemExit(f"16号 failed for {fasta} (exit {proc.returncode}); see {log}")
    if not out.is_file():
        raise SystemExit(f"16号 exited 0 but produced no {out}")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    ap.add_argument("--canonical-fa", type=Path, default=DEFAULT_CANONICAL_FA)
    ap.add_argument("--proxy-fa", type=Path, default=DEFAULT_PROXY_FA)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--splits", default="family_era_matched")
    ap.add_argument("--models", default="logreg,xgb")
    ap.add_argument("--seeds", default="42,43,44")
    ap.add_argument("--n-boot", type=int, default=10000)
    ap.add_argument("--rerun", action="store_true",
                    help="re-invoke 16号 for both channels and anchor against the stored metrics")
    args = ap.parse_args(argv)

    out_dir = args.out_dir
    if not out_dir.is_dir():
        raise SystemExit(f"out dir missing: {out_dir} (run 35号 and 35b号 first)")
    for path in (args.canonical_fa, args.proxy_fa, args.labels, args.inventory):
        if not path.is_file():
            raise SystemExit(f"input missing: {path}")

    canon_metrics = out_dir / "metrics_pooled_kmer_canonical.csv"
    proxy_metrics = out_dir / "metrics_pooled_kmer_proxy.csv"
    for path in (canon_metrics, proxy_metrics):
        if not path.is_file():
            raise SystemExit(f"metrics missing: {path} — run with --rerun to produce them")

    anchor: dict[str, object] = {"rerun": bool(args.rerun)}
    if args.rerun:
        import tempfile

        with tempfile.TemporaryDirectory() as td:
            for label, fasta, stored in (("canonical", args.canonical_fa, canon_metrics),
                                         ("proxy", args.proxy_fa, proxy_metrics)):
                fresh = Path(td) / f"metrics_{label}.csv"
                run_channel(args, fasta, fresh, Path(td) / f"run_{label}.log")
                fresh_sha, stored_sha = sha256_file(fresh), sha256_file(stored)
                anchor[label] = {"fresh_sha256": fresh_sha, "stored_sha256": stored_sha,
                                 "byte_identical": fresh_sha == stored_sha}
                if fresh_sha != stored_sha:
                    raise SystemExit(
                        f"regeneration anchor failed for {label}: rerun gives {fresh_sha[:12]} "
                        f"!= stored {stored_sha[:12]} — refusing to compare stale and fresh tables")

    canon = pd.read_csv(canon_metrics, dtype=str, keep_default_na=False)
    proxy = pd.read_csv(proxy_metrics, dtype=str, keep_default_na=False)
    n_dupes = canon.duplicated(COMPARISON_KEY).sum() + proxy.duplicated(COMPARISON_KEY).sum()
    if n_dupes:
        raise SystemExit(f"duplicate {COMPARISON_KEY} cells in metrics ({n_dupes}) — not comparable")

    merged = canon.merge(proxy, on=COMPARISON_KEY, suffixes=("_canon", "_proxy"),
                         how="outer", indicator=True)
    only = merged[merged._merge != "both"]
    if len(only):
        raise SystemExit(f"cells present in only one channel: {len(only)} — "
                         "both runs must emit the same cell grid")
    for col in CONTRACT_COLUMNS:
        a, b = f"{col}_canon", f"{col}_proxy"
        if a in merged and b in merged:
            bad = merged[merged[a] != merged[b]]
            if len(bad):
                raise SystemExit(f"contract column {col} differs in {len(bad)} cells — "
                                 "the two runs are not the same evaluation")

    rows = []
    for rec in merged.to_dict("records"):
        row = {k: rec[k] for k in COMPARISON_KEY}
        row["status_canon"], row["status_proxy"] = rec["status_canon"], rec["status_proxy"]
        for col in DELTA_COLUMNS:
            a, b = f"{col}_canon", f"{col}_proxy"
            av, bv = rec.get(a, ""), rec.get(b, "")
            row[col + "_canonical"] = av
            row[col + "_proxy"] = bv
            try:
                row["delta_" + col] = round(float(av) - float(bv), 6)
            except ValueError:
                row["delta_" + col] = ""
        rows.append(row)
    columns = COMPARISON_KEY + ["status_canon", "status_proxy"]
    columns += [c for col in DELTA_COLUMNS
                for c in (col + "_canonical", col + "_proxy", "delta_" + col)]
    comparison = pd.DataFrame(rows, columns=columns)
    comp_path = out_dir / "pooled_kmer_canonical_vs_proxy.csv"
    tmp = comp_path.with_suffix(".csv.tmp")
    comparison.to_csv(tmp, index=False)
    os.replace(tmp, comp_path)

    ok = comparison[(comparison.status_canon == "OK") & (comparison.status_proxy == "OK")].copy()
    ok["auroc_mean_canonical"] = pd.to_numeric(ok.auroc_mean_canonical, errors="coerce")
    ok["auroc_mean_proxy"] = pd.to_numeric(ok.auroc_mean_proxy, errors="coerce")
    ok["delta_auroc_mean"] = pd.to_numeric(ok.delta_auroc_mean, errors="coerce")
    ok = ok.dropna(subset=["auroc_mean_canonical", "auroc_mean_proxy"])
    summary_rows = []
    for (model, species), grp in ok.groupby(["model", "species"]):
        d = grp.delta_auroc_mean
        summary_rows.append({
            "model": model, "species": species, "n_cells_compared": int(len(grp)),
            "macro_auroc_canonical": round(float(grp.auroc_mean_canonical.mean()), 6),
            "macro_auroc_proxy": round(float(grp.auroc_mean_proxy.mean()), 6),
            "delta_macro_auroc": round(float(grp.auroc_mean_canonical.mean()
                                           - grp.auroc_mean_proxy.mean()), 6),
            "n_cells_canonical_higher": int((d > 0).sum()),
            "n_cells_proxy_higher": int((d < 0).sum()),
            "n_cells_tied": int((d == 0).sum()),
            "min_delta": round(float(d.min()), 6), "max_delta": round(float(d.max()), 6)})
    summary = pd.DataFrame(summary_rows, columns=SUMMARY_COLUMNS).sort_values(
        ["model", "species"]).reset_index(drop=True)
    sum_path = out_dir / "pooled_kmer_channel_ab_summary.csv"
    tmp = sum_path.with_suffix(".csv.tmp")
    summary.to_csv(tmp, index=False)
    os.replace(tmp, sum_path)

    hashes = {
        "canonical_fasta_sha256": sha256_file(args.canonical_fa),
        "proxy_fasta_sha256": sha256_file(args.proxy_fa),
        "labels_sha256": sha256_file(args.labels),
        "inventory_sha256": sha256_file(args.inventory),
        "canonical_metrics_sha256": sha256_file(canon_metrics),
        "proxy_metrics_sha256": sha256_file(proxy_metrics),
        "comparison_sha256": write_sidecar(comp_path),
        "summary_sha256": write_sidecar(sum_path),
        "canonical_metrics_sidecar": write_sidecar(canon_metrics),
        "proxy_metrics_sidecar": write_sidecar(proxy_metrics),
    }
    n_cells = int(len(comparison))
    provenance = {
        "artifact": str(comp_path), "produced_utc": now(),
        "task": "C4.3 sequence channel: real observed per-locus proteins vs allele-reconstruction proxy",
        "machine": {"host": platform.node(), "python": platform.python_version()},
        "script": {"path": str(Path(__file__).resolve()),
                   "sha256": sha256_file(Path(__file__).resolve())},
        "evaluation": {"splits_dir": str(args.splits_dir), "splits": args.splits,
                       "models": args.models, "seeds": args.seeds, "n_boot": args.n_boot,
                       "feature_mode": "pooled_kmer",
                       "labels_sha256": hashes["labels_sha256"],
                       "commands": [" ".join(k16_command(args, args.canonical_fa, canon_metrics)),
                                    " ".join(k16_command(args, args.proxy_fa, proxy_metrics))]},
        "regeneration_anchor": anchor,
        "cells": {"n_cells_total": n_cells,
                  "n_cells_compared_both_ok": int(len(ok)),
                  "n_cells_not_comparable": int(n_cells - len(ok)),
                  "status_breakdown": {
                      "canonical": comparison.status_canon.value_counts().to_dict(),
                      "proxy": comparison.status_proxy.value_counts().to_dict()}},
        "hashes": hashes,
        "contract": {
            "comparable_only_if": f"identical {COMPARISON_KEY} grid and identical "
                                  f"{CONTRACT_COLUMNS} per cell; otherwise abort",
            "delta_convention": "canonical minus proxy; positive = real sequence channel scores higher",
            "macro_note": "macro is the unweighted mean over cells both channels could evaluate; "
                          "cells one channel could not evaluate are excluded from that channel's "
                          "macro, so macros are only comparable within the both-OK subset",
            "rf_note": "contains no rf rows — rf stays pending_canonical_win4070"},
    }
    prov_path = out_dir / "gene_sequences_channel_ab.provenance.json"
    prov_path.write_text(json.dumps(provenance, indent=2, default=str) + "\n")
    write_sidecar(prov_path)
    print(json.dumps({"cells": provenance["cells"], "summary": summary_rows},
                     indent=2, default=str), flush=True)
    print(f"[35c] wrote {comp_path}, {sum_path}, {prov_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
