#!/usr/bin/env python
"""Research-D rescue features: per-allele joint masked-marginal ΔLLR (zs_01 contract).

Scores the family-split allele universe (alleles carried by family split
train∪test genomes) with esmc-6b (primary) / esm2-650m (control), using the
fusion_01 allele_dllr_jobs reference contract (family WT, <0.90 nearest-ref
fallback, indel columns unscored) and the zs_01 scorer math
(ΔLLR = logP(mut | masked allele) − logP(wt | masked reference), one forward
per unique (sequence, position), cached).

Subcommands
  needed    CPU   family split + inventory -> needed_alleles.csv (fail-closed:
                  every needed allele must exist in allele_dllr_jobs.csv)
  score     model joint ΔLLR per needed allele -> allele_dllr_<model>.csv
  coverage  CPU   inventory of existing zero-shot products vs the needed set

Breakpoint (zs_01 contract): a non-empty output CSV is skipped unless --force;
per-allele partial CSVs allow mid-run resume. torch/transformers/esm load only
inside the scorer builders so the needed/coverage logic stays importable in
light environments (AGENTS rule 4 lazy idiom).

Usage (repo root, m4):  .venv/bin/python scripts/zs_06_rescue_allele_scores.py needed
                        .venv/bin/python scripts/zs_06_rescue_allele_scores.py score \
                            --model esm2-650m --device mps
m3 (CPU piggyback):     nice -n 15 python scripts/zs_06_rescue_allele_scores.py score \
                            --model esmc-6b --device cpu
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import read_fasta, sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_JOBS = REPO / "results" / "fusion_features" / "allele_dllr_jobs.csv"
DEFAULT_FASTA = REPO / "data" / "processed" / "allele_seqs.fa"
DEFAULT_LABELS = REPO / "data" / "processed" / "audit_v3" / "labels_genome_drug.csv"
DEFAULT_INVENTORY = REPO / "data" / "processed" / "audit_v3" / "gene_inventory.csv"
DEFAULT_SPLITS_DIR = REPO / "data" / "processed" / "splits"
OUT_DIR = REPO / "results" / "zs_rescue"
SPLIT = "family"
BLA_PREFIX = "bla"
PROMOTER_MARK = "p_"
MODEL_CHOICES = ("esmc-6b", "esm2-650m")
METHOD = "joint_masked_marginal_multi_mutant"
CHECKPOINT_EVERY = 1


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def allele_id(gene_symbol: object) -> str | None:
    """'blaTEM-1' -> 'TEM-1'; None for non-bla / promoter / empty symbols."""
    sym = str(gene_symbol if gene_symbol is not None else "").strip()
    if not sym.startswith(BLA_PREFIX) or PROMOTER_MARK in sym or len(sym) == len(BLA_PREFIX):
        return None
    return sym[len(BLA_PREFIX):]


def needed_allele_set(labels_path: Path, splits_dir: Path, inventory_path: Path) -> set[str]:
    """Distinct eligible bla_protein alleles carried by family-split genomes."""
    m16 = load_script("amr_16_kmer", REPO / "scripts" / "16_kmer_baseline.py")
    labels, _ = m16.split_module().load_labels(labels_path)
    label_sha = sha256_file(labels_path)
    sp, contract = m16.verified_split(splits_dir / (SPLIT + ".npz"), labels, label_sha)
    if contract.get("split") != SPLIT:
        raise SystemExit(f"expected {SPLIT} split, got {contract.get('split')}")
    split_genomes = set(
        labels.iloc[np.concatenate([sp["train_idx"], sp["test_idx"]])].genome_id
    )
    inventory = pd.read_csv(inventory_path, dtype=str, keep_default_na=False)
    bla = inventory[
        inventory.call_kind.eq("bla_protein")
        & inventory.feature_eligible.str.lower().eq("true")
    ].copy()
    bla["allele"] = bla.gene_symbol.map(allele_id)
    bla = bla.dropna(subset=["allele"])
    carried = set(bla[bla.genome_id.isin(split_genomes)].allele)
    if not carried:
        raise SystemExit("no carried alleles in family split; abort")
    return carried


def _check_sidecar(csv_path: Path) -> None:
    side = csv_path.with_suffix(".sha256")
    if not side.is_file():
        raise SystemExit(f"missing sha256 sidecar: {side}")
    want = side.read_text().split()[0]
    got = sha256_file(csv_path)
    if want != got:
        raise SystemExit(f"sha256 mismatch for {csv_path.name}: {got} != {want}")


def cmd_needed(args) -> int:
    needed = needed_allele_set(args.labels, args.splits_dir, args.inventory)
    jobs_path = Path(args.jobs)
    _check_sidecar(jobs_path)
    jobs = pd.read_csv(jobs_path, dtype=str, keep_default_na=False)
    missing = sorted(needed - set(jobs.allele))
    if missing:
        raise SystemExit(
            f"{len(missing)} needed alleles absent from {jobs_path.name}: {missing[:10]}"
        )
    sub = jobs[jobs.allele.isin(needed)].copy()
    sub["n_mut"] = sub.n_mut.astype(int)
    sub["n_indel"] = sub.n_indel.astype(int)
    sub = sub.sort_values(["gene_family", "allele"]).reset_index(drop=True)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".csv.tmp")
    sub.to_csv(tmp, index=False)
    tmp.rename(out)
    out.with_suffix(".sha256").write_text(f"{sha256_file(out)}  {out.name}\n")
    print(
        f"[needed] {len(sub)} alleles / {sub.gene_family.nunique()} families, "
        f"{int(sub.n_mut.sum())} substitutions, {int(sub.n_indel.sum())} indel columns "
        f"-> {out}"
    )
    return 0


def build_scorer(model_name: str, device: str, dtype_name: str):
    """zs_01 scorer classes; torch/transformers/esm load only here."""
    zs01 = load_script("amr_zs01", REPO / "scripts" / "zs_01_masked_marginal.py")
    if model_name not in MODEL_CHOICES:
        raise SystemExit(f"unknown model {model_name}")
    dtype = None
    if dtype_name != "bfloat16":
        import torch

        dtype = torch.float32 if dtype_name == "float32" else None
        if dtype is None:
            raise SystemExit(f"unknown dtype {dtype_name}")
    if model_name == "esmc-6b":
        return zs01.EsmcScorer(model_name, device=device, dtype=dtype)
    return zs01.Esm2Scorer(model_name, device=device, dtype=dtype)


def _write_atomic(frame: pd.DataFrame, path: Path) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    frame.to_csv(tmp, index=False)
    tmp.rename(path)


def cmd_score(args) -> int:
    needed_path = Path(args.needed)
    if not needed_path.is_file():
        raise SystemExit(f"needed-allele table missing: {needed_path} (run `needed` first)")
    _check_sidecar(needed_path)
    jobs_path = Path(args.jobs)
    _check_sidecar(jobs_path)
    needed = pd.read_csv(needed_path, dtype=str, keep_default_na=False)
    jobs = pd.read_csv(jobs_path, dtype=str, keep_default_na=False)
    needed_set = set(needed.allele)
    missing = sorted(needed_set - set(jobs.allele))
    if missing:
        raise SystemExit(f"needed alleles missing from jobs: {missing[:10]}")

    seqs = read_fasta(Path(args.fasta))
    for allele in needed_set:
        if allele not in seqs:
            raise SystemExit(f"needed allele absent from fasta: {allele}")

    out = Path(args.out)
    mut_out = out.with_name(out.stem + "_mutations.csv")
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists() and out.stat().st_size > 0 and not args.force:
        print(f"[skip] {out.name} exists", flush=True)
        return 0

    # Fail-closed residue checks on every substitution that will be scored.
    jobs_sub = jobs[jobs.allele.isin(needed_set)]
    for rec in jobs_sub.to_dict("records"):
        subs = json.loads(rec["subs"]) if rec["subs"] else []
        ref_seq, alt_seq = seqs[rec["ref_allele"]], seqs[rec["allele"]]
        for sub in subs:
            if ref_seq[sub["ref_pos"] - 1] != sub["wt"]:
                raise SystemExit(f"{rec['allele']}: ref residue mismatch at {sub['ref_pos']}")
            if alt_seq[sub["mut_pos"] - 1] != sub["mut"]:
                raise SystemExit(f"{rec['allele']}: allele residue mismatch at {sub['mut_pos']}")

    # Resume from per-allele partial checkpoints.
    partial = out.with_suffix(".csv.partial")
    partial_mut = mut_out.with_suffix(".csv.partial")
    rows: list[dict] = []
    mut_rows: list[dict] = []
    if partial.exists() and partial.stat().st_size > 0 and not args.force:
        done = pd.read_csv(partial, dtype=str, keep_default_na=False)
        rows = done.to_dict("records")
        if partial_mut.exists() and partial_mut.stat().st_size > 0:
            mut_rows = pd.read_csv(partial_mut, dtype=str, keep_default_na=False).to_dict("records")
        print(f"[resume] {len(rows)} alleles already scored from {partial.name}", flush=True)
    done_alleles = {r["allele"] for r in rows}

    t_load = time.time()
    scorer = build_scorer(args.model, args.device, args.dtype)
    print(f"[{args.model}] scorer ready on {args.device} ({time.time() - t_load:.1f}s)", flush=True)

    cache: dict[tuple[str, int], object] = {}

    def logp(seq: str, pos: int):
        key = (seq, pos)
        if key not in cache:
            cache[key] = scorer.log_probs_at_masked_positions(seq, [pos])[pos]
        return cache[key]

    todo = jobs_sub.sort_values(["gene_family", "allele"]).to_dict("records")
    t0 = time.time()
    for i, rec in enumerate(todo, 1):
        allele, ref = rec["allele"], rec["ref_allele"]
        if allele in done_alleles:
            continue
        subs = json.loads(rec["subs"]) if rec["subs"] else []
        total = 0.0
        for sub in subs:
            lp_ref = logp(seqs[ref], sub["ref_pos"])
            lp_alt = logp(seqs[allele], sub["mut_pos"])
            d = float(
                lp_alt[scorer.aa_to_id[sub["mut"]]] - lp_ref[scorer.aa_to_id[sub["wt"]]]
            )
            if not np.isfinite(d):
                raise SystemExit(f"{allele}: non-finite dllr at {sub}")
            total += d
            mut_rows.append({
                "allele": allele, "ref_allele": ref,
                "ref_pos": sub["ref_pos"], "mut_pos": sub["mut_pos"],
                "wt": sub["wt"], "mut": sub["mut"], "dllr": d, "model": args.model,
            })
        rows.append({
            "allele": allele, "gene_family": rec["gene_family"],
            "wt_allele": rec["wt_allele"], "wt_rule": rec["wt_rule"],
            "wt_identity": rec["wt_identity"],
            "ref_allele": ref, "ref_rule": rec["ref_rule"],
            "ref_identity": rec["ref_identity"],
            "n_mut": int(rec["n_mut"]), "n_indel": int(rec["n_indel"]),
            "dllr": total, "model": args.model, "method": METHOD,
        })
        if len(rows) % CHECKPOINT_EVERY == 0:
            _write_atomic(pd.DataFrame(rows), partial)
            _write_atomic(pd.DataFrame(mut_rows), partial_mut)
        if i % 10 == 0 or i == len(todo):
            print(
                f"[{i}/{len(todo)}] {allele} vs {ref}: n={len(subs)} dllr={total:.4f} "
                f"({time.time() - t0:.0f}s elapsed)",
                flush=True,
            )

    frame = pd.DataFrame(rows)
    if set(frame.allele) != needed_set:
        raise SystemExit(
            f"scored allele set mismatch: {len(frame)} rows vs {len(needed_set)} needed"
        )
    if not np.isfinite(frame.dllr.astype(float)).all():
        raise SystemExit("non-finite dllr in final frame")
    _write_atomic(frame, out)
    out.with_suffix(".sha256").write_text(f"{sha256_file(out)}  {out.name}\n")
    mut_frame = pd.DataFrame(mut_rows)
    _write_atomic(mut_frame, mut_out)
    mut_out.with_suffix(".sha256").write_text(
        f"{sha256_file(mut_out)}  {mut_out.name}\n"
    )
    if partial.exists():
        partial.unlink()
    if partial_mut.exists():
        partial_mut.unlink()

    prov = {
        "model": args.model,
        "device": args.device,
        "dtype": args.dtype,
        "method": METHOD,
        "contract": "zs_01_masked_marginal log-softmax ΔLLR; fusion_01 jobs references",
        "needed_alleles_csv": str(needed_path),
        "needed_alleles_sha256": sha256_file(needed_path),
        "jobs_csv": str(jobs_path),
        "jobs_sha256": sha256_file(jobs_path),
        "fasta": str(args.fasta),
        "fasta_sha256": sha256_file(Path(args.fasta)),
        "n_alleles": int(len(frame)),
        "n_mutations": int(mut_frame.shape[0]),
        "n_indel_columns_unscored": int(frame.n_indel.astype(int).sum()),
        "wall_s": round(time.time() - t0, 1),
        "machine": platform.node(),
        "python": sys.version.split()[0],
    }
    prov_path = out.with_suffix(".provenance.json")
    prov_path.write_text(json.dumps(prov, indent=2) + "\n")
    prov_path.with_suffix(".json.sha256").write_text(
        f"{sha256_file(prov_path)}  {prov_path.name}\n"
    )
    print(f"[done] {out} ({len(frame)} alleles, {len(mut_frame)} mutations)", flush=True)
    return 0


def cmd_coverage(args) -> int:
    """Inventory existing zero-shot products against the needed allele set."""
    needed_path = Path(args.needed)
    if not needed_path.is_file():
        raise SystemExit(f"needed-allele table missing: {needed_path}")
    _check_sidecar(needed_path)
    needed = set(pd.read_csv(needed_path, dtype=str, keep_default_na=False).allele)

    def covered(path: Path, col: str = "allele") -> tuple[int, int]:
        if not path.is_file():
            return -1, len(needed)
        got = set(pd.read_csv(path, dtype=str, keep_default_na=False)[col])
        return len(needed & got), len(needed)

    products: list[tuple[str, str, str, Path | None, str]] = [
        ("g3b_kpc2 KPC-2 full scan (esmc-6b)", "esmc-6b",
         "KPC-2 WT single-mutant scan", REPO / "results/g3b_kpc2/esmc-6b__kpc2_full_scan.csv",
         "mutant"),
        ("g3b_kpc2 KPC-2 full scan (esmc-600m)", "esmc-600m",
         "KPC-2 WT single-mutant scan",
         REPO / "results/g3b_kpc2/esmc-600m__kpc2_full_scan.csv", "mutant"),
        ("g3b_kpc2 KPC-2 full scan (esm2-650m)", "esm2-650m",
         "KPC-2 WT single-mutant scan",
         REPO / "results/g3b_kpc2/esm2-650m__kpc2_full_scan.csv", "mutant"),
        ("zero_shot_tem1_calibration (esmc-6b,4 assays)", "esmc-6b",
         "TEM-1/BLAT ProteinGym assays", None, "glob:zero_shot_tem1_calibration/esmc-6b__*.csv"),
        ("zero_shot_tem1_calibration (esm2-650m,4 assays)", "esm2-650m",
         "TEM-1/BLAT ProteinGym assays", None, "glob:zero_shot_tem1_calibration/esm2-650m__*.csv"),
        ("zero_shot_extended (esmc-6b,8 assays)", "esmc-6b",
         "non-AMR ProteinGym DMS", None, "glob:zero_shot_extended/esmc-6b__*.csv"),
        ("zero_shot_full_pgym summary", "mixed", "ProteinGym leaderboard",
         REPO / "results/zero_shot_full_pgym/summary_6b_merged.csv", "assay"),
        ("fusion_features allele_dllr_600m", "esmc-600m",
         "joint ΔLLR all 354 library alleles",
         REPO / "results/fusion_features/allele_dllr_600m.csv", "allele"),
        ("zs_rescue allele_dllr_esmc-6b", "esmc-6b", "joint ΔLLR needed alleles",
         OUT_DIR / "allele_dllr_esmc-6b.csv", "allele"),
        ("zs_rescue allele_dllr_esm2-650m", "esm2-650m", "joint ΔLLR needed alleles",
         OUT_DIR / "allele_dllr_esm2-650m.csv", "allele"),
    ]
    rows = []
    for name, model, scope, path, col in products:
        if col.startswith("glob:"):
            pattern = col.split(":", 1)[1]
            files = sorted(REPO.glob(f"results/{pattern}"))
            rows.append({
                "product": name, "model": model, "scope": scope,
                "n_rows": sum(len(pd.read_csv(f)) for f in files) if files else -1,
                "needed_covered": 0, "needed_total": len(needed),
                "path": str(REPO / "results" / pattern.split("/")[0]),
            })
            continue
        if col == "allele" and path.is_file():
            cov, total = covered(path, "allele")
        elif path is not None and path.is_file():
            # mutant/assay tables score reference sequences, never audit alleles
            cov, total = 0, len(needed)
        else:
            cov, total = -1, len(needed)
        rows.append({
            "product": name, "model": model, "scope": scope,
            "n_rows": len(pd.read_csv(path)) if path is not None and path.is_file() else -1,
            "needed_covered": cov, "needed_total": total,
            "path": str(path) if path is not None else "",
        })
    frame = pd.DataFrame(rows)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    _write_atomic(frame, out)
    out.with_suffix(".sha256").write_text(f"{sha256_file(out)}  {out.name}\n")
    print(frame.to_string(index=False))
    print(f"[coverage] -> {out}")
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)

    n = sub.add_parser("needed", help="derive family-split needed allele table (CPU)")
    n.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    n.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    n.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    n.add_argument("--jobs", type=Path, default=DEFAULT_JOBS)
    n.add_argument("--out", type=Path, default=OUT_DIR / "needed_alleles.csv")
    n.set_defaults(func=cmd_needed)

    s = sub.add_parser("score", help="joint ΔLLR scoring per needed allele")
    s.add_argument("--model", default="esmc-6b", choices=list(MODEL_CHOICES))
    s.add_argument("--needed", type=Path, default=OUT_DIR / "needed_alleles.csv")
    s.add_argument("--jobs", type=Path, default=DEFAULT_JOBS)
    s.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    s.add_argument("--out", type=Path, default=None)
    s.add_argument("--device", default="cpu")
    s.add_argument("--dtype", default="bfloat16", choices=["bfloat16", "float32"])
    s.add_argument("--force", action="store_true")
    s.set_defaults(func=cmd_score)

    c = sub.add_parser("coverage", help="existing zero-shot product coverage (CPU)")
    c.add_argument("--needed", type=Path, default=OUT_DIR / "needed_alleles.csv")
    c.add_argument("--out", type=Path, default=OUT_DIR / "coverage.csv")
    c.set_defaults(func=cmd_coverage)

    args = p.parse_args(argv)
    if getattr(args, "out", None) is None and args.cmd == "score":
        args.out = OUT_DIR / f"allele_dllr_{args.model}.csv"
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
