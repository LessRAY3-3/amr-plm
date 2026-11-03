#!/usr/bin/env python3
"""Research-D4 follow-up: ESMFold2 structures for the ProSST arm of zs_09.

The ProSST-2048 chain (scripts/23_prosst_score.py) needs a PDB per scored
sequence. The 92 family-split needed alleles (results/zs_rescue/needed_alleles.csv)
have no folds — results/structures_kpc_panel/ only covers the KPC panel — and
the only machine with ESMFold2 weights is m3, whose GPU is committed to the
LoRA-6B queue. This driver therefore folds on **CPU fp32** (the checkpoint is
fp32; bf16 on CPU crashes in F.linear, the same dtype fault documented for the
win4070 CPU smoke in docs/setup_win4070.md), under ``nice`` and a pinned thread
count so the GPU job is not disturbed.

Design notes:
  * one output PDB per FASTA record, written atomically (tmp + os.replace);
  * the fold call mirrors scripts/22_structures_kpc_panel.py exactly
    (``ESMFold2InputBuilder().fold(..., num_diffusion_samples=1, seed=0)``,
    single sequence, no MSA), only device/precision/sampling are CLI flags;
  * CPU path needs no MPS patches (no autocast, no linalg.det patch);
  * resume: a record is skipped when its PDB exists and summary status is
    ``ok`` (``--force`` re-folds);
  * every artifact is hashed: summary.csv carries pdb_sha256, and the run
    writes a sidecar sha256 for its own outputs plus a PROGRESS.md that a
    long nohup run can be polled from;
  * sampling knobs are explicit columns of the summary so a reduced-sampling
    arm can never be mistaken for the canonical 10/50 panel.

Outputs (under --out-dir, default results/zs_rescue_prosst/structures):
  <name>.pdb                  one structure per sequence
  summary.csv                 fold ledger (see FOLD_COLUMNS)
  fold_events.jsonl           one JSON line per fold attempt (timing/pLDDT)
  PROGRESS.md                 human-readable progress snapshot
  summary.csv.sha256          sidecar, written at the end of each pass

Usage (m3, CPU, backgrounded):
  OMP_NUM_THREADS=4 nohup nice -n 10 ~/miniforge3/envs/amr/bin/python \
      zs_11_fold_prosst_structures.py --fasta /tmp/prosst_refs.fa \
      --out-dir /tmp/prosst_structs --threads 4 \
      > /tmp/prosst_fold.log 2>&1 &

Usage (m3, MPS canonical档 = scripts/22 recipe: bf16 trunk + outer autocast
+ linalg.det->fp32 patch, loops=10 steps=50, default flags below):
  nohup nice -n 5 ~/miniforge3/envs/amr/bin/python scripts/zs_11_fold_prosst_structures.py \
      --fasta ... --out-dir ... --device mps --precision bf16 \
      > logs/... 2>&1 &
"""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import os
import platform
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

FOLD_COLUMNS = [
    "variant",
    "seq_len",
    "status",
    "plddt_mean",
    "ptm",
    "ipdtm",
    "fold_s",
    "num_loops",
    "num_sampling_steps",
    "num_diffusion_samples",
    "seed",
    "device",
    "precision",
    "threads",
    "pdb_path",
    "pdb_sha256",
    "reason",
]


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


def read_fasta(path: Path) -> dict[str, str]:
    """Deterministic ordered FASTA reader (same contract as amr_contract)."""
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
                raise ValueError(f"{path}: sequence line before any header")
    if name is not None:
        seqs[name] = "".join(parts)
    return seqs


def _now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def write_progress(out_dir: Path, rows: list[dict], total: int, note: str) -> None:
    done = sum(1 for r in rows if r["status"] == "ok")
    failed = sum(1 for r in rows if r["status"] == "failed")
    lines = [
        "# ProSST arm — ESMFold2 fold progress",
        "",
        f"- updated: {_now()}",
        f"- machine: {platform.node()} / {platform.machine()} / Python {platform.python_version()}",
        f"- completed: {done}/{total}  failed: {failed}  pending: {total - done - failed}",
        f"- note: {note}",
        "",
        "| variant | seq_len | status | plddt | fold_s | pdb_sha256 |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for row in rows[-12:]:
        lines.append(
            f"| {row['variant']} | {row['seq_len']} | {row['status']} "
            f"| {row['plddt_mean']} | {row['fold_s']} "
            f"| {str(row['pdb_sha256'])[:12]} |"
        )
    tmp = out_dir / ".PROGRESS.md.tmp"
    tmp.write_text("\n".join(lines) + "\n")
    os.replace(tmp, out_dir / "PROGRESS.md")


def load_ledger(path: Path) -> dict[str, dict]:
    if not path.exists():
        return {}
    import csv as _csv

    with open(path, newline="") as handle:
        return {str(r["variant"]): r for r in _csv.DictReader(handle)}


def save_ledger(rows: list[dict], path: Path) -> None:
    import csv as _csv

    tmp = path.with_suffix(".csv.tmp")
    with open(tmp, "w", newline="") as handle:
        writer = _csv.DictWriter(handle, fieldnames=FOLD_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    os.replace(tmp, path)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("--fasta", type=Path, required=True, help="sequences to fold")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--model-id", default="biohub/ESMFold2")
    parser.add_argument("--device", default="cpu", help="cpu | mps | cuda")
    parser.add_argument("--precision", default="fp32", help="esmc_precision (CPU must be fp32)")
    parser.add_argument("--num-loops", type=int, default=10)
    parser.add_argument("--num-sampling-steps", type=int, default=50)
    parser.add_argument("--num-diffusion-samples", type=int, default=1)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--force", action="store_true", help="re-fold even when ok")
    parser.add_argument("--esm-src", default=os.environ.get("ESM_SRC", ""), help="path to esm repo")
    args = parser.parse_args(argv)

    if args.esm_src:
        sys.path.insert(0, args.esm_src)
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    seqs = read_fasta(args.fasta)
    if not seqs:
        raise SystemExit(f"{args.fasta}: no sequences")
    names = list(seqs)
    if args.limit is not None:
        names = names[: args.limit]

    os.environ.setdefault("OMP_NUM_THREADS", str(args.threads))
    os.environ.setdefault("MKL_NUM_THREADS", str(args.threads))
    os.environ.setdefault("VECLIB_MAXIMUM_THREADS", str(args.threads))

    ledger_path = out_dir / "summary.csv"
    events_path = out_dir / "fold_events.jsonl"
    previous = load_ledger(ledger_path)
    rows: list[dict] = []
    for name in names:
        row = {col: "" for col in FOLD_COLUMNS}
        row.update(
            {
                "variant": name,
                "seq_len": len(seqs[name]),
                "status": "pending",
                "num_loops": args.num_loops,
                "num_sampling_steps": args.num_sampling_steps,
                "num_diffusion_samples": args.num_diffusion_samples,
                "seed": args.seed,
                "device": args.device,
                "precision": args.precision,
                "threads": args.threads,
                "pdb_path": str(out_dir / f"{name}.pdb"),
            }
        )
        prior = previous.get(name, {})
        same_run = all(
            str(prior.get(col, "")) == str(val)
            for col, val in (
                ("num_loops", args.num_loops),
                ("num_sampling_steps", args.num_sampling_steps),
                ("device", args.device),
                ("precision", args.precision),
            )
        )
        if not args.force and prior.get("status") == "ok" and same_run:
            pdb = out_dir / f"{name}.pdb"
            if pdb.exists() and sha256_file(pdb) == str(prior.get("pdb_sha256", "")):
                row.update({k: prior[k] for k in FOLD_COLUMNS if k != "variant"})
        rows.append(row)

    todo = [r for r in rows if r["status"] != "ok"]
    print(
        f"[fold] fasta={args.fasta} n={len(names)} reuse={len(names) - len(todo)} todo={len(todo)} "
        f"device={args.device} precision={args.precision} loops={args.num_loops} "
        f"steps={args.num_sampling_steps} threads={args.threads} "
        f"loadavg={os.getloadavg()[1]:.2f} host={platform.node()}",
        flush=True,
    )
    write_progress(out_dir, rows, len(names), "loading ESMFold2 weights")
    if not todo:
        save_ledger(rows, ledger_path)
        write_sidecar(ledger_path)
        print("[fold] nothing to do", flush=True)
        return 0

    import torch

    if args.device == "mps":
        apply_mps_patches(torch)
    mps_autocast = args.device == "mps" and args.precision == "bf16"
    torch.set_num_threads(args.threads)
    from esm.models.esmfold2 import (
        ESMFold2InputBuilder,
        EsmFold2Model,
        ProteinInput,
        StructurePredictionInput,
    )

    t0 = time.perf_counter()
    model = EsmFold2Model.from_pretrained(
        args.model_id, device=args.device, esmc_precision=args.precision, local_files_only=True
    )
    model.set_kernel_backend(None)
    model.eval()
    builder = ESMFold2InputBuilder()
    load_s = round(time.perf_counter() - t0, 1)
    rss = round(resource_max_rss_gib(), 2)
    print(f"[fold] load {load_s}s rss_gib={rss}", flush=True)

    for row in todo:
        name = row["variant"]
        seq = seqs[name]
        pdb_path = Path(row["pdb_path"])
        tmp_path = out_dir / f".{name}.pdb.tmp"
        t1 = time.perf_counter()
        try:
            spi = StructurePredictionInput(sequences=[ProteinInput(id="A", sequence=seq)])
            autocast = (
                torch.autocast(device_type="mps", dtype=torch.bfloat16)
                if mps_autocast
                else contextlib.nullcontext()
            )
            with torch.inference_mode(), autocast:
                result = builder.fold(
                    model,
                    spi,
                    num_loops=args.num_loops,
                    num_sampling_steps=args.num_sampling_steps,
                    num_diffusion_samples=args.num_diffusion_samples,
                    seed=args.seed,
                )
            plddt = float(result.plddt.float().mean())
            if result.plddt.shape[-1] != len(seq):
                raise RuntimeError(f"{name}: pLDDT residues {result.plddt.shape[-1]} != {len(seq)}")
            complex_pdb = result.complex.to_protein_complex().normalize_chain_ids_for_pdb()
            complex_pdb.to_pdb(str(tmp_path))
            os.replace(tmp_path, pdb_path)
            row.update(
                {
                    "status": "ok",
                    "plddt_mean": round(plddt, 6),
                    "ptm": (
                        round(float(result.ptm), 6)
                        if getattr(result, "ptm", None) is not None
                        else ""
                    ),
                    "ipdtm": (
                        round(float(result.ipdtm), 6)
                        if getattr(result, "ipdtm", None) is not None
                        else ""
                    ),
                    "fold_s": round(time.perf_counter() - t1, 1),
                    "pdb_sha256": sha256_file(pdb_path),
                    "reason": "",
                }
            )
            print(
                f"[fold] {name} ok len={len(seq)} plddt={plddt:.4f} "
                f"{row['fold_s']}s sha={row['pdb_sha256'][:12]}",
                flush=True,
            )
        except Exception as exc:  # noqa: BLE001 - one bad sequence must not kill the batch
            row["status"] = "failed"
            row["fold_s"] = round(time.perf_counter() - t1, 1)
            row["reason"] = f"{type(exc).__name__}: {exc}"[:400]
            print(f"[fold] {name} FAILED {row['reason']}", flush=True)
        if tmp_path.exists():
            tmp_path.unlink()
        with open(events_path, "a") as handle:
            handle.write(
                json.dumps({"ts": _now(), "load_s": load_s, "host": platform.node(), **row}) + "\n"
            )
        save_ledger(rows, ledger_path)
        write_progress(
            out_dir,
            rows,
            len(names),
            f"sampling loops={args.num_loops} steps={args.num_sampling_steps}",
        )

    save_ledger(rows, ledger_path)
    write_sidecar(ledger_path)
    n_ok = sum(1 for r in rows if r["status"] == "ok")
    n_fail = sum(1 for r in rows if r["status"] == "failed")
    print(f"[fold] done ok={n_ok} failed={n_fail} ledger={ledger_path}", flush=True)
    return 0 if n_fail == 0 else 1


def apply_mps_patches(torch_mod) -> None:
    """MPS must-patches mirroring scripts/22_structures_kpc_panel.py.

    docs/setup_m3max.md: under the outer bf16 autocast ``torch.linalg.det``
    receives bf16 input and crashes on MPS (Kabsch det(U @ Vh)); promote the
    input to fp32. Applied only on the mps device path; the CPU fp32 path
    needs no patches.
    """
    original_det = torch_mod.linalg.det

    def det_fp32(input, *args, **kwargs):  # noqa: PT001 - mirrors torch.linalg.det
        return original_det(input.to(dtype=torch_mod.float32), *args, **kwargs)

    torch_mod.linalg.det = det_fp32


def resource_max_rss_gib() -> float:
    try:
        import resource

        raw = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return raw / 2**30 if sys.platform == "darwin" else raw / 2**20
    except Exception:  # noqa: BLE001 - telemetry only
        return float("nan")


if __name__ == "__main__":
    raise SystemExit(main())
