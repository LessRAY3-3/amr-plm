#!/usr/bin/env python3
"""Integrity-checked public-read pilot; no labels or model predictions are consumed."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time
import urllib.request


def digest(path, kind="sha256"):
    h = hashlib.new(kind)
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def write(path, obj):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(obj, indent=2) + "\n")
    temp.replace(path)


def fetch(info, path):
    def valid(p):
        return p.exists() and p.stat().st_size == info["bytes"] and digest(p, "md5") == info["md5"]
    if path.exists():
        if not valid(path):
            raise ValueError(f"existing read checksum mismatch: {path}")
    else:
        for attempt in range(3):
            temp = path.with_suffix(".part")
            try:
                req = urllib.request.Request(info["url"], headers={"User-Agent": "amr-sequence-audit/1.0"})
                with urllib.request.urlopen(req, timeout=120) as src, temp.open("wb") as dest:
                    for block in iter(lambda: src.read(1 << 20), b""):
                        dest.write(block)
                if not valid(temp):
                    raise ValueError("download bytes/MD5 mismatch")
                temp.replace(path)
                break
            except Exception:
                if attempt == 2:
                    raise
                time.sleep(2 ** attempt)
    return dict(path=str(path), bytes=path.stat().st_size, md5=digest(path, "md5"), sha256=digest(path))


def assembly_stats(path, minimum):
    sequences, chunks = [], []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if chunks:
                sequences.append("".join(chunks).upper())
            chunks = []
        else:
            chunks.append(line.strip())
    if chunks:
        sequences.append("".join(chunks).upper())
    sequences = [s for s in sequences if len(s) >= minimum]
    lengths = sorted(map(len, sequences), reverse=True)
    total, partial, n50 = sum(lengths), 0, 0
    for n in lengths:
        partial += n
        if partial >= total / 2:
            n50 = n
            break
    return dict(minimum_contig_length=minimum, n_contigs=len(lengths), total_bp=total, n50=n50,
                gc_fraction=sum(s.count("G") + s.count("C") for s in sequences) / total if total else None)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--prefix", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["PATH"] = str(args.prefix / "bin") + os.pathsep + env["PATH"]
    fastp, spades = args.prefix / "bin/fastp", args.prefix / "bin/spades.py"
    version = {str(p): subprocess.check_output([str(p), "--version"], stderr=subprocess.STDOUT,
                                               text=True, env=env).strip() for p in (fastp, spades)}
    contract = dict(manifest_sha256=digest(args.manifest), script_sha256=digest(Path(__file__)),
                    versions=version, fastp_threads=4, spades_threads=4, spades_memory_gb=12,
                    no_model_predictions=True)
    anchor = args.out / "input_contract.json"
    if anchor.exists() and json.loads(anchor.read_text()) != contract:
        raise ValueError("pilot resume contract changed")
    write(anchor, contract)
    rows = []
    for sample in json.loads(args.manifest.read_text())["samples"]:
        folder = args.out / sample["cohort"] / sample["run_accession"]
        folder.mkdir(parents=True, exist_ok=True)
        receipt = folder / "summary.json"
        if receipt.exists():
            previous = json.loads(receipt.read_text())
            if previous.get("status") == "ASSEMBLED":
                if digest(Path(previous["assembly"])) != previous["assembly_sha256"]:
                    raise ValueError("completed assembly SHA changed")
                rows.append(previous)
                continue
            raise ValueError("failed pilot retained; inspect before any retry")
        started = time.monotonic()
        result = dict(sample=sample, commands=[])
        try:
            paths = [folder / (f"read{i + 1}.fastq.gz") for i in range(2)]
            result["reads"] = [fetch(f, p) for f, p in zip(sample["files"], paths, strict=True)]
            cleaned = [folder / f"clean{i + 1}.fastq.gz" for i in range(2)]
            cmd = [str(fastp), "-i", str(paths[0]), "-I", str(paths[1]),
                   "-o", str(cleaned[0]), "-O", str(cleaned[1]), "--detect_adapter_for_pe",
                   "--thread", "4", "--json", str(folder / "fastp.json"),
                   "--html", str(folder / "fastp.html")]
            commands = [(cmd, folder / "fastp.log"),
                        ([str(spades), "--isolate", "-1", str(cleaned[0]), "-2", str(cleaned[1]),
                          "-t", "4", "-m", "12", "-o", str(folder / "assembly")], folder / "spades.log")]
            for cmd, log in commands:
                result["commands"].append(cmd)
                with log.open("wb") as f:
                    subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, env=env, check=True)
            fasta = folder / "assembly/contigs.fasta"
            result.update(status="ASSEMBLED", assembly=str(fasta), assembly_sha256=digest(fasta),
                          all_contigs=assembly_stats(fasta, 0), min500=assembly_stats(fasta, 500),
                          cleaned_sha256=[digest(p) for p in cleaned])
        except Exception as e:
            result.update(status="FAILED", error=f"{type(e).__name__}: {e}")
        result["elapsed_seconds"] = time.monotonic() - started
        write(receipt, result)
        rows.append(result)
        print(json.dumps(dict(run=sample["run_accession"], status=result["status"],
                              elapsed_seconds=result["elapsed_seconds"])), flush=True)
    write(args.out / "summary.json", dict(contract=contract, samples=rows))
    if any(r["status"] != "ASSEMBLED" for r in rows):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
