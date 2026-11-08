#!/usr/bin/env python3
"""Read-only historical sequence audit and isolated public recovery.

No model, split or original assembly is modified. Restored assemblies only
qualify as historical-identical when their SHA matches the historical manifest.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import time


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def manifest(path):
    with Path(path).open() as f:
        rows = list(csv.DictReader(f))  # historical .tsv is actually CSV
    latest = {}
    for r in rows:
        latest[r["genome_id"]] = r
    return latest


def write_json(path, data):
    Path(path).write_text(json.dumps(data, indent=2) + "\n")


def verify(args):
    args.out.mkdir(parents=True, exist_ok=False)
    m = manifest(args.assemblies / "manifest.tsv")
    expected = {Path(p).stem for p in args.inputs.read_text().splitlines() if p}
    present = {p.stem for p in args.assemblies.glob("*.fna")}
    def check(g):
        p = args.assemblies / (g + ".fna")
        r = m.get(g, {})
        digest = sha(p) if p.exists() else ""
        status = ("MISSING" if not p.exists() else "NO_MANIFEST" if not r else
                  "OK" if r.get("status") == "ok" and r.get("sha256") == digest
                  else "HASH_OR_STATUS_MISMATCH")
        return dict(genome_id=g, path=str(p), status=status, sha256=digest,
                    expected_sha256=r.get("sha256", ""),
                    bytes=p.stat().st_size if p.exists() else 0)
    started = time.monotonic()
    rows = []
    with (args.out / "files.csv").open("w") as f:
        writer = csv.DictWriter(f, fieldnames=["genome_id", "path", "status", "sha256", "expected_sha256", "bytes"])
        writer.writeheader()
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
            for row in pool.map(check, sorted(expected)):
                rows.append(row)
                writer.writerow(row)
                if len(rows) % 1000 == 0:
                    f.flush()
                    print("VERIFIED", len(rows), "elapsed", round(time.monotonic()-started), flush=True)
    summary = dict(n_expected=len(expected), n_present=len(present), n_ok=sum(r["status"] == "OK" for r in rows),
                   n_missing=len(expected-present), n_extra=len(present-expected),
                   total_bytes=sum(r["bytes"] for r in rows),
                   manifest_sha256=sha(args.assemblies / "manifest.tsv"),
                   inputs_sha256=sha(args.inputs), files_sha256=sha(args.out / "files.csv"),
                   elapsed_s=round(time.monotonic()-started, 2))
    summary["passed"] = summary["n_ok"] == len(expected) and summary["n_missing"] == 0
    write_json(args.out / "summary.json", summary)
    print(json.dumps(summary), flush=True)


def recover(args):
    args.out.mkdir(parents=True, exist_ok=False)
    m = manifest(args.assemblies / "manifest.tsv")
    with args.ids.open() as f:
        ids = [r["genome_id"] for r in csv.DictReader(f)]
    if len(ids) != len(set(ids)):
        raise ValueError("duplicate recovery IDs")
    source = args.repo / "scripts/04_download_assemblies.py"
    spec = importlib.util.spec_from_file_location("recovery_download", source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    def one(g):
        old = m.get(g, {})
        if old.get("status") != "ok" or not old.get("sha256"):
            return dict(genome_id=g, status="NO_HISTORICAL_DIGEST", expected_sha256="")
        _, status, result = module.download_one(g, old["species"], args.out)
        got = result.get("sha256", "")
        return dict(genome_id=g, status=("RESTORED_IDENTICAL" if got == old["sha256"]
                                        else "FAILED" if status == "failed" else "SOURCE_DRIFT"),
                    expected_sha256=old["sha256"], actual_sha256=got,
                    source_result=result)
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        for row in pool.map(one, ids):
            rows.append(row)
            write_json(args.out / "progress.json", rows)
            print(row["genome_id"], row["status"], flush=True)
    write_json(args.out / "summary.json", dict(n_requested=len(ids),
        n_restored_identical=sum(r["status"] == "RESTORED_IDENTICAL" for r in rows),
        n_failed=sum(r["status"] == "FAILED" for r in rows), rows=rows,
        downloader_sha256=sha(source), id_list_sha256=sha(args.ids),
        original_manifest_sha256=sha(args.assemblies / "manifest.tsv")))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("command", choices=["verify", "recover"])
    ap.add_argument("--assemblies", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--inputs", type=Path)
    ap.add_argument("--ids", type=Path)
    ap.add_argument("--repo", type=Path)
    args = ap.parse_args()
    if args.command == "verify":
        verify(args)
    else:
        recover(args)


if __name__ == "__main__":
    main()
