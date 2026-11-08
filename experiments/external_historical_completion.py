#!/usr/bin/env python3
"""Restore the uncovered historical panel against original per-file digests.

Append-only result journal and atomic downloader files enable bounded resume.
Only public sequence endpoints are queried; no original assembly is modified.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import time


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--fingerprints", type=Path, required=True)
    ap.add_argument("--downloader", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    if not 1 <= args.workers <= 4:
        raise ValueError("workers must be between 1 and 4")
    with args.manifest.open() as f:
        records = {r["genome_id"]: r for r in csv.DictReader(f)}
    with args.fingerprints.open() as f:
        covered = {r["genome_id"] for r in csv.DictReader(f)}
    ids = sorted(set(records) - covered)
    if len(records) != 22866 or len(covered) != 13555 or len(ids) != 9311:
        raise ValueError("historical coverage contract changed")
    if any(records[g]["status"] != "ok" or len(records[g]["sha256"]) != 64 for g in ids):
        raise ValueError("missing historical digest")
    contract = dict(n_expected=9311, workers=args.workers,
                    expected_bytes=sum(int(records[g]["bytes"]) for g in ids),
                    inputs={str(p): sha(p) for p in (args.manifest, args.fingerprints, args.downloader)},
                    worker_sha256=sha(Path(__file__)))
    args.out.mkdir(parents=True, exist_ok=True)
    cp = args.out / "input_contract.json"
    if cp.exists():
        if json.loads(cp.read_text()) != contract:
            raise ValueError("resume input contract differs")
    else:
        cp.write_text(json.dumps(contract, indent=2) + "\n")
    spec = importlib.util.spec_from_file_location("historical_downloader", args.downloader)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    sequences = args.out / "sequences"
    sequences.mkdir(exist_ok=True)
    def one(g):
        record = records[g]
        path = sequences / (g + ".fna")
        if not path.exists():
            _, status, result = module.download_one(g, record["species"], sequences)
            if status == "failed":
                return dict(genome_id=g, status="DOWNLOAD_FAILED", detail=result)
        digest = sha(path)
        return dict(genome_id=g,
                    status="RESTORED_IDENTICAL" if digest == record["sha256"] else "SOURCE_DRIFT",
                    sha256=digest, expected_sha256=record["sha256"], bytes=path.stat().st_size)
    rows = []
    start = time.monotonic()
    with (args.out / "attempts.jsonl").open("a") as journal:
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            futures = {pool.submit(one, g): g for g in ids}
            for future in as_completed(futures):
                g = futures[future]
                try:
                    row = future.result()
                except Exception as e:
                    row = dict(genome_id=g, status="ERROR", error=repr(e))
                rows.append(row)
                journal.write(json.dumps(row) + "\n")
                journal.flush()
                if len(rows) % 100 == 0 or row["status"] != "RESTORED_IDENTICAL":
                    print(len(rows), row["genome_id"], row["status"],
                          round(time.monotonic() - start, 1), flush=True)
    rows.sort(key=lambda r: r["genome_id"])
    result = dict(n_expected=len(ids), n_finished=len(rows),
                  n_restored_identical=sum(r["status"] == "RESTORED_IDENTICAL" for r in rows),
                  elapsed_s=time.monotonic() - start, rows=rows,
                  independent_validation_passed=False)
    result["all_historical_bytes_restored"] = result["n_restored_identical"] == 9311
    (args.out / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    if not result["all_historical_bytes_restored"]:
        raise SystemExit("incomplete: failures/source drift require reconciliation")
    print("COMPLETE", len(rows), flush=True)


if __name__ == "__main__":
    main()
