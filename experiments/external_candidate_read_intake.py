#!/usr/bin/env python3
"""Download frozen public candidate reads with per-file integrity and resumable receipts."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import re
import shutil
import sys
import time
from urllib.parse import urlparse

import external_assembly_pilot as helper


def jobs_from_manifest(manifest, cohort):
    samples = [s for s in manifest["samples"] if s["cohort"] == cohort]
    ids = [s["source_id"] for s in samples]
    if not samples or len(ids) != len(set(ids)):
        raise ValueError("empty or duplicate cohort identity")
    jobs, keys = [], set()
    for sample in samples:
        if not re.fullmatch(r"[A-Za-z0-9_-]+", sample["source_id"]):
            raise ValueError("unsafe source ID")
        if len(sample["runs"]) != 1 or len(sample["runs"][0]["files"]) != 2:
            raise ValueError("frozen paired single-run intake required")
        run = sample["runs"][0]
        if not re.fullmatch(r"[SED]RR[0-9]+", run["run_accession"]):
            raise ValueError("invalid run accession")
        for index, info in enumerate(run["files"], 1):
            url = urlparse(info["url"])
            if (url.scheme != "https" or url.hostname != "ftp.sra.ebi.ac.uk"
                    or url.username or url.password or info["bytes"] <= 0
                    or not re.fullmatch(r"[a-f0-9]{32}", info["md5"])):
                raise ValueError("unexpected public read source or checksum")
            key = f"{run['run_accession']}/read{index}.fastq.gz"
            if key in keys:
                raise ValueError("run/read reused across candidates")
            keys.add(key)
            jobs.append(dict(source_id=sample["source_id"], sample_accession=sample["sample_accession"],
                             run_accession=run["run_accession"], read_index=index, key=key, info=info))
    return jobs


def acquire(job, out, reserve_bytes):
    path = out / "reads" / job["key"]
    path.parent.mkdir(parents=True, exist_ok=True)
    receipt = path.with_suffix(path.suffix + ".receipt.json")
    previous = json.loads(receipt.read_text()) if receipt.exists() else None
    if previous:
        if previous["job"] != job:
            raise ValueError("resume file identity differs")
        if previous["status"] != "VERIFIED":
            return previous  # failed files are retained for explicit review, not silently retried
        if (not path.is_file() or path.stat().st_size != job["info"]["bytes"]
                or helper.digest(path) != previous["file"]["sha256"]):
            raise ValueError("verified read changed on disk")
        return previous
    started = time.monotonic()
    try:
        if shutil.disk_usage(out).free < reserve_bytes + job["info"]["bytes"]:
            raise ValueError("disk reserve would be crossed")
        file = helper.fetch(job["info"], path)
        row = dict(job=job, status="VERIFIED", file=file)
    except Exception as e:
        row = dict(job=job, status="FAILED", error=f"{type(e).__name__}: {e}")
    row["elapsed_seconds"] = time.monotonic() - started
    helper.write(receipt, row)
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--cohort", choices=("japan", "oxford"), required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, choices=(1, 2, 4), default=4)
    ap.add_argument("--reserve-gib", type=int, default=100)
    args = ap.parse_args()
    if args.reserve_gib < 30:
        raise ValueError("at least 30 GiB free-space reserve required")
    args.out.mkdir(parents=True, exist_ok=True)
    jobs = jobs_from_manifest(json.loads(args.manifest.read_text()), args.cohort)
    contract = dict(manifest_sha256=helper.digest(args.manifest), script_sha256=helper.digest(Path(__file__)),
                    fetch_helper_sha256=helper.digest(Path(helper.__file__)), cohort=args.cohort,
                    n_files=len(jobs), n_samples=len({j["source_id"] for j in jobs}),
                    total_expected_bytes=sum(j["info"]["bytes"] for j in jobs),
                    workers=args.workers, reserve_gib=args.reserve_gib, python=sys.version)
    anchor = args.out / "contract.json"
    if anchor.exists() and json.loads(anchor.read_text()) != contract:
        raise ValueError("read intake resume contract changed")
    missing_bytes = sum(j["info"]["bytes"] for j in jobs if not (args.out / "reads" / j["key"]).exists())
    if shutil.disk_usage(args.out).free < missing_bytes + args.reserve_gib * 1024**3:
        raise ValueError("insufficient space for frozen cohort plus reserve")
    helper.write(anchor, contract)
    rows = []
    def state(status):
        verified = [r for r in rows if r["status"] == "VERIFIED"]
        by_sample = {}
        for r in verified:
            key = r["job"]["source_id"]
            by_sample[key] = by_sample.get(key, 0) + 1
        helper.write(args.out / "state.json", dict(status=status, expected_files=len(jobs),
                    completed_files=len(rows), verified_files=len(verified),
                    verified_samples=sum(n == 2 for n in by_sample.values()),
                    failed_files=len(rows)-len(verified),
                    verified_bytes=sum(r["file"]["bytes"] for r in verified),
                    expected_samples=contract["n_samples"], updated_unix=time.time(),
                    independent_validation_passed=False, assemblies_computed=False,
                    phenotype_predictions_computed=False))
    state("RUNNING")
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(acquire, job, args.out, args.reserve_gib * 1024**3) for job in jobs]
        for future in as_completed(futures):
            row = future.result()
            rows.append(row)
            state("RUNNING")
            print(json.dumps(dict(key=row["job"]["key"], status=row["status"], completed=len(rows))), flush=True)
    failed = sum(r["status"] != "VERIFIED" for r in rows)
    helper.write(args.out / "summary.json", dict(contract=contract, rows=rows,
                 n_failed=failed, independent_validation_passed=False, assemblies_computed=False))
    state("COMPLETE" if not failed else "COMPLETE_WITH_FAILURES")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
