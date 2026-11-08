#!/usr/bin/env python3
"""Bounded public-cohort assembly, preserving failures and never computing model scores."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time

import external_assembly_pilot as pilot


def quality(assembly, fastp_json):
    stats = pilot.assembly_stats(assembly, 500)
    filtered = json.loads(fastp_json.read_text())["summary"]["after_filtering"]
    depth = filtered["total_bases"] / stats["total_bp"] if stats["total_bp"] else 0.
    checks = dict(total_bp=4_000_000 <= stats["total_bp"] <= 7_000_000,
                  n50=stats["n50"] >= 20_000, contigs=stats["n_contigs"] <= 500,
                  gc=stats["gc_fraction"] is not None and .45 <= stats["gc_fraction"] <= .60,
                  depth=depth >= 20)
    return dict(stats=stats, filtered_total_bases=filtered["total_bases"], estimated_depth=depth,
                checks=checks, technical_qc="PASS" if all(checks.values()) else "FAIL",
                species_contamination_verified=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--protocol", type=Path, required=True)
    ap.add_argument("--prefix", type=Path, required=True)
    ap.add_argument("--pilot-root", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--cohort", choices=("japan", "oxford"), required=True)
    ap.add_argument("--workers", type=int, choices=(1, 2), default=2)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    samples = [s for s in json.loads(args.manifest.read_text())["samples"] if s["cohort"] == args.cohort]
    if not samples or any(len(s["runs"]) != 1 for s in samples):
        raise ValueError("this frozen intake has one eligible run per sample; inspect other manifests")
    if len({s["source_id"] for s in samples}) != len(samples):
        raise ValueError("duplicate sample IDs")
    worker = Path(pilot.__file__).resolve()
    contract = dict(manifest_sha256=pilot.digest(args.manifest), protocol_sha256=pilot.digest(args.protocol),
                    worker_sha256=pilot.digest(worker), script_sha256=pilot.digest(Path(__file__)),
                    cohort=args.cohort, n_samples=len(samples), workers=args.workers,
                    model_predictions_computed=False)
    anchor = args.out / "contract.json"
    if anchor.exists() and json.loads(anchor.read_text()) != contract:
        raise ValueError("cohort resume contract changed")
    pilot.write(anchor, contract)

    def run(sample):
        started = time.monotonic()
        root = args.out / sample["source_id"]
        root.mkdir(exist_ok=True)
        final = root / "receipt.json"
        if final.exists():
            result = json.loads(final.read_text())
            if result["status"] == "ASSEMBLED":
                if pilot.digest(Path(result["assembly"])) != result["assembly_sha256"]:
                    raise ValueError("completed assembly changed")
            return result
        r = sample["runs"][0]
        item = dict(cohort=sample["cohort"], source_id=sample["source_id"],
                    sample_accession=sample["sample_accession"], run_accession=r["run_accession"], files=r["files"])
        result = dict(sample=item)
        try:
            receipt = args.pilot_root / args.cohort / r["run_accession"] / "summary.json"
            reuse = False
            if receipt.exists():
                old = json.loads(receipt.read_text())
                if old["sample"] != item or old["status"] != "ASSEMBLED":
                    raise ValueError("existing pilot identity/status differs")
                reuse = True
            else:
                if shutil.disk_usage(args.out).free < 30 * 1024 ** 3:
                    raise ValueError("less than 30 GiB free; retained as NOT_RUN rather than deleting data")
                manifest = root / "input.json"
                pilot.write(manifest, dict(samples=[item]))
                out = root / "run"
                cmd = [sys.executable, str(worker), "--manifest", str(manifest),
                       "--prefix", str(args.prefix), "--out", str(out)]
                with (root / "worker.log").open("wb") as log:
                    subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
                receipt = out / args.cohort / r["run_accession"] / "summary.json"
                old = json.loads(receipt.read_text())
            fasta = Path(old["assembly"])
            if pilot.digest(fasta) != old["assembly_sha256"]:
                raise ValueError("assembly SHA differs")
            if len(old["reads"]) != 2:
                raise ValueError("paired reads missing from receipt")
            for recorded, expected in zip(old["reads"], r["files"], strict=True):
                read = Path(recorded["path"])
                if (recorded["bytes"] != expected["bytes"] or recorded["md5"] != expected["md5"]
                        or pilot.digest(read) != recorded["sha256"]):
                    raise ValueError("raw-read integrity changed")
            qc = quality(fasta, receipt.parent / "fastp.json")
            result.update(status="ASSEMBLED", source_receipt=str(receipt),
                          source_receipt_sha256=pilot.digest(receipt), reused_technical_pilot=reuse,
                          assembly=str(fasta), assembly_sha256=old["assembly_sha256"], **qc)
        except Exception as e:
            result.update(status="FAILED", error=f"{type(e).__name__}: {e}")
        result["elapsed_seconds"] = time.monotonic() - started
        pilot.write(final, result)
        return result

    rows = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs = {pool.submit(run, s): s for s in samples}
        for future in as_completed(jobs):
            result = future.result()
            rows.append(result)
            pilot.write(args.out / "state.json", dict(completed=len(rows), expected=len(samples),
                        assembled=sum(r["status"] == "ASSEMBLED" for r in rows),
                        technical_qc_pass=sum(r.get("technical_qc") == "PASS" for r in rows),
                        independent_validation_passed=False, model_predictions_computed=False))
            print(json.dumps(dict(source_id=result["sample"]["source_id"], status=result["status"],
                                  qc=result.get("technical_qc"), n_completed=len(rows))), flush=True)
    pilot.write(args.out / "summary.json", dict(contract=contract, samples=rows,
                independent_validation_passed=False, model_predictions_computed=False))
    if any(r["status"] != "ASSEMBLED" for r in rows):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
