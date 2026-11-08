#!/usr/bin/env python3
"""Download public identity fields for candidate cohorts; no prediction or MIC conversion."""

import argparse
import concurrent.futures
import csv
import hashlib
import io
import json
from datetime import datetime, timezone
from pathlib import Path
import urllib.parse
import urllib.request

ROOT = Path(__file__).resolve().parents[1] / "results/external_followup_20261109"
PROJECTS = ("PRJNA604975", "PRJNA1007570", "PRJDB10842")
FIELDS = (
    "run_accession,study_accession,sample_accession,secondary_sample_accession,"
    "scientific_name,sample_alias,sample_title,strain,isolate,experiment_alias,"
    "experiment_title,run_alias,collection_date,country,fastq_ftp,fastq_bytes,"
    "fastq_md5,submitted_ftp,submitted_bytes,submitted_md5,first_public"
)


def fetch(project, extended=False):
    fields = FIELDS + (",library_name,sample_description,description" if extended else "")
    suffix = "_identity_v2.tsv" if extended else "_enriched.tsv"
    dest = ROOT / "raw" / (project + suffix)
    receipt = dest.with_suffix(".source.json")
    query = urllib.parse.urlencode(dict(
        accession=project, result="read_run", fields=fields, format="tsv"
    ))
    url = "https://www.ebi.ac.uk/ena/portal/api/filereport?" + query
    if dest.exists():
        meta = json.loads(receipt.read_text())
        if meta["url"] != url or meta["sha256"] != hashlib.sha256(dest.read_bytes()).hexdigest():
            raise ValueError("existing source mismatch")
    else:
        with urllib.request.urlopen(url, timeout=90) as response:
            data = response.read(50_000_001)
        if len(data) > 50_000_000:
            raise ValueError("response size limit exceeded")
        rows = list(csv.DictReader(io.StringIO(data.decode()), delimiter="\t"))
        if not rows or set(rows[0]) != set(fields.split(",")):
            raise ValueError("unexpected schema or empty project")
        if any(r["study_accession"] != project for r in rows):
            raise ValueError("wrong project")
        with dest.open("xb") as stream:
            stream.write(data)
        receipt.write_text(json.dumps(dict(
            url=url, sha256=hashlib.sha256(data).hexdigest(), n_runs=len(rows),
            bytes=len(data), utc=datetime.now(timezone.utc).isoformat(),
        ), indent=2) + "\n")
    return project, json.loads(receipt.read_text())["n_runs"]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--extended", action="store_true")
    args = ap.parse_args()
    (ROOT / "raw").mkdir(parents=True, exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        for result in pool.map(lambda project: fetch(project, args.extended), PROJECTS):
            print(result, flush=True)


if __name__ == "__main__":
    main()
