#!/usr/bin/env python3
"""Freeze public-read intake and versioned phenotypes before any candidate scoring."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
ROOT = REPO / "results/external_followup_20261109"
OXFORD_MIC = {(-1., 2.): "<=4", (2., 3.): "8", (3., 4.): "16",
              (4., 5.): "32", (5., 6.): "64", (6., 9.): ">64"}


def phenotype(row):
    if row["cohort"] == "oxford":
        pair = (float(row["piptaz_lower"]), float(row["piptaz_upper"]))
        if pair not in OXFORD_MIC:
            raise ValueError(f"unrecognised Oxford censoring interval: {pair}")
        mic = OXFORD_MIC[pair]
    else:
        mic = row["piptaz_published"].strip().replace("≤", "<=").replace(" ", "")
    categories = {"<=4": "S", "4": "S", "8": "S", "16": "SDD",
                  "32": "R", "64": "R", ">64": "R"}
    if mic not in categories:
        raise ValueError(f"unrecognised published piperacillin MIC: {mic}")
    category = categories[mic]
    return dict(mic_piperacillin_mg_l=mic, tazobactam_mg_l=4,
                interpretation="CLSI_2022_Enterobacterales",
                category=category, binary_label={"S": 0, "R": 1}.get(category),
                label_status="EXCLUDED_SDD" if category == "SDD" else "R_VS_S")


def read(path, delimiter=","):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=ROOT / "candidate_manifest_v2")
    args = ap.parse_args()
    sources = [Path(__file__), REPO / "docs/external_candidate_processing_protocol_2026-11-09.md"]
    metadata, platforms = {}, {}
    for project in ("PRJDB10842", "PRJNA604975", "PRJNA1007570"):
        for suffix, dest in (("identity_v2", metadata), ("platform", platforms)):
            path = ROOT / "raw" / f"{project}_{suffix}.tsv"
            if sha(path) != json.loads(path.with_suffix(".source.json").read_text())["sha256"]:
                raise ValueError("ENA input SHA differs")
            sources.append(path)
            for r in read(path, "\t"):
                key = r["run_accession"]
                if key in dest and dest[key] != r:
                    raise ValueError("conflicting run metadata")
                dest[key] = r
    rows, samples, run_exclusions = [], [], []
    for cohort in ("japan", "oxford"):
        path = ROOT / "linkage_v2" / (cohort + "_candidate_inputs.csv")
        sources.append(path)
        for row in sorted(read(path), key=lambda x: x["source_id"]):
            runs = []
            for run in row["run_accessions"].split(";"):
                data, platform = metadata[run], platforms[run]
                reason = None
                declared_genomic = (platform["library_strategy"] == "WGS" and
                                    platform["library_source"] == "GENOMIC")
                author_wgs = (cohort == "oxford" and data["study_accession"] == "PRJNA604975"
                              and platform["library_strategy"] == "OTHER"
                              and platform["library_source"] == "OTHER")
                if (platform["instrument_platform"] != "ILLUMINA" or
                        platform["library_layout"] != "PAIRED" or
                        not (declared_genomic or author_wgs)):
                    reason = "NOT_PAIRED_ILLUMINA_GENOMIC_WGS"
                urls, sizes, md5 = [data[k].split(";") for k in
                                    ("fastq_ftp", "fastq_bytes", "fastq_md5")]
                if not reason and (not len(urls) == len(sizes) == len(md5) == 2 or
                                   any(not s for s in urls + sizes + md5)):
                    reason = "MISSING_TWO_COMPLETE_FASTQ_RECORDS"
                if reason:
                    run_exclusions.append(dict(cohort=cohort, source_id=row["source_id"],
                                               run=run, reason=reason))
                    continue
                if data["sample_accession"] != row["sample_accessions"]:
                    raise ValueError("sample/run identity changed")
                files = [dict(url="https://" + u, bytes=int(n), md5=h)
                         for u, n, h in zip(urls, sizes, md5, strict=True)]
                if any(f["bytes"] <= 0 or len(f["md5"]) != 32 for f in files):
                    raise ValueError("invalid FASTQ checksum or size")
                runs.append(dict(run_accession=run, files=files,
                                 genomic_evidence="AUTHOR_WGS_ENA_OTHER" if author_wgs
                                 else "ENA_WGS_GENOMIC"))
            rows.append(dict(**row, **phenotype(row),
                             sequence_intake_status="READY" if runs else "NO_ELIGIBLE_READS"))
            if runs:
                samples.append(dict(cohort=cohort, source_id=row["source_id"],
                                    sample_accession=row["sample_accessions"], runs=runs))
    args.out.mkdir(exist_ok=False)
    with (args.out / "phenotypes.csv").open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    payload = dict(selection="all frozen unique-sample E. coli candidates, regardless of phenotype; all eligible paired Illumina runs", samples=samples,
                   run_exclusions=run_exclusions, model_predictions_computed=False,
                   patient_independence_verified=False,
                   inputs={str(p.relative_to(REPO)): sha(p) for p in sources})
    (args.out / "assembly_manifest.json").write_text(json.dumps(payload, indent=2) + "\n")
    summary = {}
    for cohort in ("japan", "oxford"):
        selected = [r for r in rows if r["cohort"] == cohort]
        ss = [r for r in samples if r["cohort"] == cohort]
        summary[cohort] = dict(n_candidates=len(selected),
                              category_counts=dict(Counter(r["category"] for r in selected)),
                              n_sequence_ready=len(ss),
                              n_runs=sum(len(s["runs"]) for s in ss),
                              raw_bytes=sum(f["bytes"] for s in ss for r in s["runs"] for f in r["files"]))
    summary["outputs"] = {p.name: sha(p) for p in args.out.iterdir() if p.is_file()}
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
