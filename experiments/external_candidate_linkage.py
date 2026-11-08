#!/usr/bin/env python3
"""Link published cohort IDs to public sequence metadata without scoring models."""

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re

REPO = Path(__file__).resolve().parents[1]
ROOT = REPO / "results/external_followup_20261109"
UUID = re.compile(r"(?<![a-f0-9])[a-f0-9]{8}(?:-[a-f0-9]{4}){3}-[a-f0-9]{12}(?![a-f0-9])")
ID_FIELDS = (
    "sample_alias", "sample_title", "strain", "isolate", "experiment_alias",
    "experiment_title", "run_alias",
)


def read(path, delimiter=","):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def write(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def public_aliases(row):
    return {a for field in ("run_accession", "sample_accession", "secondary_sample_accession")
            for a in row[field].split(";") if a}


def main():
    import pandas as pd

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--version", type=int, choices=(1, 2), default=1)
    args = ap.parse_args()
    dest = ROOT / f"linkage_v{args.version}"
    dest.mkdir(exist_ok=False)
    hist_path = REPO / "results/external_validation_20261108/identity_audit_final/historical_crosswalk.csv"
    hist = read(hist_path)
    historical = {a for r in hist for a in r["all_accessions"].split(";") if a}
    sources = [hist_path]
    catalogs = {}
    for cohort, projects in (("oxford", ("PRJNA604975", "PRJNA1007570")),
                             ("japan", ("PRJDB10842",))):
        runs = []
        for project in projects:
            suffix = "_enriched.tsv" if args.version == 1 else "_identity_v2.tsv"
            path = ROOT / "raw" / (project + suffix)
            meta = json.loads(path.with_suffix(".source.json").read_text())
            assert hashlib.sha256(path.read_bytes()).hexdigest() == meta["sha256"]
            sources.append(path)
            runs.extend(read(path, "\t"))
        by_key = defaultdict(list)
        evidence = defaultdict(set)
        for run in runs:
            fields = ID_FIELDS + (("library_name", "sample_description", "description")
                                  if args.version == 2 else ())
            for field in fields if cohort == "oxford" else ("strain", "isolate", "sample_alias"):
                keys = UUID.findall(run[field].lower()) if cohort == "oxford" else [run[field].strip()]
                for key in keys:
                    if key:
                        by_key[key].append(run)
                        evidence[key].add(field)
        if cohort == "oxford":
            path = REPO / "results/external_search_20261108/raw/oxford/main_data.csv"
            inputs = read(path)
        else:
            path = REPO / "results/external_search_20261108/raw/japan/supplementary_dataset6.xlsx"
            inputs = pd.read_excel(path, sheet_name="Dataset 6", dtype=str).fillna("").to_dict("records")
            inputs = [r for r in inputs if r["isolate ID"]]
        sources.append(path)
        output = []
        for r in inputs:
            key = r["guuid"].lower() if cohort == "oxford" else r["isolate ID"].strip()
            matches = {x["run_accession"]: x for x in by_key[key]}
            samples = sorted({x["sample_accession"] for x in matches.values()})
            overlap = any(public_aliases(x) & historical for x in matches.values())
            status = "UNRESOLVED" if not samples else "UNIQUE_SAMPLE" if len(samples) == 1 else "MULTIPLE_SAMPLES"
            species = sorted({x["scientific_name"] for x in matches.values()})
            row = dict(cohort=cohort, source_id=key, status=status,
                       sample_accessions=";".join(samples), run_accessions=";".join(sorted(matches)),
                       match_fields=";".join(sorted(evidence[key])),
                       historical_accession_overlap=overlap, public_species=";".join(species),
                       source_species="" if cohort == "oxford" else r["genome_species"],
                       piptaz_lower=r.get("piptaz_lower", ""), piptaz_upper=r.get("piptaz_upper", ""),
                       piptaz_published=r.get("PIPC/TAZ", ""),
                       collection_dates=";".join(sorted({x["collection_date"] for x in matches.values()})))
            output.append(row)
        assert len({r["source_id"] for r in output}) == len(output)
        write(dest / (cohort + "_identity.csv"), output)
        eligible = [r for r in output if r["status"] == "UNIQUE_SAMPLE" and
                    not r["historical_accession_overlap"] and
                    r["public_species"] == "Escherichia coli" and
                    (cohort == "oxford" or r["source_species"] == "Escherichia coli")]
        missing = {"", "na", "n.d.", "nan"}
        with_ast = [r for r in eligible if
                    (all(r[k].lower() not in missing for k in ("piptaz_lower", "piptaz_upper"))
                     if cohort == "oxford" else r["piptaz_published"].lower() not in missing)]
        catalogs[cohort] = dict(
            n_input=len(output), statuses=dict(Counter(r["status"] for r in output)),
            n_any_historical_alias_overlap=sum(r["historical_accession_overlap"] for r in output),
            n_unique_no_known_alias_overlap_ecoli=len(eligible),
            n_unique_no_known_alias_overlap_ecoli_with_piptaz=len(with_ast),
            label_scale="published log2 interval bounds; not converted to SIR" if cohort == "oxford"
            else "published MIC text; not converted to SIR",
            patient_independence_verified=False, sequence_overlap_verified=False,
            predictions_computed=False, independent_validation_passed=False,
        )
        write(dest / (cohort + "_candidate_inputs.csv"), with_ast)
        if cohort == "japan":
            catalogs[cohort]["candidate_piptaz_raw_counts"] = dict(Counter(r["piptaz_published"] for r in with_ast))
    (dest / "summary.json").write_text(json.dumps(catalogs, indent=2) + "\n")
    (dest / "input_sha256.json").write_text(json.dumps({str(p.relative_to(REPO)):
        hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}, indent=2) + "\n")
    print(json.dumps(catalogs, indent=2))


if __name__ == "__main__":
    main()
