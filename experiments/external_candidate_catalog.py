#!/usr/bin/env python3
"""Summarise downloaded public candidate metadata; no new outcome modelling."""
from pathlib import Path
import csv
import hashlib
import json
import re

REPO = Path(__file__).resolve().parents[1]
ROOT = REPO / "results/external_search_20261108"


def rows(path, sep="\t"):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter=sep))


def main():
    historical = rows(REPO / "results/external_validation_20261108/identity_audit_final/historical_crosswalk.csv", ",")
    exposed = {a for r in historical for a in r["all_accessions"].split(";") if a}
    catalog = {}
    for cohort, project in [("liverpool", "PRJNA1297298"), ("oxford", "PRJNA604975"),
                            ("oxford", "PRJNA1007570"), ("japan", "PRJDB10842")]:
        source = rows(ROOT / "raw" / cohort / (project + ".tsv"))
        matches = [r for r in source if any(a in exposed for k in (
            "sample_accession", "secondary_sample_accession", "run_accession")
            for a in r[k].split(";"))]
        catalog[project] = dict(n_runs=len(source),
                               n_samples=len({r["sample_accession"] for r in source}),
                               n_Ecoli_samples=len({r["sample_accession"] for r in source
                                                    if r["scientific_name"] == "Escherichia coli"}),
                               n_overlapping_runs=len(matches),
                               n_overlapping_samples=len({r["sample_accession"] for r in matches}),
                               independent_validation_passed=False)
    ox = rows(ROOT / "raw/oxford/main_data.csv", ",")
    ena = rows(ROOT / "raw/oxford/PRJNA604975.tsv") + rows(ROOT / "raw/oxford/PRJNA1007570.tsv")
    uuid = re.compile(r"[a-f0-9]{8}-[a-f0-9]{4}-[a-f0-9]{4}-[a-f0-9]{4}-[a-f0-9]{12}")
    alias_map = {}
    for row in ena:
        for key in uuid.findall(row["sample_alias"].lower()):
            alias_map.setdefault(key, set()).add(row["sample_accession"])
    ox_link = []
    for row in ox:
        candidates = alias_map.get(row["guuid"].lower(), set())
        ox_link.append(dict(guuid=row["guuid"], sample_accession=";".join(sorted(candidates)),
                           status="UNIQUE_UUID_ALIAS" if len(candidates) == 1 else
                           "UNRESOLVED" if not candidates else "AMBIGUOUS"))
    dest = ROOT / "candidate_catalog"
    dest.mkdir(exist_ok=True)
    with (dest / "oxford_uuid_mapping.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(ox_link[0]))
        w.writeheader()
        w.writerows(ox_link)
    def numeric(value):
        try:
            return float(value)
        except (ValueError, TypeError):
            return None
    mic = [r for r in ox if numeric(r["piptaz_lower"]) is not None and
           numeric(r["piptaz_upper"]) is not None]
    catalog["Oxford_AST"] = dict(n_rows=len(ox), n_unique_uuid=len({r["guuid"] for r in ox}),
                                  n_piptaz_numeric_interval=len(mic),
                                  n_reversed_interval=sum(float(r["piptaz_lower"]) > float(r["piptaz_upper"]) for r in mic),
                                  n_unique_ENA_uuid_links=sum(r["status"] == "UNIQUE_UUID_ALIAS" for r in ox_link),
                                  n_unresolved_ENA_uuid=sum(r["status"] == "UNRESOLVED" for r in ox_link),
                                  n_ambiguous_ENA_uuid=sum(r["status"] == "AMBIGUOUS" for r in ox_link),
                                  note="Transformed interval bounds, not direct SIR; no breakpoint conversion performed.")
    from openpyxl import load_workbook
    workbook = load_workbook(ROOT / "raw/japan/supplementary_dataset6.xlsx", read_only=True, data_only=True)
    it = workbook["Dataset 6"].iter_rows(values_only=True)
    header = next(it)
    japan = [dict(zip(header, r, strict=True)) for r in it if r[0]]
    ec = [r for r in japan if r["genome_species"] == "Escherichia coli"]
    def present(r):
        return r["PIPC/TAZ"] is not None and str(r["PIPC/TAZ"]).strip().lower() not in ("", "n.d.", "na")
    catalog["Japan_AST"] = dict(n_rows=len(japan), n_Ecoli=len(ec),
                                n_piptaz_nonmissing=sum(present(r) for r in japan),
                                n_Ecoli_piptaz_nonmissing=sum(present(r) for r in ec),
                                note="Isolate IDs not yet mapped to BioSample; project overlap cannot be subtracted from AST counts.")
    catalog["historical"] = dict(n_rows=len(historical),
                                  n_unmapped=sum(r["status"] != "BIOSAMPLE_MAPPED" for r in historical))
    (dest / "summary.json").write_text(json.dumps(catalog, indent=2) + "\n")
    hashes = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
              for p in sorted((ROOT / "raw").rglob("*")) if p.is_file()}
    (dest / "raw_sha256.json").write_text(json.dumps(hashes, indent=2) + "\n")
    print(json.dumps(catalog, indent=2))


if __name__ == "__main__":
    main()
