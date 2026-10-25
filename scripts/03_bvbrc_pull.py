#!/usr/bin/env python3
"""BV-BRC genome-level AST puller (G1 sample-size pilot, beta-lactams).

Queries the public BV-BRC Data API (RQL syntax, no auth, API v1.9.3) for
Candidate AST rows of Escherichia coli (taxon 562) and Klebsiella pneumoniae
(taxon 573), joins genome metadata (country / collection year / contigs), and
writes:

  data/processed/bvbrc_ast_raw.csv    detail rows (one row per AST record)
  data/processed/bvbrc_ast_stats.csv  species x drug summary (G1 evidence)

Definitions (frozen for reproducibility):
  * species scope = genomes whose ``taxon_lineage_ids`` contain 562/573
    (``eq(taxon_id, T)`` matches the exact taxid only and MISSES subspecies /
    strain-level taxids, so lineage is resolved first and all member taxids
    are pulled via ``in(taxon_id, (...))``).
  * server prefilter = rows WITHOUT ``computational_method``. This is NOT
    sufficient evidence of measurement: legacy predictions can be marked in
    laboratory_typing_method. Raw exports preserve all candidates and source
    status; pilot statistics use confirmed laboratory records only. Stage 14
    resolves labels and applies the independent-genome feasibility criteria.
  * MIC row = numeric ``measurement_value`` plus a concentration unit
    (mg/L, ug/ml, ...) or a lab method containing "mic".
  * S/I/R row = ``resistant_phenotype`` in the recognized S/I/R vocabulary;
    R fraction (genome level) = genomes with >=1 R record / genomes with
    >=1 S/I/R record for that drug.

Subcommands:
  pull   page all rows into logs/bvbrc/parts/ (resumable, state in
         logs/bvbrc/state.json: offset + byte checkpoint per part)
  build  join parts -> raw CSV + stats CSV + sha256 manifest update
  all    pull + build

Compliance: <=4 req/s (>=0.26 s between requests), exponential backoff on
429/5xx/timeouts; if the measured-row total ever exceeds 5,000,000 the build
writes only the first 500,000 detail rows (stats still computed over all rows)
and says so loudly.

Usage (from the repo root, standard library only):
  python3 scripts/03_bvbrc_pull.py all
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import random
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

from amr_contract import classify_source

API = "https://www.bv-brc.org/api/"
USER_AGENT = (
    "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 "
    "(KHTML, like Gecko) Chrome/126.0 Safari/537.36"
)
HEADERS = {"Accept": "application/solr+json", "User-Agent": USER_AGENT}

SPECIES = {562: "Escherichia coli", 573: "Klebsiella pneumoniae"}

PAGE_SIZE = 10000
TAXID_CHUNK = 400  # keeps the in(...) URL well under common limits
MIN_INTERVAL = 0.26  # <= ~3.8 req/s, headroom under the 5 req/s cap
MAX_RETRIES = 7
RETRYABLE_HTTP = {429, 500, 502, 503, 504}

DETAIL_ROW_CAP = 5_000_000
DETAIL_ROW_LIMIT_IF_CAPPED = 500_000

AMR_FIELDS = [
    "genome_id",
    "genome_name",
    "taxon_id",
    "antibiotic",
    "measurement",
    "measurement_sign",
    "measurement_value",
    "measurement_unit",
    "resistant_phenotype",
    "laboratory_typing_method",
    "testing_standard",
    "evidence",
    "computational_method",
    "date_inserted",
]
GENOME_FIELDS = [
    "genome_id",
    "genome_name",
    "species",
    "taxon_id",
    "contigs",
    "genome_status",
    "genome_quality",
    "isolation_country",
    "geographic_location",
    "host_name",
    "collection_year",
    "collection_date",
]

RAW_FIELDS = [
    "genome_id",
    "genome_name",
    "species",
    "taxon_id",
    "drug",
    "mic_value",
    "mic_sign",
    "mic_unit",
    "sir",
    "method",
    "testing_standard",
    "country",
    "geographic_location",
    "host_name",
    "collection_year",
    "collection_date",
    "contigs",
    "genome_status",
    "amr_date_inserted",
    "evidence",
    "computational_method",
    "source_status",
]

STATS_FIELDS = [
    "species",
    "taxon_id",
    "drug",
    "n_genomes_ast",
    "n_genomes_mic",
    "n_genomes_sir",
    "n_genomes_r",
    "r_frac_genome",
    "n_records",
    "n_records_mic",
    "n_records_sir",
    "n_records_r",
    "r_frac_record",
    "matched_antibiotic_names",
]

# Canonical beta-lactam targets -> accepted raw name variants after
# normalization (lowercase, "_" and "-" folded to "/", whitespace collapsed).
TARGET_DRUGS = {
    "ampicillin": {"ampicillin"},
    "piperacillin/tazobactam": {"piperacillin/tazobactam", "tazobactam/piperacillin"},
    "cefotaxime": {"cefotaxime"},
    "ceftazidime": {"ceftazidime"},
    "ceftriaxone": {"ceftriaxone"},
    "cefpodoxime": {"cefpodoxime", "cefpodoxime proxetil"},
    "aztreonam": {"aztreonam"},
    "meropenem": {"meropenem"},
    "imipenem": {"imipenem"},
    "ertapenem": {"ertapenem"},
    "ceftazidime/avibactam": {"ceftazidime/avibactam", "ceftazidime+avibactam"},
}
DRUG_ALIASES = {alias: canon for canon, aliases in TARGET_DRUGS.items() for alias in aliases}

SIR_VOCAB = {
    "susceptible",
    "s",
    "intermediate",
    "i",
    "resistant",
    "r",
    "non-susceptible",
    "nonsusceptible",
}
R_VOCAB = {"resistant", "r"}
CONC_UNITS = {
    "mg/l",
    "µg/ml",
    "ug/ml",
    "mcg/ml",
    "mg/ml",
    "g/l",
    "µg/l",
    "ug/l",
}

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "logs" / "bvbrc"
STATE_PATH = WORK / "state.json"
RAW_PATH = ROOT / "data" / "processed" / "bvbrc_ast_raw.csv"
STATS_PATH = ROOT / "data" / "processed" / "bvbrc_ast_stats.csv"
MANIFEST_PATH = ROOT / "data" / "raw" / "sha256sums.txt"

_LAST_REQUEST = [0.0]


def log(msg: str) -> None:
    print("[%s] %s" % (time.strftime("%H:%M:%S"), msg), flush=True)


def _throttle() -> None:
    wait = MIN_INTERVAL - (time.time() - _LAST_REQUEST[0])
    if wait > 0:
        time.sleep(wait)
    _LAST_REQUEST[0] = time.time()


def _url(core: str, rql: str, limit: int | None = None, offset: int = 0) -> str:
    parts = [urllib.parse.quote(rql, safe="(),*!+&")]
    if limit is not None:
        parts.append("limit(%d,%d)" % (limit, offset))
    return "%s%s/?%s" % (API, core, "&".join(parts))


def api_get(core: str, rql: str, limit: int | None = None, offset: int = 0) -> dict:
    """One GET against the BV-BRC Data API with throttling + retries."""
    url = _url(core, rql, limit, offset)
    last_err: Exception | None = None
    for attempt in range(MAX_RETRIES):
        _throttle()
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=180) as resp:
                body = resp.read()
            return json.loads(body)
        except urllib.error.HTTPError as exc:
            last_err = exc
            if exc.code not in RETRYABLE_HTTP:
                raise RuntimeError("HTTP %s for %s" % (exc.code, url)) from exc
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as exc:
            last_err = exc
        except json.JSONDecodeError as exc:
            last_err = exc
        if attempt == MAX_RETRIES - 1:
            break
        delay = min(60.0, 2.0**attempt) + random.uniform(0.0, 0.75)
        log("retry %d/%d in %.1fs (%s)" % (attempt + 1, MAX_RETRIES, delay, last_err))
        time.sleep(delay)
    raise RuntimeError("giving up on %s: %s" % (url, last_err))


def _cell(value) -> str:
    if value is None:
        return ""
    if isinstance(value, (list, tuple)):
        return ";".join(str(v) for v in value)
    return str(value)


def _load_state() -> dict:
    if STATE_PATH.exists():
        return json.loads(STATE_PATH.read_text())
    return {"taxids": {}, "parts": {}}


def _save_state(state: dict) -> None:
    STATE_PATH.parent.mkdir(parents=True, exist_ok=True)
    tmp = STATE_PATH.parent / (STATE_PATH.name + ".tmp")
    tmp.write_text(json.dumps(state, indent=1, sort_keys=True))
    tmp.replace(STATE_PATH)


def _chunked(seq: list, size: int):
    for i in range(0, len(seq), size):
        yield seq[i : i + size]


def resolve_taxids(base: int, state: dict) -> list[int]:
    """All taxids whose genomes belong to the species (lineage membership)."""
    key = str(base)
    if key in state["taxids"]:
        return state["taxids"][key]
    rql = "and(eq(taxon_lineage_ids,%d),ne(taxon_id,%d))&select(genome_id,taxon_id)" "&sort(+genome_id)" % (
        base,
        base,
    )
    extras: set[int] = set()
    offset = 0
    while True:
        resp = api_get("genome", rql, PAGE_SIZE, offset)["response"]
        docs = resp["docs"]
        if not docs:
            break
        extras.update(int(d["taxon_id"]) for d in docs if d.get("taxon_id") is not None)
        offset += len(docs)
        if offset >= resp["numFound"]:
            break
    taxids = [base] + sorted(extras)
    state["taxids"][key] = taxids
    _save_state(state)
    log(
        "taxon %d: exact-taxon genomes via lineage extras -> %d taxids "
        "(%d strain/subspecies taxids)" % (base, len(taxids), len(taxids) - 1)
    )
    return taxids


def ensure_parts(state: dict) -> list[str]:
    """Create deterministic pull targets: amr chunks per taxid block + genome meta."""
    order: list[str] = []
    for base in SPECIES:
        taxids = state["taxids"][str(base)]
        select = ",".join(AMR_FIELDS)
        for i, block in enumerate(_chunked(taxids, TAXID_CHUNK)):
            pid = "amr_%d_p%03d" % (base, i)
            rql = "and(in(taxon_id,(%s)),not(exists(computational_method)))" "&select(%s)&sort(+id)" % (
                ",".join(str(t) for t in block),
                select,
            )
            if pid in state["parts"] and state["parts"][pid]["rql"] != rql:
                raise SystemExit("pull schema changed: use a new state/parts snapshot; do not resume old parts")
            if pid not in state["parts"]:
                state["parts"][pid] = {
                    "kind": "amr",
                    "base": base,
                    "path": "logs/bvbrc/parts/%s.csv" % pid,
                    "rql": rql,
                    "offset": 0,
                    "bytes": 0,
                    "rows": 0,
                    "num_found": None,
                    "done": False,
                }
            order.append(pid)
        pid = "meta_%d" % base
        rql = "eq(taxon_lineage_ids,%d)&select(%s)&sort(+genome_id)" % (base, ",".join(GENOME_FIELDS))
        if pid not in state["parts"]:
            state["parts"][pid] = {
                "kind": "genome",
                "base": base,
                "path": "logs/bvbrc/parts/%s.csv" % pid,
                "rql": rql,
                "offset": 0,
                "bytes": 0,
                "rows": 0,
                "num_found": None,
                "done": False,
            }
        order.append(pid)
    _save_state(state)
    return order


def pull_part(st: dict, state: dict) -> None:
    core = "genome_amr" if st["kind"] == "amr" else "genome"
    fields = AMR_FIELDS if st["kind"] == "amr" else GENOME_FIELDS
    path = ROOT / st["path"]
    path.parent.mkdir(parents=True, exist_ok=True)

    if st.get("done") and path.exists() and path.stat().st_size == st.get("bytes", 0):
        log("%s already done (%d rows)" % (st["path"].split("/")[-1], st["rows"]))
        return
    # resume: reconcile the part file with the checkpointed byte offset
    if path.exists():
        size = path.stat().st_size
        checkpoint = st.get("bytes", 0)
        if size > checkpoint:
            # uncheckpointed tail (crash mid-write): shrink to the checkpoint
            with open(path, "r+b") as fh:
                fh.truncate(checkpoint)
        elif size < checkpoint:
            # file shorter than the checkpoint: truncating up would pad NUL
            # bytes into the middle of the CSV, so drop the part and re-pull
            log(
                "%s shorter than checkpoint (%d < %d); deleting part to restart"
                % (st["path"].split("/")[-1], size, checkpoint)
            )
            path.unlink()
            st.update(offset=0, bytes=0, rows=0, done=False)
    else:
        st.update(offset=0, bytes=0, rows=0)

    if not path.exists() or path.stat().st_size == 0:
        with open(path, "w", newline="") as fh:
            csv.DictWriter(fh, fieldnames=fields).writeheader()
        st["bytes"] = path.stat().st_size

    prev_sig = None
    while True:
        data = api_get(core, st["rql"], PAGE_SIZE, st["offset"])
        resp = data["response"]
        docs = resp["docs"]
        st["num_found"] = resp["numFound"]
        if not docs:
            if st["offset"] < st["num_found"]:
                log(
                    "WARNING %s: empty page at offset %d < numFound %d"
                    % (st["path"], st["offset"], st["num_found"])
                )
            st["done"] = True
            _save_state(state)
            break
        sig = json.dumps([docs[0], docs[-1]], sort_keys=True)
        if sig == prev_sig:
            raise RuntimeError(
                "pagination stuck for %s at offset %d (page repeated; server ignored offset)"
                % (st["path"], st["offset"])
            )
        prev_sig = sig
        with open(path, "a", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
            for doc in docs:
                writer.writerow({k: _cell(doc.get(k)) for k in fields})
        st["offset"] += len(docs)
        st["rows"] = max(0, st["offset"])  # rows == offsets; header excluded below
        st["bytes"] = path.stat().st_size
        _save_state(state)
        log(
            "%s offset %d/%s (+%d)"
            % (st["path"].split("/")[-1], st["offset"], st["num_found"], len(docs))
        )
        if st["offset"] >= st["num_found"]:
            st["done"] = True
            _save_state(state)
            break


def cmd_pull() -> dict:
    state = _load_state()
    for base in SPECIES:
        resolve_taxids(base, state)
    order = ensure_parts(state)
    for pid in order:
        pull_part(state["parts"][pid], state)
    total = sum(st["rows"] for st in state["parts"].values())
    log("pull complete: %d data rows across %d parts" % (total, len(order)))
    return state


def norm_drug(name: str) -> str:
    return " ".join(name.strip().lower().replace("_", "/").replace("-", "/").split())


def is_mic(value: str, unit: str, method: str) -> bool:
    if not value.strip():
        return False
    u = unit.strip().lower().replace("μ", "µ")
    if u in CONC_UNITS:
        return True
    return not u and "mic" in method.strip().lower()


def _empty_acc() -> dict:
    return {
        "ast": set(),
        "mic": set(),
        "sir": set(),
        "r": set(),
        "rec": 0,
        "rec_mic": 0,
        "rec_sir": 0,
        "rec_r": 0,
        "names": set(),
    }


def cmd_build(state: dict) -> None:
    # 1. genome metadata join index
    meta: dict[str, dict] = {}
    for base in SPECIES:
        path = ROOT / state["parts"]["meta_%d" % base]["path"]
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh):
                meta[row["genome_id"]] = row
    log("genome metadata index: %d genomes" % len(meta))

    # 2. stream amr parts -> raw csv, accumulate stats for target drugs
    amr_parts = [p for p in sorted(state["parts"]) if state["parts"][p]["kind"] == "amr"]
    total_rows = sum(state["parts"][p]["rows"] for p in amr_parts)
    capped = total_rows > DETAIL_ROW_CAP
    write_limit = DETAIL_ROW_LIMIT_IF_CAPPED if capped else None
    if capped:
        log(
            "WARNING: %d measured rows > %d cap -> detail truncated to %d rows "
            "(stats still computed over all rows)" % (total_rows, DETAIL_ROW_CAP, write_limit)
        )

    acc: dict[tuple[str, str], dict] = {}
    name_counter: dict[str, dict] = {}
    near_miss: dict[str, set] = {}
    units: dict[str, int] = {}
    written = 0

    RAW_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(RAW_PATH, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=RAW_FIELDS)
        writer.writeheader()
        for pid in amr_parts:
            st = state["parts"][pid]
            species_label = SPECIES[st["base"]]
            path = ROOT / st["path"]
            with open(path, newline="") as fh:
                for row in csv.DictReader(fh):
                    source_status = classify_source(row)
                    m = meta.get(row["genome_id"], {})
                    drug_raw = row["antibiotic"]
                    name_key = "%s\t%s" % (species_label, drug_raw)
                    bucket = name_counter.setdefault(name_key, {"n": 0, "norm": norm_drug(drug_raw)})
                    bucket["n"] += 1
                    units[row["measurement_unit"]] = units.get(row["measurement_unit"], 0) + 1

                    mic = is_mic(
                        row["measurement_value"],
                        row["measurement_unit"],
                        row["laboratory_typing_method"],
                    )
                    sir = row["resistant_phenotype"].strip().lower()
                    is_sir = sir in SIR_VOCAB
                    is_r = sir in R_VOCAB

                    canon = DRUG_ALIASES.get(bucket["norm"])
                    if canon is not None and source_status == "confirmed_laboratory":
                        key = (species_label, canon)
                        a = acc.setdefault(key, _empty_acc())
                        gid = row["genome_id"]
                        a["ast"].add(gid)
                        a["rec"] += 1
                        a["names"].add(drug_raw)
                        if mic:
                            a["mic"].add(gid)
                            a["rec_mic"] += 1
                        if is_sir:
                            a["sir"].add(gid)
                            a["rec_sir"] += 1
                        if is_r:
                            a["r"].add(gid)
                            a["rec_r"] += 1
                    else:
                        # names that prefix-match a target but are NOT aliased to
                        # it (combo drugs, salts, spelling variants) -> review list
                        for canon2 in TARGET_DRUGS:
                            norm = bucket["norm"]
                            if (
                                norm.startswith(canon2 + "/")
                                or norm.startswith(canon2 + " ")
                                or "/" + canon2 + "/" in "/" + norm + "/"
                            ):
                                near_miss.setdefault(species_label, set()).add(
                                    "%s (near %s)" % (drug_raw, canon2)
                                )

                    if write_limit is None or written < write_limit:
                        writer.writerow(
                            {
                                "genome_id": row["genome_id"],
                                "genome_name": row["genome_name"] or m.get("genome_name", ""),
                                "species": m.get("species") or species_label,
                                "taxon_id": row["taxon_id"],
                                "drug": drug_raw,
                                "mic_value": row["measurement_value"],
                                "mic_sign": row["measurement_sign"],
                                "mic_unit": row["measurement_unit"],
                                "sir": row["resistant_phenotype"],
                                "method": row["laboratory_typing_method"],
                                "testing_standard": row["testing_standard"],
                                "country": m.get("isolation_country", ""),
                                "geographic_location": m.get("geographic_location", ""),
                                "host_name": m.get("host_name", ""),
                                "collection_year": m.get("collection_year", ""),
                                "collection_date": m.get("collection_date", ""),
                                "contigs": m.get("contigs", ""),
                                "genome_status": m.get("genome_status", ""),
                                "amr_date_inserted": row["date_inserted"],
                                "evidence": row["evidence"],
                                "computational_method": row.get("computational_method", ""),
                                "source_status": source_status,
                            }
                        )
                        written += 1

    log("raw csv: %s (%d detail rows%s)" % (RAW_PATH.name, written, ", TRUNCATED" if capped else ""))

    # 3. stats csv
    stats_rows = []
    for base, label in SPECIES.items():
        for canon in TARGET_DRUGS:
            a = acc.get((label, canon)) or _empty_acc()
            frac_g = round(len(a["r"]) / len(a["sir"]), 4) if a["sir"] else ""
            frac_r = round(a["rec_r"] / a["rec_sir"], 4) if a["rec_sir"] else ""
            stats_rows.append(
                {
                    "species": label,
                    "taxon_id": base,
                    "drug": canon,
                    "n_genomes_ast": len(a["ast"]),
                    "n_genomes_mic": len(a["mic"]),
                    "n_genomes_sir": len(a["sir"]),
                    "n_genomes_r": len(a["r"]),
                    "r_frac_genome": frac_g,
                    "n_records": a["rec"],
                    "n_records_mic": a["rec_mic"],
                    "n_records_sir": a["rec_sir"],
                    "n_records_r": a["rec_r"],
                    "r_frac_record": frac_r,
                    "matched_antibiotic_names": ";".join(sorted(a["names"])),
                }
            )
    with open(STATS_PATH, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=STATS_FIELDS)
        writer.writeheader()
        writer.writerows(stats_rows)
    log("stats csv: %s (%d rows)" % (STATS_PATH.name, len(stats_rows)))

    # 4. exploration byproducts for the record
    names_path = WORK / "antibiotic_names.tsv"
    with open(names_path, "w") as fh:
        fh.write("species\tantibiotic\tnorm\tn_measured\n")
        for key in sorted(name_counter, key=lambda k: -name_counter[k]["n"]):
            label, raw = key.split("\t", 1)
            fh.write("%s\t%s\t%s\t%d\n" % (label, raw, name_counter[key]["norm"], name_counter[key]["n"]))
    log("distinct measured antibiotic names: %s" % names_path)
    for label in SPECIES.values():
        misses = sorted(near_miss.get(label, ()))
        if misses:
            log("near-miss names for %s (reviewed, not counted): %s" % (label, "; ".join(misses[:40])))
    log("measurement_unit distribution: %s" % json.dumps(units, ensure_ascii=False, sort_keys=True))

    # 5. sha256 manifest (data/README.md rule: sha256 + line count)
    entries = []
    for path in (RAW_PATH, STATS_PATH):
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        with open(path, "rb") as fh:
            lines = sum(1 for _ in fh)
        rel = str(path.relative_to(ROOT))
        entries.append((digest, lines, rel))
    keep = []
    if MANIFEST_PATH.exists():
        keep = [
            ln
            for ln in MANIFEST_PATH.read_text().splitlines()
            if ln.strip() and not ln.startswith("#") and ln.split()[-1] not in {e[2] for e in entries}
        ]
    MANIFEST_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(MANIFEST_PATH, "w") as fh:
        fh.write("# sha256  lines  path   (scripts/03_bvbrc_pull.py build, %s)\n" % time.strftime("%Y-%m-%d"))
        for digest, lines, rel in entries:
            fh.write("%s  %d  %s\n" % (digest, lines, rel))
        for ln in keep:
            fh.write(ln + "\n")
    for digest, lines, rel in entries:
        log("manifest: %s lines=%d sha256=%s" % (rel, lines, digest))

    # 6. headline table for LOG / G1
    log("=== species x drug (genome level) ===")
    log("%-22s %-24s %8s %8s %8s %8s %7s" % ("species", "drug", "ast", "mic", "sir", "R", "R%"))
    for row in stats_rows:
        frac = ("%.1f%%" % (100 * float(row["r_frac_genome"]))) if row["r_frac_genome"] != "" else "NA"
        log(
            "%-22s %-24s %8d %8d %8d %8d %7s"
            % (
                row["species"],
                row["drug"],
                row["n_genomes_ast"],
                row["n_genomes_mic"],
                row["n_genomes_sir"],
                row["n_genomes_r"],
                frac,
            )
        )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("cmd", choices=["pull", "build", "all"], nargs="?", default="all")
    args = parser.parse_args()
    if args.cmd in ("pull", "all"):
        state = cmd_pull()
    else:
        state = _load_state()
        missing = [p for p, st in state["parts"].items() if not st.get("done")]
        if missing:
            log("ERROR: parts not pulled yet: %s (run `pull` first)" % missing)
            return 1
    if args.cmd in ("build", "all"):
        cmd_build(state)
    return 0


if __name__ == "__main__":
    sys.exit(main())
