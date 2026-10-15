#!/usr/bin/env python3
"""BV-BRC MLST pull + genome clone groups (v4 plan 3.6-c, genome_clonal prerequisite).

Queries the public BV-BRC Data API (RQL syntax, no auth) genome core for the
``mlst`` field of every genome_id present in data/processed/amrfinder_variants.csv
(unique ids, two species: E. coli / K. pneumoniae), then writes:

  data/processed/genome_clones.csv     genome_id, mlst, clone_group
  data/processed/mlst_coverage.json    coverage headline (overall / per species /
                                       top ST / fallback accounting)

The raw ``mlst`` value looks like ``MLST.<scheme>.<ST>`` (e.g.
``MLST.ecoli_achtman_4.11``); the ``mlst`` column carries the parsed sequence
type number and ``clone_group`` is species-prefixed (``Ec_ST<st>`` /
``Kp_ST<st>``; prefix = genus initial + species-epithet initial, so the same
ST number from two species never shares a group). Genomes without a usable
MLST value fall back to the "singleton" rule: each one forms its own group
(``clone_group = SINGLE_<genome_id>``). No clustering is fabricated for them; a
mash-sketch merge is recorded as ``fallback_plan`` for a future enhancement.

Subcommands:
  fetch   query the genome core into data/raw/mlst_cache.json (resumable:
          ids already in the cache are skipped, state saved per batch)
  build   cache -> genome_clones.csv + mlst_coverage.json
  all     fetch + build

Compliance (same bar as scripts/03_bvbrc_pull.py): POST only, browser User-Agent
(required, else HTTP 403), <=4 req/s (>=0.26 s between requests), exponential
backoff with jitter on 429/5xx/timeouts, max 7 attempts per request.

Usage (from the repo root, standard library only):
  python3 scripts/18_fetch_mlst.py all
"""

from __future__ import annotations

import argparse
import csv
import json
import random
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

API = "https://www.bv-brc.org/api/"
USER_AGENT = (
    "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 "
    "(KHTML, like Gecko) Chrome/126.0 Safari/537.36"
)
HEADERS = {
    "Accept": "application/solr+json",
    "User-Agent": USER_AGENT,
    # the API expects the raw RQL text as the POST body
    "Content-Type": "application/x-www-form-urlencoded",
}

BATCH = 500  # genome_ids per in(...) query
MIN_INTERVAL = 0.26  # <= ~3.8 req/s, headroom under the 5 req/s cap
MAX_RETRIES = 7
RETRYABLE_HTTP = {429, 500, 502, 503, 504}
MLST_RE = re.compile(r"^MLST\.([A-Za-z0-9_\-]+)\.(\d+)$")

COVERAGE_TARGET = 0.70  # v4 plan 3.6-c acceptance bar for overall MLST coverage

ROOT = Path(__file__).resolve().parents[1]
VARIANTS_PATH = ROOT / "data" / "processed" / "amrfinder_variants.csv"
CACHE_PATH = ROOT / "data" / "raw" / "mlst_cache.json"
CLONES_PATH = ROOT / "data" / "processed" / "genome_clones.csv"
COVERAGE_PATH = ROOT / "data" / "processed" / "mlst_coverage.json"

_LAST_REQUEST = [0.0]


def log(msg: str) -> None:
    print("[%s] %s" % (time.strftime("%H:%M:%S"), msg), flush=True)


def _throttle() -> None:
    wait = MIN_INTERVAL - (time.time() - _LAST_REQUEST[0])
    if wait > 0:
        time.sleep(wait)
    _LAST_REQUEST[0] = time.time()


def api_post(rql: str) -> dict:
    """One throttled POST of an RQL query against the genome core, with retries."""
    url = API + "genome/"
    last_err: Exception | None = None
    for attempt in range(MAX_RETRIES):
        _throttle()
        try:
            req = urllib.request.Request(url, data=rql.encode(), headers=HEADERS, method="POST")
            with urllib.request.urlopen(req, timeout=180) as resp:
                body = resp.read()
            return json.loads(body)
        except urllib.error.HTTPError as exc:
            last_err = exc
            if exc.code not in RETRYABLE_HTTP:
                raise RuntimeError("HTTP %s for POST %s" % (exc.code, url)) from exc
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as exc:
            last_err = exc
        except json.JSONDecodeError as exc:
            last_err = exc
        if attempt == MAX_RETRIES - 1:
            break
        delay = min(60.0, 2.0**attempt) + random.uniform(0.0, 0.75)
        log("retry %d/%d in %.1fs (%s)" % (attempt + 1, MAX_RETRIES, delay, last_err))
        time.sleep(delay)
    raise RuntimeError("giving up on POST %s: %s" % (url, last_err))


def parse_mlst(raw):
    """Parse a raw mlst value -> (scheme, st); anything unusable -> (None, None).

    Tolerated shapes beyond the canonical ``MLST.<scheme>.<ST>``:
      * comma-joined multi-scheme string (first scheme wins, deterministic)
      * bare ST number ("258") or "ST-258" / "ST-258"-style labels
    A scheme with a placeholder ST ("MLST.klebsiella.-") is not usable.
    """
    if isinstance(raw, (list, tuple)):
        raw = raw[0] if raw else None
    if not raw:
        return None, None
    raw = str(raw).strip()
    if "," in raw:  # multi-scheme flat value -> first scheme
        raw = raw.split(",", 1)[0].strip()
    m = MLST_RE.match(raw)
    if m:
        return m.group(1), m.group(2)
    m = re.match(r"^(?:ST[-_]?)?(\d+)$", raw, re.IGNORECASE)
    if m:
        return None, m.group(1)
    return None, None


def _gid_key(gid: str):
    try:
        return tuple(int(p) for p in gid.split("."))
    except ValueError:
        return (0, gid)


def species_prefix(species: str) -> str:
    """Binomial name -> two-letter prefix: 'Escherichia coli' -> 'Ec', 'Klebsiella
    pneumoniae' -> 'Kp'. Guards against cross-species ST homonyms in clone_group."""
    parts = species.split()
    if len(parts) >= 2 and parts[0] and parts[1]:
        return parts[0][0].upper() + parts[1][0].lower()
    letters = re.sub(r"[^A-Za-z]", "", species)
    return letters[:2].capitalize() if letters else "X"


def load_genome_species(path: Path) -> dict[str, str]:
    """genome_id -> species (first seen) from the AMRFinder variants table."""
    out: dict[str, str] = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            gid = (row.get("genome_id") or "").strip()
            if gid and gid not in out:
                out[gid] = (row.get("species") or "").strip()
    return out


def load_cache(path: Path) -> dict:
    if path.exists():
        return json.loads(path.read_text())
    return {}


def save_cache(path: Path, cache: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / (path.name + ".tmp")
    tmp.write_text(json.dumps(cache, indent=1, sort_keys=True))
    tmp.replace(path)


def fetch_mlst(genome_ids: list[str], cache_path: Path, api_fn=None) -> dict:
    """Query mlst for ids absent from the cache; returns the updated cache.

    Cache entry per genome_id: {"status": "ok"|"not_found", "mlst": raw,
    "scheme": ..., "st": ...}. "not_found" = no genome doc returned for the id
    (terminal, so resumes never re-query it).
    """
    if api_fn is None:
        api_fn = api_post
    cache = load_cache(cache_path)
    pending = [g for g in genome_ids if g not in cache]
    if not pending:
        log("cache already complete: %d/%d genomes" % (len(cache), len(genome_ids)))
        return cache
    log("fetching mlst for %d genomes (%d cached) in batches of %d" % (len(pending), len(cache), BATCH))
    n_batches = (len(pending) + BATCH - 1) // BATCH
    for bi, i in enumerate(range(0, len(pending), BATCH)):
        chunk = pending[i : i + BATCH]
        rql = "in(genome_id,(%s))&select(genome_id,mlst)&limit(%d)" % (
            ",".join(chunk),
            len(chunk),
        )
        data = api_fn(rql)
        docs = {str(d.get("genome_id")): d for d in data.get("response", {}).get("docs", [])}
        n_empty = 0
        for gid in chunk:
            doc = docs.get(gid)
            if doc is None:
                cache[gid] = {"status": "not_found", "mlst": "", "scheme": None, "st": None}
                continue
            raw = doc.get("mlst")
            raw = "" if raw is None else str(raw)
            scheme, st = parse_mlst(raw)
            if st is None:
                n_empty += 1
            cache[gid] = {"status": "ok", "mlst": raw, "scheme": scheme, "st": st}
        save_cache(cache_path, cache)
        log("batch %d/%d: %d docs, %d without usable mlst (cache %d)"
            % (bi + 1, n_batches, len(docs), n_empty, len(cache)))
    return cache


def build_outputs(genome_species: dict[str, str], cache: dict):
    """Pure cache -> (rows, coverage) transform. Testable without the network."""
    rows = []
    per_species: dict[str, dict] = {}
    st_counts: dict[str, int] = {}
    n_with = n_empty = n_unparsed = n_not_found = n_not_queried = 0
    for gid in sorted(genome_species, key=_gid_key):
        species = genome_species[gid]
        rec = cache.get(gid)
        st = rec.get("st") if rec else None
        if st:
            clone_group = "%s_ST%s" % (species_prefix(species), st)
            n_with += 1
            st_counts[st] = st_counts.get(st, 0) + 1
        else:
            clone_group = "SINGLE_" + gid
            if rec is None:
                n_not_queried += 1
            elif rec.get("status") == "not_found":
                n_not_found += 1
            else:
                n_empty += 1
                if rec.get("mlst"):
                    n_unparsed += 1
        rows.append({"genome_id": gid, "mlst": st or "", "clone_group": clone_group})
        sp = per_species.setdefault(species, {"n": 0, "n_with_mlst": 0})
        sp["n"] += 1
        if st:
            sp["n_with_mlst"] += 1

    total = len(rows)
    n_singleton = n_empty + n_not_found + n_not_queried
    top_st = [
        {"st": st, "n": n, "frac": round(n / total, 4) if total else 0.0}
        for st, n in sorted(st_counts.items(), key=lambda kv: (-kv[1], kv[0]))[:10]
    ]
    coverage = {
        "generated": time.strftime("%Y-%m-%d"),
        "source": "BV-BRC Data API genome core, field 'mlst' (scripts/18_fetch_mlst.py)",
        "target_genomes": total,
        "n_with_mlst": n_with,
        "n_empty_mlst": n_empty,
        "n_not_found": n_not_found,
        "n_unparsed_mlst": n_unparsed,
        "n_singleton_fallback": n_singleton,
        "coverage_overall": round(n_with / total, 4) if total else 0.0,
        "coverage_target": COVERAGE_TARGET,
        "coverage_pass": bool(total) and (n_with / total) >= COVERAGE_TARGET,
        "clone_group_format": "<species_prefix>_ST<st> (Ec/Kp; cross-species ST homonyms "
                              "kept distinct), singleton fallback SINGLE_<genome_id>",
        "per_species": {
            sp: {
                "n": s["n"],
                "n_with_mlst": s["n_with_mlst"],
                "coverage": round(s["n_with_mlst"] / s["n"], 4) if s["n"] else 0.0,
            }
            for sp, s in sorted(per_species.items())
        },
        "top_st": top_st,
        "fallback": {
            "rule": "singleton",
            "count": n_singleton,
            "n_empty_mlst": n_empty,
            "n_not_found": n_not_found,
            "clone_group_prefix": "SINGLE_",
            "description": (
                "genomes without a usable MLST sequence type each form their own "
                "clone group (clone_group = SINGLE_<genome_id>); no clustering is "
                "fabricated for them"
            ),
            "fallback_plan": (
                "future enhancement: mash/sourmash MinHash sketch clustering to "
                "merge singletons with their nearest MLST-typed genomes"
            ),
        },
    }
    return rows, coverage


def write_outputs(rows: list[dict], coverage: dict, csv_path: Path, json_path: Path) -> None:
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    with open(csv_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["genome_id", "mlst", "clone_group"])
        writer.writeheader()
        writer.writerows(rows)
    json_path.parent.mkdir(parents=True, exist_ok=True)
    json_path.write_text(json.dumps(coverage, indent=1, sort_keys=False) + "\n")


def cmd_fetch() -> dict:
    genome_species = load_genome_species(VARIANTS_PATH)
    ids = sorted(genome_species, key=_gid_key)
    return fetch_mlst(ids, CACHE_PATH)


def cmd_build(cache: dict | None = None) -> None:
    genome_species = load_genome_species(VARIANTS_PATH)
    if cache is None:
        cache = load_cache(CACHE_PATH)
    n_cached = len([g for g in genome_species if g in cache])
    if n_cached < len(genome_species):
        log("WARNING: %d/%d genomes missing from cache (run `fetch` first)"
            % (len(genome_species) - n_cached, len(genome_species)))
    rows, coverage = build_outputs(genome_species, cache)
    write_outputs(rows, coverage, CLONES_PATH, COVERAGE_PATH)
    log("wrote %s (%d rows) and %s" % (CLONES_PATH.name, len(rows), COVERAGE_PATH.name))

    cov = coverage["coverage_overall"]
    log("=== MLST coverage headline ===")
    log("overall: %d/%d = %.1f%% (target >%.0f%% -> %s)"
        % (coverage["n_with_mlst"], coverage["target_genomes"], 100 * cov,
           100 * COVERAGE_TARGET, "PASS" if coverage["coverage_pass"] else "FAIL"))
    for sp, s in coverage["per_species"].items():
        log("  %-24s %6d/%6d = %.1f%%"
            % (sp, s["n_with_mlst"], s["n"], 100 * s["coverage"]))
    log("top-10 ST (share of all genomes):")
    for r in coverage["top_st"]:
        log("  ST%-6s %6d  (%.1f%%)" % (r["st"], r["n"], 100 * r["frac"]))
    fb = coverage["fallback"]
    log("singleton fallback: %d genomes (empty mlst %d, not found %d)"
        % (fb["count"], fb["n_empty_mlst"], fb["n_not_found"]))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("cmd", choices=["fetch", "build", "all"], nargs="?", default="all")
    args = parser.parse_args()
    cache = None
    if args.cmd in ("fetch", "all"):
        cache = cmd_fetch()
    if args.cmd in ("build", "all"):
        cmd_build(cache)
    return 0


if __name__ == "__main__":
    sys.exit(main())
