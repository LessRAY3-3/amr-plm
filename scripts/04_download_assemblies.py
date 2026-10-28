#!/usr/bin/env python3
"""Batch-download BV-BRC genome assemblies (FASTA) for AST genomes.

Source of truth: data/processed/bvbrc_ast_raw.csv -> unique genome_id for
Escherichia coli + Klebsiella pneumoniae. Sequences come from the public
BV-BRC Data API (no auth):

  GET https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,<id>)&limit(100000)

Note: the default limit is 25 records, which TRUNCATES assemblies -- always
pass limit(100000). Each record carries sequence_md5; every contig is md5
verified before the genome is accepted. FTP (ftp.bv-brc.org) was probed first
and is unreachable from this host, so the REST core is the download path.

Outputs (resumable):
  <out-dir>/<genome_id>.fna        atomic write (tmp -> rename)
  <out-dir>/manifest.tsv           genome_id, species, n_contigs, bp, bytes,
                                   sha256, status, ts   (append, thread-safe)
  logs/download_failed.txt         failures of the current run (gitignored)
  <out-dir>/.download_done         marker written when the run finishes

Re-running skips every genome already present on disk; failed genomes are
retried on the next run.

Selection: without --labels every unique AST genome_id whose species is in
TARGET_SPECIES is downloaded (22,866). --labels PATH narrows that set to the
genome_ids listed in a labels CSV while still applying the species filter --
e.g. data/processed/audit_v3/labels_genome_drug.csv holds the 13,502
development genomes actually needed downstream, so only those are fetched.
The labels file must exist, be non-empty, carry a genome_id column, and hold
no blank genome_id values (missing/empty/column-less/blank all abort before
any download); with --labels omitted the selection is unchanged.

Usage (repo root, stdlib only):
  python3 scripts/04_download_assemblies.py [--workers 8] [--limit N] [--labels PATH]
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import hashlib
import json
import random
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

API = "https://www.bv-brc.org/api/genome_sequence/"
USER_AGENT = (
    "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 "
    "(KHTML, like Gecko) Chrome/126.0 Safari/537.36"
)
HEADERS = {"Accept": "application/json", "User-Agent": USER_AGENT}

TARGET_SPECIES = {"Escherichia coli", "Klebsiella pneumoniae"}
MAX_ATTEMPTS = 4
RETRYABLE_HTTP = {429, 500, 502, 503, 504}
RETRYABLE_EXC = (urllib.error.URLError, TimeoutError, ConnectionError, OSError, json.JSONDecodeError)

ROOT = Path(__file__).resolve().parents[1]
AST_CSV = ROOT / "data" / "processed" / "bvbrc_ast_raw.csv"
LOGS = ROOT / "logs"
FAILED_LOG = LOGS / "download_failed.txt"
DEFAULT_OUT = Path.home() / "bvbrc_assemblies"
MANIFEST_NAME = "manifest.tsv"
MANIFEST_FIELDS = [
    "genome_id",
    "species",
    "n_contigs",
    "bp",
    "bytes",
    "sha256",
    "status",
    "ts",
]

_lock = threading.Lock()


def log(msg: str) -> None:
    print("[%s] %s" % (time.strftime("%H:%M:%S"), msg), flush=True)


def load_label_genome_ids(path) -> set[str]:
    """genome_id column of a labels CSV; fail closed on any defect.

    Backs --labels: the file must exist, be non-empty, carry a genome_id
    column, and hold no blank genome_id values (a header-only file counts
    as empty). Anything else raises ValueError before any download starts.
    """
    p = Path(path).expanduser()
    if not p.is_file():
        raise ValueError("--labels file not found: %s" % p)
    if p.stat().st_size == 0:
        raise ValueError("--labels file is empty: %s" % p)
    with open(p, newline="") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames is None or "genome_id" not in reader.fieldnames:
            raise ValueError("--labels file lacks a genome_id column: %s" % p)
        ids: set[str] = set()
        for line_no, row in enumerate(reader, start=2):
            gid = (row.get("genome_id") or "").strip()
            if not gid:
                raise ValueError("--labels file has a blank genome_id at line %d: %s"
                                 % (line_no, p))
            ids.add(gid)
    if not ids:
        raise ValueError("--labels file has no genome_id rows: %s" % p)
    return ids


def target_genomes(labels_path=None) -> list[tuple[str, str]]:
    """Unique (genome_id, species) in AST CSV for the two target species.

    With labels_path (CLI --labels) the set is further restricted to the
    genome_ids listed in that labels CSV -- the TARGET_SPECIES filter still
    applies -- so e.g. audit_v3/labels_genome_drug.csv downloads only the
    13,502 development genomes instead of the full 22,866 target-species
    set. None (the default) keeps the original full selection. The labels
    file is validated by load_label_genome_ids before the AST scan.
    """
    keep = load_label_genome_ids(labels_path) if labels_path is not None else None
    seen: dict[str, str] = {}
    with open(AST_CSV, newline="") as fh:
        for row in csv.DictReader(fh):
            sp = row["species"]
            if sp not in TARGET_SPECIES or row["genome_id"] in seen:
                continue
            if keep is not None and row["genome_id"] not in keep:
                continue
            seen[row["genome_id"]] = sp
    return sorted(seen.items())


def fetch_json(url: str) -> list:
    last_err: Exception | None = None
    for attempt in range(MAX_ATTEMPTS):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=180) as resp:
                data = json.loads(resp.read())
            if not isinstance(data, list):
                raise ValueError("unexpected payload type %s" % type(data).__name__)
            return data
        except urllib.error.HTTPError as exc:
            last_err = exc
            if exc.code == 404:
                raise RuntimeError("HTTP 404 (genome not found)") from exc
            if exc.code not in RETRYABLE_HTTP:
                raise RuntimeError("HTTP %s" % exc.code) from exc
        except RETRYABLE_EXC as exc:
            last_err = exc
        if attempt == MAX_ATTEMPTS - 1:
            break
        time.sleep(min(30.0, 2.0**attempt) + random.uniform(0, 0.5))
    raise RuntimeError("giving up after %d attempts: %s" % (MAX_ATTEMPTS, last_err))


def download_one(genome_id: str, species: str, out_dir: Path) -> tuple[str, str, dict | None]:
    """Return (genome_id, status, manifest_row|None). status in ok/failed."""
    url = "%s?eq(genome_id,%s)&limit(100000)" % (API, urllib.parse.quote(genome_id))
    try:
        records = fetch_json(url)
        if not records:
            raise RuntimeError("empty genome_sequence response")
        fasta_parts: list[str] = []
        total_bp = 0
        seen_ids: set[str] = set()
        for rec in records:
            seq = rec.get("sequence")
            if not seq:
                raise RuntimeError("record %s has no sequence" % rec.get("sequence_id"))
            sid = rec.get("sequence_id") or ""
            if sid in seen_ids:
                continue
            seen_ids.add(sid)
            if rec.get("sequence_md5") and hashlib.md5(seq.encode()).hexdigest() != rec["sequence_md5"]:
                raise RuntimeError("md5 mismatch on %s" % sid)
            desc = rec.get("description") or ""
            fasta_parts.append(">%s %s\n%s\n" % (sid, desc, seq))
            total_bp += len(seq)
        body = "".join(fasta_parts)
        tmp = out_dir / (genome_id + ".fna.tmp")
        tmp.write_text(body)
        digest = hashlib.sha256(body.encode()).hexdigest()
        final = out_dir / (genome_id + ".fna")
        tmp.replace(final)
        row = {
            "genome_id": genome_id,
            "species": species,
            "n_contigs": len(seen_ids),
            "bp": total_bp,
            "bytes": final.stat().st_size,
            "sha256": digest,
            "status": "ok",
            "ts": time.strftime("%Y-%m-%dT%H:%M:%S"),
        }
        return genome_id, "ok", row
    except Exception as exc:  # noqa: BLE001 - one genome must not kill the batch
        return genome_id, "failed", {"error": str(exc)}


def valid_existing(path: Path) -> bool:
    try:
        if path.stat().st_size < 100:
            return False
        with open(path) as fh:
            return fh.read(1) == ">"
    except OSError:
        return False


def load_manifest(manifest_path: Path) -> dict[str, dict]:
    """genome_id -> latest manifest row (the manifest is an append-only log)."""
    rows: dict[str, dict] = {}
    if not manifest_path.exists():
        return rows
    with open(manifest_path, newline="") as fh:
        for row in csv.DictReader(fh):
            gid = (row.get("genome_id") or "").strip()
            if gid:
                rows[gid] = row
    return rows


def verify_existing(path: Path, row: dict | None) -> tuple[bool, str]:
    """Resume check for a file already on disk; returns (keep, reason).

    sha256 is recomputed and compared with the manifest row when the row
    records one; a row without sha256 falls back to its md5 (older manifests)
    or the recorded byte size, then to the cheap FASTA structure check.
    Any mismatch means the file is re-downloaded, never trusted.
    """
    if not path.exists():
        return False, "absent"
    if not valid_existing(path):
        return False, "invalid FASTA"
    try:
        size = path.stat().st_size
        body = path.read_bytes()
    except OSError as exc:
        return False, "unreadable: %s" % exc
    if not row:
        return True, "no manifest row (structural check only)"
    sha = (row.get("sha256") or "").strip()
    if sha:
        if hashlib.sha256(body).hexdigest() != sha:
            return False, "sha256 mismatch vs manifest"
        return True, "sha256 ok"
    md5 = (row.get("md5") or "").strip()
    if md5:
        if hashlib.md5(body).hexdigest() != md5:
            return False, "md5 mismatch vs manifest"
        return True, "md5 ok"
    nbytes = (row.get("bytes") or "").strip()
    if nbytes.isdigit() and int(nbytes) != size:
        return False, "size mismatch vs manifest (%s != %d)" % (nbytes, size)
    return True, "size ok (manifest has no digest)"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--limit", type=int, default=0, help="only first N genomes (smoke test)")
    parser.add_argument("--ids", default="", help="comma-separated genome ids (smoke test)")
    parser.add_argument("--out-dir", default=str(DEFAULT_OUT))
    parser.add_argument(
        "--labels", default=None,
        help="labels CSV (genome_id column); keep only its genome_ids, still "
             "species-filtered, e.g. data/processed/audit_v3/labels_genome_drug.csv",
    )
    args = parser.parse_args()

    out_dir = Path(args.out_dir).expanduser()
    out_dir.mkdir(parents=True, exist_ok=True)
    LOGS.mkdir(parents=True, exist_ok=True)

    if args.ids:
        wanted = [g.strip() for g in args.ids.split(",") if g.strip()]
        species_map = dict(target_genomes())
        todo = [(g, species_map.get(g, "unknown")) for g in wanted]
    else:
        todo = target_genomes(args.labels)
        if args.limit:
            todo = todo[: args.limit]
    log("target genomes: %d (workers=%d, out=%s)" % (len(todo), args.workers, out_dir))

    # resume: keep a genome only when its file verifies against the manifest
    manifest_path = out_dir / MANIFEST_NAME
    manifest_rows = load_manifest(manifest_path)
    pending: list[tuple[str, str]] = []
    skipped = 0
    for gid, sp in todo:
        ok, why = verify_existing(out_dir / (gid + ".fna"), manifest_rows.get(gid))
        if ok:
            skipped += 1
        else:
            if why != "absent":
                log("re-download %s: %s" % (gid, why))
            pending.append((gid, sp))
    log("resume: %d verified on disk, %d to download" % (skipped, len(pending)))
    if not pending:
        (out_dir / ".download_done").write_text(time.strftime("%Y-%m-%dT%H:%M:%S"))
        return 0

    # work in progress: drop any stale done-marker so a failed run cannot
    # leave .download_done behind
    (out_dir / ".download_done").unlink(missing_ok=True)
    manifest_lock = threading.Lock()
    if not manifest_path.exists():
        with open(manifest_path, "w", newline="") as fh:
            csv.DictWriter(fh, fieldnames=MANIFEST_FIELDS).writeheader()

    n_ok = n_failed = 0
    failed_ids: list[tuple[str, str, str]] = []
    start = time.time()

    def worker(gid: str, sp: str) -> None:
        nonlocal n_ok, n_failed
        gid, status, row = download_one(gid, sp, out_dir)
        with manifest_lock:
            if status == "ok":
                n_ok += 1
                with open(manifest_path, "a", newline="") as fh:
                    csv.DictWriter(fh, fieldnames=MANIFEST_FIELDS).writerow(row)
                if n_ok % 100 == 0:
                    rate = n_ok / max(1e-9, time.time() - start)
                    eta_min = (len(pending) - n_ok - n_failed) / rate / 60 if rate > 0 else -1
                    log(
                        "progress: %d ok / %d failed of %d pending (%.2f genomes/s, ETA %.0f min)"
                        % (n_ok, n_failed, len(pending), rate, eta_min)
                    )
            else:
                n_failed += 1
                err = row.get("error", "unknown") if row else "unknown"
                failed_ids.append((gid, sp, err))
                log("FAIL %s: %s" % (gid, err))

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(worker, g, s) for g, s in pending]
        for fut in concurrent.futures.as_completed(futures):
            fut.result()

    if failed_ids:
        with open(FAILED_LOG, "a") as fh:
            for gid, sp, err in failed_ids:
                fh.write("%s\t%s\t%s\t%s\n" % (time.strftime("%Y-%m-%dT%H:%M:%S"), gid, sp, err))

    if failed_ids:
        log("NOT writing .download_done (%d failures this run)" % len(failed_ids))
    else:
        (out_dir / ".download_done").write_text(time.strftime("%Y-%m-%dT%H:%M:%S"))
    log(
        "DONE: ok=%d failed=%d skipped=%d elapsed=%.1f min -> %s"
        % (n_ok, n_failed, skipped, (time.time() - start) / 60, out_dir)
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
