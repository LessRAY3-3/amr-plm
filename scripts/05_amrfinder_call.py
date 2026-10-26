#!/usr/bin/env python3
"""Run NCBI AMRFinderPlus on downloaded assemblies -> bla / point-mutation table.

Inputs:
  ~/bvbrc_assemblies/*.fna           (from scripts/04_download_assemblies.py)
  ~/bvbrc_assemblies/manifest.tsv    genome_id -> species (falls back to AST CSV)

Per genome (nucleotide mode, organism-specific mutation models):
  amrfinder -n <fna> -O Escherichia            (Escherichia coli)
  amrfinder -n <fna> -O Klebsiella_pneumoniae  (Klebsiella pneumoniae)
  --threads 1  (one single-threaded job per worker; tblastn -subject ignores
                -num_threads anyway, so parallelism comes from many workers)

Resumable: raw per-genome reports land in <out-dir>/amrfinder/<genome_id>.tsv
(atomic tmp -> rename); genomes with a report are skipped on re-run, failures
are appended to logs/amrfinder_failed.txt and retried next run. Concurrent
`call` passes coordinate via <genome_id>.claim files (O_CREAT|O_EXCL, content
= "<pid> <created_ts>", stale after 30 min), so a second process never runs a
genome another one owns. Ownership discipline:
  - every owner writes to its own tmp (gid.tsv.tmp.<pid>.<token>), so two
    owners can never interleave bytes into one scratch file;
  - release and publish both compare the claim payload first: a process whose
    claim was stolen as stale must not delete the winner's fresh claim and
    must not os.replace() its own report over the winner's (its tmp is
    discarded instead).
Each amrfinder run gets a 15-min timeout; on expiry the whole child process
group (amrfinder + tblastn/blastn grandchildren) is SIGKILLed, the genome is
recorded as failed (no retry), and the pass continues.

Subcommands:
  call       run amrfinder on every genome without a report yet
  aggregate  parse all reports -> data/processed/amrfinder_variants.csv
             (rows kept: gene symbol starts with "bla" OR point-mutation rows)
  run        call + aggregate (writes logs/amrfinder_done.txt when pending=0)

Usage (repo root):
  python3 scripts/05_amrfinder_call.py run --workers 20 --threads 1
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import os
import shutil
import signal
import subprocess
import sys
import threading
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
AST_CSV = ROOT / "data" / "processed" / "bvbrc_ast_raw.csv"
LOGS = ROOT / "logs"
FAILED_LOG = LOGS / "amrfinder_failed.txt"
DONE_MARKER = LOGS / "amrfinder_done.txt"
VARIANTS_CSV = ROOT / "data" / "processed" / "amrfinder_variants.csv"
DEFAULT_OUT = Path.home() / "bvbrc_assemblies"

ORGANISM = {
    "Escherichia coli": "Escherichia",
    "Klebsiella pneumoniae": "Klebsiella_pneumoniae",
}

FIELDS = [
    "genome_id",
    "species",
    "contig",
    "start",
    "stop",
    "gene_symbol",
    "allele_name",
    "element_type",
    "element_subtype",
    "class",
    "subclass",
    "identity",
    "coverage",
    "point_mutation",
    "method",
]

MAX_ATTEMPTS = 2
AMRFINDER_TIMEOUT_S = 900  # 15 min; normal genome takes 15-240 s, hang -> kill + failed
CLAIM_STALE_S = 1800  # > AMRFINDER_TIMEOUT_S + margin; older claim = crashed owner
CLAIM_ATTEMPTS = 5  # bounded O_EXCL re-tries when stealing a stale claim
_lock = threading.Lock()


def log(msg: str) -> None:
    print("[%s] %s" % (time.strftime("%H:%M:%S"), msg), flush=True)


def find_amrfinder(explicit: str) -> str:
    if explicit:
        return explicit
    found = shutil.which("amrfinder")
    if found:
        return found
    cand = Path.home() / "miniforge3" / "envs" / "amr" / "bin" / "amrfinder"
    if cand.exists():
        return str(cand)
    raise SystemExit("amrfinder not found on PATH; activate the conda env or pass --amrfinder")


def species_index() -> dict[str, str]:
    """genome_id -> species from the AST CSV (fallback for missing manifest rows)."""
    out: dict[str, str] = {}
    with open(AST_CSV, newline="") as fh:
        for row in csv.DictReader(fh):
            out.setdefault(row["genome_id"], row["species"])
    return out


def manifest_species(out_dir: Path) -> dict[str, str]:
    path = out_dir / "manifest.tsv"
    out: dict[str, str] = {}
    if path.exists():
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh):
                if row.get("genome_id") and row.get("species"):
                    out[row["genome_id"]] = row["species"]
    return out


def jobs_list(out_dir: Path) -> list[tuple[str, str, Path]]:
    """(genome_id, species, fna_path) for genomes without a finished report."""
    sp_map = species_index()
    sp_map.update(manifest_species(out_dir))
    reports = out_dir / "amrfinder"
    reports.mkdir(exist_ok=True)
    todo = []
    for fna in sorted(out_dir.glob("*.fna")):
        gid = fna.stem
        if (reports / (gid + ".tsv")).exists():
            continue
        species = sp_map.get(gid, "")
        if species not in ORGANISM:
            log("WARNING: no organism mapping for %s (species=%r), skipping" % (gid, species))
            continue
        todo.append((gid, species, fna))
    return todo


def _claim_stale(owner: str, age_s: float) -> bool:
    """Stale when the recorded owner timestamp (fallback: mtime age) is too old."""
    parts = owner.split()
    if len(parts) == 2:
        try:
            age_s = time.time() - float(parts[1])
        except ValueError:
            pass
    return age_s > CLAIM_STALE_S


def _claim(claim: Path) -> str | None:
    """Cross-process claim so two concurrent `call` passes never run the same genome.

    The claim file records "<pid> <created_ts>". Acquisition is always the
    atomic os.open(O_CREAT|O_EXCL); the stale-steal path re-checks the owner
    payload it inspected before unlinking, then re-acquires via O_EXCL inside
    a bounded retry loop (never an unlink+create pair that could delete a
    competitor's fresh claim). Returns our payload on success -- keep it: the
    same string is what release/publish compare against, so a stale-steal
    winner's claim can never be deleted or overwritten by the old owner.
    """
    payload = "%d %.6f" % (os.getpid(), time.time())
    for _ in range(CLAIM_ATTEMPTS):
        try:
            fd = os.open(claim, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            try:
                owner = claim.read_text().strip()
                age = time.time() - claim.stat().st_mtime
            except OSError:
                continue  # vanished between open and stat -> retry immediately
            if not _claim_stale(owner, age):
                return None  # live owner elsewhere
            try:
                if claim.read_text().strip() != owner:
                    continue  # replaced by a fresh claim since inspection
                claim.unlink()
            except OSError:
                pass
            continue  # re-acquire atomically via O_EXCL
        else:
            with os.fdopen(fd, "w") as fh:
                fh.write(payload + "\n")
            return payload
    return None


def _owns(claim: Path, payload: str) -> bool:
    """True only while the claim file still records exactly our payload."""
    try:
        return claim.read_text().strip() == payload
    except OSError:
        return False


def _release(claim: Path, payload: str) -> None:
    """Drop the claim only when it is still ours.

    After a stale steal the claim holds the winner's payload; unconditionally
    unlinking here would delete the winner's claim and let a third process
    re-run the genome concurrently.
    """
    try:
        if claim.read_text().strip() == payload:
            claim.unlink()
    except OSError:
        pass


def _owner_tmp(reports: Path, gid: str) -> Path:
    """Scratch path unique to this owner (pid + token): no shared tmp bytes."""
    return reports / ("%s.tsv.tmp.%d.%s" % (gid, os.getpid(), os.urandom(4).hex()))


def _publish(tmp: Path, final: Path, claim: Path, payload: str) -> bool:
    """os.replace() the report only while the claim still holds our payload.

    A stale steal means another owner may already have published (or be about
    to publish) <gid>.tsv; replacing without this check would interleave TSVs
    between owners. On lost ownership the tmp is discarded and False returned.
    """
    if not _owns(claim, payload):
        tmp.unlink(missing_ok=True)
        return False
    tmp.replace(final)
    return True


def _killpg_quiet(proc: subprocess.Popen) -> None:
    """Best-effort kill of the child's whole process group (incl. stragglers)."""
    try:
        os.killpg(proc.pid, signal.SIGKILL)  # start_new_session -> pgid == pid
    except (ProcessLookupError, PermissionError, OSError):
        pass


def run_one(amrfinder: str, gid: str, species: str, fna: Path, out_dir: Path, threads: int) -> tuple[str, str]:
    reports = out_dir / "amrfinder"
    final = reports / (gid + ".tsv")
    claim = reports / (gid + ".claim")
    if final.exists():
        return gid, "ok"
    payload = _claim(claim)
    if payload is None:
        return gid, "busy"
    tmp = _owner_tmp(reports, gid)
    cmd = [
        amrfinder,
        "-n",
        str(fna),
        "-O",
        ORGANISM[species],
        "--threads",
        str(threads),
        "-o",
        str(tmp),
    ]
    last_err = ""
    try:
        for attempt in range(MAX_ATTEMPTS):
            # start_new_session: amrfinder becomes its own process-group leader so
            # a timeout can killpg() the tblastn/blastn grandchildren too -- plain
            # subprocess.run(timeout=...) kills only the direct child, and
            # grandchildren left holding the pipes can stall communicate() forever.
            proc = subprocess.Popen(
                cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                start_new_session=True,
            )
            try:
                _out, err = proc.communicate(timeout=AMRFINDER_TIMEOUT_S)
            except subprocess.TimeoutExpired:
                _killpg_quiet(proc)
                try:
                    proc.communicate(timeout=30)
                except subprocess.TimeoutExpired:
                    pass
                tmp.unlink(missing_ok=True)
                last_err = "timeout >%ds (killed process group)" % AMRFINDER_TIMEOUT_S
                return gid, "failed: %s" % last_err  # timeout: do not retry
            finally:
                _killpg_quiet(proc)  # sweep stragglers that outlived amrfinder
            if proc.returncode == 0 and tmp.exists() and tmp.stat().st_size > 0:
                # publish is ownership-checked: after a stale steal the winner's
                # claim stands and our tmp must not become the published TSV
                if _publish(tmp, final, claim, payload):
                    return gid, "ok"
                return ((gid, "ok") if final.exists() else
                        (gid, "failed: claim lost to stale steal before publish; "
                              "tmp discarded"))
            last_err = "exit=%s stderr=%s" % (proc.returncode, (err or "").strip()[-300:])
            if tmp.exists():
                tmp.unlink()
        return gid, "failed: %s" % last_err
    finally:
        _release(claim, payload)


def cmd_call(args: argparse.Namespace) -> int:
    out_dir = Path(args.out_dir).expanduser()
    amrfinder = find_amrfinder(args.amrfinder)
    todo = jobs_list(out_dir)
    done = len(list((out_dir / "amrfinder").glob("*.tsv")))
    log("amrfinder call: %d pending, %d already done (workers=%d threads=%d)" % (
        len(todo), done, args.workers, args.threads))
    if not todo:
        return 0

    LOGS.mkdir(parents=True, exist_ok=True)
    n_ok = n_failed = 0
    start = time.time()

    def worker(job: tuple[str, str, Path]) -> None:
        nonlocal n_ok, n_failed
        gid, status = run_one(amrfinder, job[0], job[1], job[2], out_dir, args.threads)
        with _lock:
            if status == "ok":
                n_ok += 1
                if n_ok % 100 == 0:
                    rate = n_ok / max(1e-9, time.time() - start)
                    eta_h = (len(todo) - n_ok - n_failed) / rate / 3600 if rate > 0 else -1
                    log("progress: %d ok / %d failed of %d pending (%.3f genomes/s, ETA %.1f h)"
                        % (n_ok, n_failed, len(todo), rate, eta_h))
            elif status == "busy":
                pass  # another concurrent `call` process owns this genome
            else:
                n_failed += 1
                log("FAIL %s: %s" % (gid, status))
                with open(FAILED_LOG, "a") as fh:
                    fh.write("%s\t%s\t%s\t%s\n" % (
                        time.strftime("%Y-%m-%dT%H:%M:%S"), gid, job[1], status))

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(worker, j) for j in todo]
        for fut in concurrent.futures.as_completed(futures):
            fut.result()

    log("call pass done: ok=%d failed=%d elapsed=%.1f min" % (
        n_ok, n_failed, (time.time() - start) / 60))
    return 0


def _split(line: str) -> list[str]:
    return line.rstrip("\n").split("\t")


def load_variant_rows(tsv_path: Path, genome_id: str, species: str) -> list[dict]:
    rows: list[dict] = []
    with open(tsv_path) as fh:
        header = _split(fh.readline())
        idx = {name: i for i, name in enumerate(header)}
        need = ["Contig id", "Start", "Stop", "Element symbol", "Element name",
                "Type", "Subtype", "Class", "Subclass", "Method",
                "% Coverage of reference", "% Identity to reference"]
        missing = [c for c in need if c not in idx]
        if missing:
            raise ValueError("report %s missing columns: %s" % (tsv_path, missing))
        for line in fh:
            if not line.strip():
                continue
            v = _split(line)
            get = lambda c: (v[idx[c]] if idx[c] < len(v) else "")  # noqa: E731
            symbol = get("Element symbol")
            method = get("Method")
            subtype = get("Subtype")
            is_bla = symbol.lower().startswith("bla")
            is_point = ("point" in subtype.lower()) or method.lower().startswith("point")
            if not (is_bla or is_point):
                continue
            rows.append({
                "genome_id": genome_id,
                "species": species,
                "contig": get("Contig id"),
                "start": get("Start"),
                "stop": get("Stop"),
                "gene_symbol": symbol,
                "allele_name": get("Element name"),
                "element_type": get("Type"),
                "element_subtype": subtype,
                "class": get("Class"),
                "subclass": get("Subclass"),
                "identity": get("% Identity to reference"),
                "coverage": get("% Coverage of reference"),
                "point_mutation": 1 if is_point else 0,
                "method": method,
            })
    return rows


def cmd_aggregate(args: argparse.Namespace) -> int:
    out_dir = Path(args.out_dir).expanduser()
    reports = sorted((out_dir / "amrfinder").glob("*.tsv"))
    sp_map = species_index()
    sp_map.update(manifest_species(out_dir))

    n_rows = n_genomes_bla = n_genomes_point = 0
    n_point_rows = 0
    bad: list[str] = []
    gene_counts: dict[str, int] = {}
    gene_genomes: dict[str, set] = {}
    per_species = {"Escherichia coli": {"called": 0, "bla": 0}, "Klebsiella pneumoniae": {"called": 0, "bla": 0}}

    VARIANTS_CSV.parent.mkdir(parents=True, exist_ok=True)
    with open(VARIANTS_CSV, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=FIELDS)
        writer.writeheader()
        for tsv in reports:
            gid = tsv.stem
            species = sp_map.get(gid, "")
            try:
                rows = load_variant_rows(tsv, gid, species)
            except Exception as exc:  # noqa: BLE001
                bad.append("%s: %s" % (gid, exc))
                continue
            if species in per_species:
                per_species[species]["called"] += 1
            has_bla = any(r["gene_symbol"].lower().startswith("bla") for r in rows)
            has_point = any(r["point_mutation"] for r in rows)
            if has_bla:
                n_genomes_bla += 1
                if species in per_species:
                    per_species[species]["bla"] += 1
            if has_point:
                n_genomes_point += 1
            for r in rows:
                writer.writerow(r)
                n_rows += 1
                if r["point_mutation"]:
                    n_point_rows += 1
                if r["gene_symbol"].lower().startswith("bla"):
                    g = r["gene_symbol"]
                    gene_counts[g] = gene_counts.get(g, 0) + 1
                    gene_genomes.setdefault(g, set()).add(gid)

    n_called = len(reports) - len(bad)
    log("=== aggregate ===")
    log("genomes called: %d (unparseable: %d)" % (n_called, len(bad)))
    for sp, d in per_species.items():
        rate = "%.1f%%" % (100.0 * d["bla"] / d["called"]) if d["called"] else "NA"
        log("  %s: called=%d genomes_with_bla=%d (%s)" % (sp, d["called"], d["bla"], rate))
    rate = "%.1f%%" % (100.0 * n_genomes_bla / n_called) if n_called else "NA"
    log("genomes_with_bla: %d / %d = %s" % (n_genomes_bla, n_called, rate))
    log("point-mutation rows: %d (genomes with >=1: %d)" % (n_point_rows, n_genomes_point))
    log("variant rows written: %d -> %s" % (n_rows, VARIANTS_CSV))
    log("top bla genes by genome count:")
    top = sorted(gene_genomes.items(), key=lambda kv: -len(kv[1]))[:25]
    for g, s in top:
        log("  %-16s genomes=%d rows=%d" % (g, len(s), gene_counts[g]))
    if bad:
        with open(LOGS / "amrfinder_unparseable.txt", "w") as fh:
            fh.write("\n".join(bad) + "\n")
        log("WARNING: %d unparseable reports -> logs/amrfinder_unparseable.txt" % len(bad))

    remaining = jobs_list(out_dir)
    if not remaining and not bad:
        DONE_MARKER.write_text(
            "genomes=%d bla_genomes=%d point_rows=%d rows=%d ts=%s\n"
            % (n_called, n_genomes_bla, n_point_rows, n_rows, time.strftime("%Y-%m-%dT%H:%M:%S"))
        )
        log("all genomes done -> %s" % DONE_MARKER)
    else:
        log("%d genomes still pending (rerun `call`)" % len(remaining))
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("cmd", choices=["call", "aggregate", "run"], nargs="?", default="run")
    parser.add_argument("--workers", type=int, default=20)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--out-dir", default=str(DEFAULT_OUT))
    parser.add_argument("--amrfinder", default="")
    args = parser.parse_args()
    if args.cmd in ("call", "run"):
        cmd_call(args)
    if args.cmd in ("aggregate", "run"):
        cmd_aggregate(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
