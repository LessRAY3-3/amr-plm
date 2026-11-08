#!/usr/bin/env python3
"""CRC-check complete ZIP members from verified ranges, then isolated calling.

The sparse ZIP is only a local read aid. No member is read until all its byte
ranges have receipts. Model outcomes are not inputs to this process.
"""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import time
import urllib.request
import zipfile


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--download", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--amrfinder", type=Path, required=True)
    ap.add_argument("--database", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=8, choices=range(1, 25))
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=args.resume)
    for d in ("genomes", "amrfinder", "logs"):
        (args.out / d).mkdir(exist_ok=args.resume)
    confirmed = (json.loads((args.out / "calling_results.json").read_text())
                 if args.resume else [])
    for row in confirmed:
        report = args.out / "amrfinder" / (row["sample_alias"] + ".tsv")
        if row["status"] == "OK" and sha(report) != row["report_sha256"]:
            raise ValueError("confirmed calling output changed")
    identity = json.loads((args.download / "remote_identity.json").read_text())
    with args.manifest.open() as f:
        records = list(csv.DictReader(f))
    aliases = {r["sample_alias"].casefold(): r for r in records}
    if len(aliases) != len(records):
        raise ValueError("ambiguous sample aliases")
    total = identity["bytes"]
    start = max(0, total-512*1024)
    req = urllib.request.Request(identity["url"], headers={"Range": f"bytes={start}-{total-1}",
                                                         "Accept-Encoding": "identity"})
    with urllib.request.urlopen(req, timeout=60) as r:
        if r.status != 206 or r.headers.get("ETag") != identity["etag"]:
            raise ValueError("archive identity/range changed")
        if r.headers.get("Content-Range") != f"bytes {start}-{total-1}/{total}":
            raise ValueError("footer range mismatch")
        footer = r.read()
    if len(footer) != total-start:
        raise ValueError("footer truncated")
    sparse = args.out / "sparse_read_aid.zip"
    with sparse.open("wb") as f:
        f.truncate(total)
        f.seek(start)
        f.write(footer)
    z = zipfile.ZipFile(sparse)
    all_infos = sorted(z.infolist(), key=lambda x: x.header_offset)
    ends = {i.filename: (all_infos[k+1].header_offset if k+1 < len(all_infos) else z.start_dir)
            for k, i in enumerate(all_infos)}
    infos = [i for i in all_infos if i.filename.endswith(".fna")
             and not i.filename.startswith("__MACOSX/")]
    found = {Path(i.filename).stem.casefold() for i in infos}
    if found != set(aliases) or len(infos) != len(records):
        raise ValueError("archive/input manifest reconciliation failed")
    (args.out / "zip_members.json").write_text(json.dumps([
        dict(name=i.filename, header_offset=i.header_offset, compressed_size=i.compress_size,
             file_size=i.file_size, crc=i.CRC) for i in infos], indent=2))
    version = subprocess.check_output([str(args.amrfinder), "--version"], text=True).strip()
    dbversion = subprocess.run([str(args.amrfinder), "--database_version", "-d", str(args.database)],
                              capture_output=True, text=True, check=True)
    if version != "4.2.7" or "2026-08-07.1" not in dbversion.stdout + dbversion.stderr:
        raise ValueError("caller version mismatch")
    provenance = dict(manifest_sha256=sha(args.manifest), archive_identity=identity,
                      amrfinder_version=version, database=str(args.database),
                      database_version_output=dbversion.stdout+dbversion.stderr,
                      amrfinder_sha256=sha(args.amrfinder), script_sha256=sha(Path(__file__)),
                      database_files={p.name: sha(p) for p in sorted(args.database.iterdir()) if p.is_file()})
    if args.resume:
        old = json.loads((args.out / "calling_provenance.json").read_text())
        for key in ("manifest_sha256", "archive_identity", "amrfinder_sha256", "database_files"):
            if old[key] != provenance[key]:
                raise ValueError("resume provenance drift: " + key)
        provenance["confirmed_before_resume"] = [r["genome_id"] for r in confirmed]
        provenance["workers"] = args.workers
        (args.out / "calling_provenance_resume.json").write_text(json.dumps(provenance, indent=2))
    else:
        (args.out / "calling_provenance.json").write_text(json.dumps(provenance, indent=2))
    env = os.environ.copy()
    env["PATH"] = str(args.amrfinder.parent) + os.pathsep + env.get("PATH", "")
    def call(row):
        alias = row["sample_alias"]
        report = args.out / "amrfinder" / (alias + ".tsv")
        log_path = args.out / "logs" / (alias + ".log")
        # A drained but unrecorded job is not silently assumed successful.
        # Preserve its files, then replay it and record the actual exit code.
        for p in (report, log_path):
            if p.exists():
                backup = p.with_name(p.name + ".prior_unconfirmed")
                if backup.exists():
                    raise ValueError("unconfirmed backup already exists")
                p.rename(backup)
        cmd = [str(args.amrfinder), "-n", str(args.out / "genomes" / (alias + ".fna")),
               "-O", "Escherichia", "--threads", "1", "-d", str(args.database),
               "-o", str(report)]
        with log_path.open("w") as log:
            p = subprocess.Popen(cmd, stdout=log, stderr=log, env=env, start_new_session=True)
            try:
                code = p.wait(timeout=900)
            except subprocess.TimeoutExpired:
                os.killpg(p.pid, signal.SIGKILL)
                p.wait()
                code = -9
        return dict(genome_id=row["genome_id"], sample_alias=alias, return_code=code,
                    status="OK" if code == 0 and report.exists() else "CALL_FAILED",
                    worker_script_sha256=provenance["script_sha256"],
                    report_sha256=sha(report) if report.exists() else "", command=cmd)

    copied, published, finished, pending, qc = set(), set(), confirmed, {}, []
    confirmed_ids = {r["genome_id"] for r in confirmed}
    step = 4*1024*1024
    pool = concurrent.futures.ThreadPoolExecutor(max_workers=args.workers)
    try:
        while len(published) < len(infos) or pending:
            for receipt in sorted(args.download.glob("range_*.json")):
                if receipt.name in copied:
                    continue
                data = json.loads(receipt.read_text())
                part = receipt.with_suffix(".part")
                if not part.exists() or sha(part) != data["sha256"]:
                    raise ValueError("range receipt mismatch")
                with sparse.open("r+b") as f:
                    f.seek(data["start"])
                    f.write(part.read_bytes())
                copied.add(receipt.name)
            for info in infos:
                if info.filename in published or len(pending) >= 2*args.workers:
                    continue
                first, last = info.header_offset//step, (ends[info.filename]-1)//step
                needed = {f"range_{i*step:012d}_{min((i+1)*step,total)-1:012d}.json" for i in range(first,last+1)}
                if not needed <= copied:
                    continue
                row = aliases[Path(info.filename).stem.casefold()]
                # Reopen to avoid buffered reads retaining bytes from sparse holes.
                with zipfile.ZipFile(sparse) as fresh:
                    body = fresh.read(info.filename)  # CRC checked; never extract archive paths
                if not body.startswith(b">"):
                    raise ValueError("invalid FASTA")
                alias = row["sample_alias"]
                path = args.out / "genomes" / (alias + ".fna")
                if path.exists():
                    if sha(path) != hashlib.sha256(body).hexdigest():
                        raise ValueError("published FASTA changed")
                else:
                    path.write_bytes(body)
                seq = b"".join(line.strip().upper() for line in body.splitlines() if not line.startswith(b">"))
                qc.append(dict(genome_id=row["genome_id"], sample_alias=alias, sha256=sha(path),
                               bp=len(seq), n_contigs=sum(line.startswith(b">") for line in body.splitlines()),
                               non_acgtn=sum(x not in b"ACGTN" for x in seq), zip_crc_passed=True))
                if row["genome_id"] not in confirmed_ids:
                    pending[pool.submit(call, row)] = alias
                published.add(info.filename)
            for future in list(pending):
                if future.done():
                    finished.append(future.result())
                    del pending[future]
            status = dict(n_expected=len(infos), n_crc_verified=len(published),
                          n_call_finished=len(finished), n_call_ok=sum(r["status"] == "OK" for r in finished),
                          n_call_failed=sum(r["status"] != "OK" for r in finished))
            (args.out / "progress.json").write_text(json.dumps(status, indent=2))
            (args.out / "genome_qc.json").write_text(json.dumps(qc, indent=2))
            (args.out / "calling_results.json").write_text(json.dumps(finished, indent=2))
            if len(published) == len(infos) and not pending:
                break
            time.sleep(10)
        (args.out / "complete.json").write_text(json.dumps(status, indent=2))
        print("COMPLETE", json.dumps(status), flush=True)
    finally:
        pool.shutdown(wait=True)
        z.close()


if __name__ == "__main__":
    main()
