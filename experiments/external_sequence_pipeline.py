#!/usr/bin/env python3
"""Finish sequence screening after the active verified public download/calling.

Bounded local worker, not a scheduled automation. All state is written under
the explicitly supplied isolated work directory. Never pushes or deploys.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tarfile
import time


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--mash", type=Path, required=True)
    args = ap.parse_args()
    root = args.root
    state = root / "pipeline_state.json"
    def status(phase, **values):
        state.write_text(json.dumps(dict(phase=phase, timestamp_unix=time.time(), **values), indent=2)+"\n")
        print(phase, values, flush=True)
    try:
        status("WAITING_FOR_PUBLIC_SEQUENCES")
        deadline = time.monotonic()+4*3600
        required = [root / "liverpool_download/complete.json", root / "liverpool_calling/complete.json"]
        while not all(p.exists() for p in required):
            if time.monotonic() > deadline:
                raise TimeoutError("public sequence stages did not complete within four hours")
            time.sleep(10)
        dl = json.loads(required[0].read_text())
        if not dl["zip_crc_passed"]:
            raise ValueError("ZIP not verified")
        status("OVERLAP_SCREENING")
        cmd = [sys.executable, str(root / "external_overlap_screen.py"),
               "--calling", str(root / "liverpool_calling"),
               "--historical", str(root / "historical_fingerprints.csv"),
               "--sketch", str(root / "historical_13555.msh"),
               "--mash", str(args.mash), "--out", str(root / "overlap_screen")]
        with (root / "overlap_screen.log").open("w") as log:
            subprocess.run(cmd, stdout=log, stderr=log, check=True, timeout=3600)
        status("PACKAGING_REPORTS")
        members = []
        for directory in [root / "liverpool_calling", root / "overlap_screen"]:
            for p in directory.rglob("*"):
                if not p.is_file() or p.suffix in (".fna", ".zip", ".msh"):
                    continue
                members.append(p)
        members.extend(required[:1])
        archive = root / "sequence_reports.tar.gz"
        if archive.exists():
            raise ValueError("refuse to overwrite report archive")
        with tarfile.open(archive, "w:gz") as t:
            for p in sorted(set(members)):
                t.add(p, arcname=str(p.relative_to(root)), recursive=False)
        sha = hashlib.sha256(archive.read_bytes()).hexdigest()
        status("COMPLETE", archive=str(archive), archive_sha256=sha,
               archive_bytes=archive.stat().st_size, independent_validation_passed=False)
    except Exception as e:
        status("FAILED", error=f"{type(e).__name__}: {e}")
        raise


if __name__ == "__main__":
    main()
