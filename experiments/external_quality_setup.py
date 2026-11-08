#!/usr/bin/env python3
"""Verify the versioned public CheckM2 database and run its official self-test."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tarfile
import urllib.request

from external_assembly_pilot import digest, fetch, write


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--prefix", type=Path, required=True)
    ap.add_argument("--metadata", type=Path)
    ap.add_argument("--archive", type=Path)
    args = ap.parse_args()
    args.root.mkdir(parents=True, exist_ok=True)
    if args.metadata:
        raw = args.metadata.read_bytes()
    else:
        with urllib.request.urlopen("https://zenodo.org/api/records/14897628", timeout=120) as r:
            raw = r.read()
    (args.root / "zenodo_14897628.json").write_bytes(raw)
    meta = json.loads(raw)
    f = next(f for f in meta["files"] if f["key"] == "checkm2_database.tar.gz")
    expected = "07c10655620843b517d0df0c160d911f"
    if f["checksum"] != "md5:" + expected:
        raise ValueError("versioned database publisher checksum changed")
    info = dict(url="https://zenodo.org/records/14897628/files/checkm2_database.tar.gz?download=1",
                bytes=f["size"], md5=expected)
    archive = args.archive or args.root / "checkm2_database.tar.gz"
    receipt = fetch(info, archive)
    dest = args.root / "database"
    dest.mkdir(exist_ok=False)
    with tarfile.open(archive) as t:
        t.extractall(dest, filter="data")
    files = list(dest.rglob("*.dmnd"))
    if len(files) != 1:
        raise ValueError("expected one CheckM2 DIAMOND database")
    db = files[0]
    env = os.environ.copy()
    env.update(PATH=str(args.prefix / "bin") + os.pathsep + env["PATH"],
               CUDA_VISIBLE_DEVICES="-1", TF_NUM_INTRAOP_THREADS="4", TF_NUM_INTEROP_THREADS="1")
    tool = args.prefix / "bin/checkm2"
    diamond = args.prefix / "bin/diamond"
    versions = {p.name: subprocess.check_output([str(p), "--version"], env=env,
                                                stderr=subprocess.STDOUT, text=True).strip()
                for p in (tool, diamond)}
    runtime = json.loads(subprocess.check_output([
        str(args.prefix / "bin/python"), "-c",
        "import importlib.metadata as m,json; print(json.dumps({k:m.version(k) "
        "for k in ['scikit-learn','tensorflow']}))"], env=env, text=True))
    versions.update(runtime)
    if "1.1.0" not in versions["checkm2"] or "2.1.11" not in versions["diamond"]:
        raise ValueError("quality software versions differ from protocol")
    if runtime != {"scikit-learn": "1.6.1", "tensorflow": "2.19.1"}:
        raise ValueError("quality model dependency versions differ from protocol")
    cmd = [str(tool), "testrun", "--threads", "4", "--lowmem", "--database_path", str(db)]
    contract = dict(archive=receipt, database=str(db), database_sha256=digest(db),
                    versions=versions, command=cmd, script_sha256=digest(Path(__file__)),
                    zenodo_metadata_sha256=digest(args.root / "zenodo_14897628.json"))
    write(args.root / "contract.json", contract)
    with (args.root / "testrun.log").open("wb") as log:
        result = subprocess.run(cmd, cwd=args.root, env=env, stdout=log, stderr=subprocess.STDOUT)
    write(args.root / "summary.json", dict(**contract, selftest_exit_code=result.returncode,
                                          candidate_predictions_computed=False))
    if result.returncode:
        raise SystemExit(result.returncode)


if __name__ == "__main__":
    main()
