#!/usr/bin/env python3
"""Run prespecified genome quality checks after complete assembly and tool self-test."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import subprocess
import time

from external_assembly_pilot import digest, write


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--assembly", type=Path, required=True)
    ap.add_argument("--setup", type=Path, required=True)
    ap.add_argument("--prefix", type=Path, required=True)
    ap.add_argument("--protocol", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--expected", type=int, required=True)
    args = ap.parse_args()
    args.out.mkdir(exist_ok=False)
    assembly, setup = args.assembly / "summary.json", args.setup / "summary.json"
    write(args.out / "state.json", dict(status="WAITING_FOR_ASSEMBLIES_AND_SELFTEST",
                                       independent_validation_passed=False))
    deadline = time.monotonic() + 24 * 3600
    while not (assembly.exists() and setup.exists()):
        if time.monotonic() > deadline:
            raise TimeoutError("complete assembly and successful quality self-test not available")
        time.sleep(30)
    tool = json.loads(setup.read_text())
    if tool["selftest_exit_code"] != 0:
        raise ValueError("quality software self-test failed")
    db = Path(tool["database"])
    if digest(db) != tool["database_sha256"]:
        raise ValueError("quality reference database changed")
    samples = json.loads(assembly.read_text())["samples"]
    ids = [s["sample"]["source_id"] for s in samples]
    if len(ids) != args.expected or len(set(ids)) != len(ids):
        raise ValueError("assembly cohort identity/count differs")
    inputs = args.out / "inputs"
    inputs.mkdir()
    eligible, rows, hashes = set(), [], {}
    for s in samples:
        name = s["sample"]["source_id"]
        if not re.fullmatch(r"[A-Za-z0-9_-]+", name):
            raise ValueError("unsafe/noncanonical source ID")
        if s["status"] == "ASSEMBLED":
            src = Path(s["assembly"])
            if digest(src) != s["assembly_sha256"]:
                raise ValueError("assembly input SHA changed")
            (inputs / (name + ".fna")).symlink_to(src)
            hashes[name] = s["assembly_sha256"]
            eligible.add(name)
        else:
            rows.append(dict(source_id=name, status="NO_VERIFIED_ASSEMBLY"))
    if not eligible:
        raise ValueError("no verified assemblies to assess")
    env = os.environ.copy()
    env.update(PATH=str(args.prefix / "bin") + os.pathsep + env["PATH"],
               CUDA_VISIBLE_DEVICES="-1", TF_NUM_INTRAOP_THREADS="4", TF_NUM_INTEROP_THREADS="1")
    out = args.out / "checkm2"
    cmd = [str(args.prefix / "bin/checkm2"), "predict", "--threads", "4", "--lowmem",
           "--input", str(inputs), "--extension", "fna", "--output-directory", str(out),
           "--database_path", str(db)]
    write(args.out / "contract.json", dict(command=cmd, assembly_summary_sha256=digest(assembly),
                setup_summary_sha256=digest(setup), protocol_sha256=digest(args.protocol),
                script_sha256=digest(Path(__file__)), inputs_sha256=hashes))
    write(args.out / "state.json", dict(status="RUNNING_CHECKM2", n_inputs=len(eligible),
                                       independent_validation_passed=False))
    with (args.out / "checkm2.log").open("wb") as log:
        subprocess.run(cmd, check=True, cwd=args.out, env=env, stdout=log, stderr=subprocess.STDOUT)
    with (out / "quality_report.tsv").open() as f:
        records = list(csv.DictReader(f, delimiter="\t"))
    if {r["Name"] for r in records} != eligible or len(records) != len(eligible):
        raise ValueError("CheckM2 output identity/count differs")
    original = {s["sample"]["source_id"]: s for s in samples}
    for r in records:
        comp, cont = float(r["Completeness"]), float(r["Contamination"])
        if not (math.isfinite(comp) and math.isfinite(cont) and 0 <= comp <= 100 and cont >= 0):
            raise ValueError("non-finite/invalid quality estimates")
        technical = original[r["Name"]]["technical_qc"] == "PASS"
        passed = technical and comp >= 95 and cont <= 5
        rows.append(dict(source_id=r["Name"], completeness=comp, contamination=cont,
                         technical_qc_pass=technical, status="QUALITY_PASS" if passed else "QUALITY_FAIL"))
    write(args.out / "summary.json", dict(n_inputs=args.expected, n_assembled=len(eligible),
                rows=rows, quality_report_sha256=digest(out / "quality_report.tsv"),
                independent_validation_passed=False, phenotype_predictions_computed=False))
    write(args.out / "state.json", dict(status="COMPLETE", n_inputs=args.expected,
                n_quality_pass=sum(r["status"] == "QUALITY_PASS" for r in rows),
                independent_validation_passed=False))


if __name__ == "__main__":
    main()
