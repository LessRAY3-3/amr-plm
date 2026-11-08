#!/usr/bin/env python3
"""Queue complete historical screening and matched-version annotation after QC.

No phenotype/model fitting or scoring. Species/patient verification remains separate.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time

from external_assembly_pilot import digest, write
from external_overlap_screen import record_pair
from external_sequence_fingerprints import fingerprint


def reconcile(assembly, quality, expected):
    samples = assembly["samples"]
    ids = [s["sample"]["source_id"] for s in samples]
    qids = [r["source_id"] for r in quality["rows"]]
    if (len(ids) != expected or len(set(ids)) != expected or len(qids) != expected
            or set(qids) != set(ids) or quality["n_inputs"] != expected):
        raise ValueError("assembly/quality cohort identity mismatch")
    if any(not re.fullmatch(r"[A-Za-z0-9_-]+", name) for name in ids):
        raise ValueError("unsafe source ID")
    q = {r["source_id"]: r for r in quality["rows"]}
    for s in samples:
        if q[s["sample"]["source_id"]]["status"] == "QUALITY_PASS":
            if s["status"] != "ASSEMBLED" or s["technical_qc"] != "PASS":
                raise ValueError("quality pass contradicts assembly receipt")
    return samples, q


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--assembly", type=Path, required=True)
    ap.add_argument("--quality", type=Path, required=True)
    ap.add_argument("--history", type=Path, required=True)
    ap.add_argument("--caller-provenance", type=Path, required=True)
    ap.add_argument("--amrfinder", type=Path, required=True)
    ap.add_argument("--mash", type=Path, required=True)
    ap.add_argument("--protocol", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--expected", type=int, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    def state(status, **kwargs):
        write(args.out / "state.json", dict(status=status, independent_validation_passed=False,
                    phenotype_predictions_computed=False, **kwargs))
    state("WAITING_FOR_ASSEMBLY_QUALITY_AND_HISTORY")
    inputs = [args.assembly / "summary.json", args.quality / "summary.json", args.history / "state.json"]
    deadline = time.monotonic() + 24 * 3600
    while not all(p.exists() for p in inputs):
        if time.monotonic() > deadline:
            raise TimeoutError("complete upstream receipts not available")
        time.sleep(30)
    assembly, quality, history = [json.loads(p.read_text()) for p in inputs]
    if history["phase"] != "COMPLETE" or history["n_historical"] != 22866:
        raise ValueError("full historical panel incomplete")
    samples, q = reconcile(assembly, quality, args.expected)
    hist = args.history / "historical_fingerprints.csv"
    sketch = args.history / "historical_22866.msh"
    if digest(hist) != history["fingerprint_sha256"] or digest(sketch) != history["sketch_sha256"]:
        raise ValueError("historical reference files changed")
    caller = json.loads(args.caller_provenance.read_text())
    db = Path(caller["database"])
    if digest(args.amrfinder) != caller["amrfinder_sha256"]:
        raise ValueError("frozen caller changed")
    if {p.name: digest(p) for p in sorted(db.iterdir()) if p.is_file()} != caller["database_files"]:
        raise ValueError("frozen caller database changed")
    env = os.environ.copy()
    env["PATH"] = str(args.amrfinder.parent) + os.pathsep + env["PATH"]
    version = subprocess.check_output([str(args.amrfinder), "--version"], env=env, text=True).strip()
    if version != "4.2.7" or caller["amrfinder_version"] != version:
        raise ValueError("caller version differs")
    inputs += [hist, sketch, args.caller_provenance, args.protocol, Path(__file__),
               Path(__file__).with_name("external_overlap_screen.py"), args.mash, args.amrfinder]
    write(args.out / "contract.json", dict(input_sha256={str(p): digest(p) for p in inputs},
                species_scope="Public E. coli identification; molecular species confirmation still pending",
                database_files=caller["database_files"], amrfinder_version=version))
    for folder in ("genomes", "amrfinder", "logs"):
        (args.out / folder).mkdir()
    qc, ledger = [], []
    for s in samples:
        name = s["sample"]["source_id"]
        if q[name]["status"] != "QUALITY_PASS":
            ledger.append(dict(source_id=name, status="SKIPPED_QUALITY", quality_status=q[name]["status"]))
            continue
        source = Path(s["assembly"])
        if digest(source) != s["assembly_sha256"]:
            raise ValueError("candidate assembly changed")
        (args.out / "genomes" / (name + ".fna")).symlink_to(source)
        qc.append(dict(genome_id=name, sample_alias=name, sha256=s["assembly_sha256"],
                       **fingerprint(source.read_bytes())))
    write(args.out / "genome_qc.json", qc)
    if not qc:
        write(args.out / "summary.json", dict(n_inputs=args.expected, n_quality_pass=0, rows=ledger,
                                             independent_validation_passed=False))
        state("COMPLETE_NO_QUALITY_PASS")
        return
    state("SCREENING_FULL_HISTORY", n_quality_pass=len(qc))
    screen = args.out / "overlap_screen"
    cmd = [sys.executable, str(Path(__file__).with_name("external_overlap_screen.py")),
           "--calling", str(args.out), "--historical", str(hist), "--sketch", str(sketch),
           "--mash", str(args.mash), "--out", str(screen), "--expected-historical", "22866",
           "--expected-external", str(len(qc))]
    with (args.out / "screen.log").open("w") as log:
        subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)
    state("SCREENING_WITHIN_COHORT", n_quality_pass=len(qc))
    names = {r["sample_alias"]: i for i, r in enumerate(qc)}
    parents = {name: name for name in names}
    def root(name):
        while parents[name] != name:
            parents[name] = parents[parents[name]]
            name = parents[name]
        return name
    seen, n_pairs = bytearray(len(names) ** 2), 0
    cmd_self = [str(args.mash), "dist", "-p", "4", str(screen / "query.msh"), str(screen / "query.msh")]
    with (args.out / "within_pairs.tsv").open("w") as output, (args.out / "within.log").open("w") as log:
        proc = subprocess.Popen(cmd_self, stdout=subprocess.PIPE, stderr=log, text=True)
        try:
            for line in proc.stdout:
                a, b, ds, ps, shared = line.rstrip().split("\t")
                a, b = Path(a).stem, Path(b).stem
                d, p = float(ds), float(ps)
                record_pair(seen, names, names, a, b, d, p)
                n_pairs += 1
                if a < b and d <= .01 and p <= 1e-5:
                    pa, pb = root(a), root(b)
                    parents[max(pa, pb)] = min(pa, pb)
                    output.write(f"{a}\t{b}\t{ds}\t{ps}\t{shared}\n")
            if proc.wait() or n_pairs != len(names) ** 2:
                raise ValueError("incomplete within-cohort comparison")
        finally:
            if proc.poll() is None:
                proc.kill()
                proc.wait()
    with (args.out / "components.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(["source_id", "component_id"])
        w.writerows((name, root(name)) for name in sorted(names))
    duplicates = {}
    for r in qc:
        duplicates.setdefault(r["canonical_sha256"], []).append(r["genome_id"])
    write(args.out / "exact_candidate_groups.json", {h: ids for h, ids in duplicates.items() if len(ids) > 1})
    state("CALLING_MATCHED_VERSION", n_quality_pass=len(qc))
    def call(row):
        name = row["sample_alias"]
        output = args.out / "amrfinder" / (name + ".tsv")
        command = [str(args.amrfinder), "-n", str(args.out / "genomes" / (name + ".fna")),
                   "-O", "Escherichia", "--threads", "1", "-d", str(db), "-o", str(output)]
        with (args.out / "logs" / (name + ".log")).open("w") as log:
            code = subprocess.run(command, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
        return dict(source_id=name, status="OK" if code == 0 and output.exists() else "CALL_FAILED",
                    returncode=code, command=command, report_sha256=digest(output) if output.exists() else None)
    with ThreadPoolExecutor(max_workers=4) as pool:
        for row in pool.map(call, qc):
            ledger.append(row)
            write(args.out / "calling_progress.json", ledger)
    if len(ledger) != args.expected or len({r["source_id"] for r in ledger}) != args.expected:
        raise ValueError("final input/output ledger mismatch")
    write(args.out / "summary.json", dict(n_inputs=args.expected, n_quality_pass=len(qc),
                 n_within_pairs=n_pairs, n_components=len({root(name) for name in names}), rows=ledger,
                 n_call_ok=sum(r["status"] == "OK" for r in ledger),
                 screening=json.loads((screen / "summary.json").read_text()),
                 independent_validation_passed=False, phenotype_predictions_computed=False,
                 species_and_patient_confirmation_pending=True))
    state("COMPLETE", n_inputs=args.expected, n_call_ok=sum(r["status"] == "OK" for r in ledger))


if __name__ == "__main__":
    main()
