#!/usr/bin/env python3
"""Complete verified history panel and Liverpool screening after the active recovery."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path
import subprocess
import sys
import time

from external_sequence_fingerprints import one
from external_overlap_screen import sha


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--mash", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    args = ap.parse_args()
    root = args.root
    out = root / "full_history_22866_20261109"
    out.mkdir(exist_ok=False)
    def state(phase, **values):
        body = dict(phase=phase, timestamp_unix=time.time(), independent_validation_passed=False, **values)
        temp = out / "state.tmp"
        temp.write_text(json.dumps(body, indent=2) + "\n")
        temp.replace(out / "state.json")
        print(json.dumps(body), flush=True)
    try:
        state("WAITING_FOR_VERIFIED_RECOVERY")
        completion = root / "historical_completion_20261109/summary.json"
        deadline = time.monotonic() + 8 * 3600
        while not completion.exists():
            if time.monotonic() > deadline:
                raise TimeoutError("historical recovery did not finish within eight hours")
            time.sleep(10)
        recovered = json.loads(completion.read_text())
        if (recovered["n_restored_identical"] != 9311 or not recovered["all_historical_bytes_restored"]
                or len(recovered["rows"]) != 9311):
            raise ValueError("full original-SHA history has not been restored")
        old_path = root / "historical_fingerprints.csv"
        with old_path.open() as f:
            old = list(csv.DictReader(f))
        manifest = args.manifest
        with manifest.open() as f:
            # This historical file has a .tsv name but was written as comma-delimited CSV.
            historical = list(csv.DictReader(f))
        by_id = {r["genome_id"]: r for r in historical}
        if len(old) != 13555 or len(by_id) != 22866 or any(r["status"] != "ok" for r in by_id.values()):
            raise ValueError("history identity counts differ")
        versions = {}
        for r in historical:
            if r["status"] == "ok":
                versions.setdefault(r["genome_id"], set()).add(r["sha256"])
        conflicts = {g: sorted(v) for g, v in versions.items() if len(v) > 1}
        (out / "manifest_version_scope.json").write_text(json.dumps(dict(
            manifest_rows=len(historical), unique_genome_ids=len(by_id),
            selection="last successful record per genome, matching prior recovery contract",
            multiple_successful_sha256=conflicts,
            all_historical_content_versions_covered=not conflicts,
            caution="Unrecovered earlier SHA versions remain a separate provenance gap"), indent=2) + "\n")
        new = [dict(genome_id=r["genome_id"], path=str(completion.parent / "sequences" / (r["genome_id"] + ".fna")),
                    file_sha256=r["sha256"]) for r in recovered["rows"]]
        combined = old + new
        ids = [r["genome_id"] for r in combined]
        if len(set(ids)) != 22866 or set(ids) != set(by_id):
            raise ValueError("history ID union differs from original manifest")
        for r in combined:
            if r["file_sha256"] != by_id[r["genome_id"]]["sha256"]:
                raise ValueError("fingerprint/recovery SHA differs from historical manifest")
        inputs = [completion, old_path, manifest, Path(__file__),
                  root / "external_sequence_fingerprints.py", root / "external_overlap_screen.py", args.mash]
        (out / "input_contract.json").write_text(json.dumps(
            {str(p): sha(p) for p in inputs}, indent=2) + "\n")
        state("VERIFYING_AND_FINGERPRINTING_ALL_22866")
        fingerprint_path = out / "historical_fingerprints.csv"
        previous = {r["genome_id"]: r["canonical_sha256"] for r in old}
        duplicate_groups = {}
        with fingerprint_path.open("w") as f, ProcessPoolExecutor(max_workers=4) as pool:
            writer = csv.DictWriter(f, fieldnames=["genome_id", "path", "file_sha256", "canonical_sha256", "n_contigs", "bp"])
            writer.writeheader()
            for n, row in enumerate(pool.map(one, [(r["path"], r["file_sha256"]) for r in combined], chunksize=8), 1):
                if row["genome_id"] in previous and row["canonical_sha256"] != previous[row["genome_id"]]:
                    raise ValueError("existing canonical fingerprint changed")
                writer.writerow(row)
                duplicate_groups.setdefault(row["canonical_sha256"], []).append(row["genome_id"])
                if n % 1000 == 0:
                    f.flush()
                    print("VERIFIED_FINGERPRINT", n, flush=True)
        (out / "exact_duplicate_groups.json").write_text(json.dumps(
            {k: v for k, v in duplicate_groups.items() if len(v) > 1}, indent=2) + "\n")
        paths = out / "historical_inputs.list"
        paths.write_text("".join(r["path"] + "\n" for r in combined))
        state("SKETCHING_FULL_HISTORY")
        prefix = out / "historical_22866"
        cmd = [str(args.mash), "sketch", "-l", str(paths), "-k", "21", "-s", "1000", "-p", "4", "-o", str(prefix)]
        with (out / "sketch.log").open("w") as f:
            subprocess.run(cmd, check=True, stdout=f, stderr=subprocess.STDOUT)
        state("SCREENING_LIVERPOOL_AGAINST_FULL_HISTORY")
        screen = out / "overlap_screen"
        cmd2 = [sys.executable, str(root / "external_overlap_screen.py"), "--calling", str(root / "liverpool_calling"),
                "--historical", str(fingerprint_path), "--sketch", str(prefix.with_suffix(".msh")),
                "--mash", str(args.mash), "--out", str(screen), "--expected-historical", "22866"]
        with (out / "screen.log").open("w") as f:
            subprocess.run(cmd2, check=True, stdout=f, stderr=subprocess.STDOUT)
        summary = json.loads((screen / "summary.json").read_text())
        state("COMPLETE", n_historical=22866, n_pairs=summary["n_pairs"],
              unresolved_earlier_content_versions=conflicts,
              all_historical_content_versions_covered=not conflicts,
              fingerprint_sha256=sha(fingerprint_path), sketch_sha256=sha(prefix.with_suffix(".msh")),
              commands=[cmd, cmd2], screen=summary)
    except Exception as e:
        state("FAILED", error=f"{type(e).__name__}: {e}")
        raise


if __name__ == "__main__":
    main()
