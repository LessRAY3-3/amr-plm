"""Recovery and content-identity boundaries without research data or network."""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys

REPO = Path(__file__).resolve().parents[1]


def test_sequence_fingerprint_boundaries():
    result = subprocess.run([sys.executable,
        str(REPO / "experiments/external_sequence_fingerprints.py"), "--self-check"],
        capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "SELF-CHECK OK"


def test_manifest_tampering_and_missing_are_not_accepted(tmp_path):
    assemblies = tmp_path / "assemblies"
    assemblies.mkdir()
    original = b">contig\nACGT\n"
    (assemblies / "good.fna").write_bytes(original)
    (assemblies / "changed.fna").write_bytes(b">contig\nAAAA\n")
    with (assemblies / "manifest.tsv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=["genome_id", "sha256", "status"])
        w.writeheader()
        for g in ("good", "changed", "missing"):
            w.writerow(dict(genome_id=g, sha256=hashlib.sha256(original).hexdigest(), status="ok"))
    inputs = tmp_path / "inputs.list"
    inputs.write_text("\n".join(str(assemblies / (g+".fna")) for g in ("good", "changed", "missing")))
    out = tmp_path / "audit"
    result = subprocess.run([sys.executable, str(REPO / "experiments/external_sequence_recovery.py"),
        "verify", "--assemblies", str(assemblies), "--inputs", str(inputs), "--out", str(out)],
        capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
    report = json.loads((out / "summary.json").read_text())
    assert not report["passed"]
    assert report["n_ok"] == 1
    assert report["n_missing"] == 1
    with (out / "files.csv").open() as f:
        states = {r["genome_id"]: r["status"] for r in csv.DictReader(f)}
    assert states == {"good": "OK", "changed": "HASH_OR_STATUS_MISMATCH", "missing": "MISSING"}
    assert (assemblies / "changed.fna").read_bytes() == b">contig\nAAAA\n"
