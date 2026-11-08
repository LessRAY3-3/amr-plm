import hashlib
import json
from pathlib import Path
import sys
import subprocess

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
import external_candidate_postassembly as mod  # noqa: E402


def test_quality_identity_and_assembly_status_cannot_be_overridden():
    a = {"samples": [{"sample": {"source_id": "a"}, "status": "FAILED", "technical_qc": "FAIL"}]}
    q = {"n_inputs": 1, "rows": [{"source_id": "a", "status": "QUALITY_PASS"}]}
    with pytest.raises(ValueError, match="contradicts"):
        mod.reconcile(a, q, 1)
    q["rows"][0]["source_id"] = "b"
    with pytest.raises(ValueError, match="identity"):
        mod.reconcile(a, q, 1)


def test_duplicate_quality_rows_do_not_mask_missing_candidate():
    a = {"samples": [{"sample": {"source_id": x}} for x in ["a", "b"]]}
    q = {"n_inputs": 2, "rows": [{"source_id": "a", "status": "QUALITY_FAIL"}] * 2}
    with pytest.raises(ValueError, match="identity"):
        mod.reconcile(a, q, 2)


def test_full_pipeline_accounts_for_quality_skip_and_retains_duplicate_group(tmp_path):
    """Exercise real orchestration and CSV joins with deterministic stand-in tools."""
    def sha(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()
    def save(path, obj):
        path.write_text(json.dumps(obj))
    assembly, quality, history, database = [tmp_path / x for x in ("assembly", "quality", "history", "db")]
    for folder in (assembly, quality, history, database):
        folder.mkdir()
    samples = []
    for name in ("a", "b", "c"):
        seq = assembly / (name + ".fna")
        seq.write_text(">contig\nACGTACGT\n")
        samples.append(dict(sample={"source_id": name}, status="ASSEMBLED", technical_qc="PASS",
                            assembly=str(seq), assembly_sha256=sha(seq)))
    save(assembly / "summary.json", {"samples": samples})
    save(quality / "summary.json", {"n_inputs": 3, "rows": [
        {"source_id": name, "status": "QUALITY_FAIL" if name == "c" else "QUALITY_PASS"}
        for name in ("a", "b", "c")]})
    hist = history / "historical_fingerprints.csv"
    hist.write_text("genome_id,canonical_sha256\n" + "".join(f"h{i},different\n" for i in range(22866)))
    sketch = history / "historical_22866.msh"
    save(sketch, [f"h{i}.fna" for i in range(22866)])
    save(history / "state.json", dict(phase="COMPLETE", n_historical=22866,
              fingerprint_sha256=sha(hist), sketch_sha256=sha(sketch)))
    mash = tmp_path / "mash"
    mash.write_text(f"#!{Path(sys.executable).resolve()}\n" + '''import sys,json
from pathlib import Path
a=sys.argv[1:]
if a[0]=='--version':print('2.3')
elif a[0]=='sketch':
    paths=Path(a[a.index('-l')+1]).read_text().splitlines()
    Path(a[a.index('-o')+1]+'.msh').write_text(json.dumps(paths))
else:
    for x in json.loads(Path(a[-2]).read_text()):
        for y in json.loads(Path(a[-1]).read_text()):
            d='0' if Path(x).stem==Path(y).stem else '0.1'
            print(x,y,d,'0','10/1000',sep='\\t')
''')
    caller = tmp_path / "amrfinder"
    caller.write_text(f"#!{Path(sys.executable).resolve()}\n" + '''import sys
from pathlib import Path
a=sys.argv[1:]
if a==['--version']:print('4.2.7')
else:Path(a[a.index('-o')+1]).write_text('Gene symbol\\n')
''')
    mash.chmod(0o755)
    caller.chmod(0o755)
    provenance = tmp_path / "provenance.json"
    save(provenance, dict(database=str(database), database_files={}, amrfinder_sha256=sha(caller),
                          amrfinder_version="4.2.7"))
    protocol = tmp_path / "protocol.md"
    protocol.write_text("frozen fixture")
    out = tmp_path / "out"
    cmd = [sys.executable, str(ROOT / "experiments/external_candidate_postassembly.py"),
           "--assembly", str(assembly), "--quality", str(quality), "--history", str(history),
           "--caller-provenance", str(provenance), "--amrfinder", str(caller), "--mash", str(mash),
           "--protocol", str(protocol), "--out", str(out), "--expected", "3"]
    result = subprocess.run(cmd, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    summary = json.loads((out / "summary.json").read_text())
    assert summary["n_inputs"] == 3 and summary["n_call_ok"] == 2
    assert summary["screening"]["n_pairs"] == 45732
    assert summary["n_within_pairs"] == 4
    assert {r["source_id"]: r["status"] for r in summary["rows"]} == {
        "a": "OK", "b": "OK", "c": "SKIPPED_QUALITY"}
    assert list(json.loads((out / "exact_candidate_groups.json").read_text()).values()) == [["a", "b"]]
    assert summary["independent_validation_passed"] is False
