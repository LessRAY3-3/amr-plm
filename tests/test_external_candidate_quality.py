from pathlib import Path
import hashlib
import json
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
import external_candidate_quality as mod  # noqa: E402


@pytest.mark.parametrize("omit_output", [False, True])
def test_quality_reconciles_every_assembly_and_never_treats_missing_as_pass(tmp_path, monkeypatch,
                                                                         omit_output):
    assembly, setup, prefix = [tmp_path / s for s in ("assembly", "setup", "tools")]
    for p in (assembly, setup, prefix):
        p.mkdir()
    db = setup / "reference.dmnd"
    db.write_bytes(b"test database")
    (setup / "summary.json").write_text(json.dumps(dict(selftest_exit_code=0,
        database=str(db), database_sha256=hashlib.sha256(db.read_bytes()).hexdigest())))
    samples = []
    for name in ("sample-A", "sample-B"):
        fa = assembly / (name + ".fna")
        fa.write_text(">test\nACGT\n")
        samples.append(dict(sample=dict(source_id=name), status="ASSEMBLED", assembly=str(fa),
                            assembly_sha256=hashlib.sha256(fa.read_bytes()).hexdigest(),
                            technical_qc="PASS"))
    (assembly / "summary.json").write_text(json.dumps(dict(samples=samples)))
    protocol = tmp_path / "protocol.md"
    protocol.write_text("fixed completeness >=95 and contamination <=5\n")
    out = tmp_path / "out"
    monkeypatch.setattr(sys, "argv", ["quality", "--assembly", str(assembly), "--setup", str(setup),
        "--prefix", str(prefix), "--protocol", str(protocol), "--out", str(out), "--expected", "2"])

    def fake_checkm2(cmd, **kwargs):
        result = Path(cmd[cmd.index("--output-directory") + 1])
        result.mkdir()
        text = "Name\tCompleteness\tContamination\nsample-A\t99\t1\n"
        if not omit_output:
            text += "sample-B\t99\t9\n"
        (result / "quality_report.tsv").write_text(text)
    monkeypatch.setattr(mod.subprocess, "run", fake_checkm2)
    if omit_output:
        with pytest.raises(ValueError, match="identity/count"):
            mod.main()
        assert not (out / "summary.json").exists()
    else:
        mod.main()
        summary = json.loads((out / "summary.json").read_text())
        assert {r["source_id"]: r["status"] for r in summary["rows"]} == {
            "sample-A": "QUALITY_PASS", "sample-B": "QUALITY_FAIL"}
        assert not summary["independent_validation_passed"]
