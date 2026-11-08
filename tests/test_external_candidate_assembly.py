from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
from external_candidate_assembly import quality  # noqa: E402


def test_technical_qc_does_not_certify_species_or_accept_insufficient_depth(tmp_path):
    fasta = tmp_path / "test.fa"
    fasta.write_text(">fixture\n" + "ACGT" * 1_250_000 + "\n")
    fastp = tmp_path / "fastp.json"
    fastp.write_text(json.dumps({"summary": {"after_filtering": {"total_bases": 100_000_000}}}))
    good = quality(fasta, fastp)
    assert good["technical_qc"] == "PASS"
    assert good["estimated_depth"] == 20
    assert not good["species_contamination_verified"]
    fastp.write_text(json.dumps({"summary": {"after_filtering": {"total_bases": 99_999_999}}}))
    bad = quality(fasta, fastp)
    assert bad["technical_qc"] == "FAIL" and not bad["checks"]["depth"]
