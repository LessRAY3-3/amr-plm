import hashlib
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
import external_candidate_read_intake as mod  # noqa: E402


def sample():
    return dict(cohort="oxford", source_id="a", sample_accession="SAMEA1", runs=[dict(
        run_accession="SRR1", files=[dict(url=f"https://ftp.sra.ebi.ac.uk/a_{i}.gz",
            bytes=3, md5=hashlib.md5(b"abc").hexdigest()) for i in (1, 2)])])


def test_intake_rejects_same_run_for_two_sample_identities():
    a, b = sample(), sample()
    b["source_id"] = "b"
    with pytest.raises(ValueError, match="reused"):
        mod.jobs_from_manifest({"samples": [a, b]}, "oxford")


def test_verified_resume_detects_changed_bytes(tmp_path, monkeypatch):
    job = mod.jobs_from_manifest({"samples": [sample()]}, "oxford")[0]
    def fetch(info, path):
        path.write_bytes(b"abc")
        return dict(path=str(path), bytes=3, md5=info["md5"], sha256=hashlib.sha256(b"abc").hexdigest())
    monkeypatch.setattr(mod.helper, "fetch", fetch)
    row = mod.acquire(job, tmp_path, 0)
    assert row["status"] == "VERIFIED"
    assert mod.acquire(job, tmp_path, 0) == row
    Path(row["file"]["path"]).write_bytes(b"bad")
    with pytest.raises(ValueError, match="changed"):
        mod.acquire(job, tmp_path, 0)
