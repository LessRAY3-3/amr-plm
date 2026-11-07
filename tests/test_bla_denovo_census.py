"""de novo bla calling census: artifact checks (subprocess style, repo convention)."""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "experiments" / "bla_denovo_census.py"
OUT_DIR = REPO / "results" / "bla_site_novelty_de_novo" / "census"

PRODUCTS = (
    "census_report.md",
    "novelty_census.csv",
    "sites_by_family.csv",
    "provenance.json",
)


def test_real_artifacts_present():
    if not OUT_DIR.exists():
        pytest.skip("results/bla_site_novelty_de_novo/census not in git; regenerate via experiments/bla_denovo_census.py")
    for name in PRODUCTS:
        assert (OUT_DIR / name).is_file(), name
        assert (OUT_DIR / f"{name}.sha256").is_file(), f"{name}.sha256"


def test_refuses_overwrite(tmp_path):
    fake_shards = tmp_path / "fake_shards"
    fake_shards.mkdir()
    header = ("genome_id\tfamily\tambler_num\tref_aa\talt_aa\tis_omega_loop\t"
              "allele_id\tcoverage\tidentity\tcontig\tcontig_start\tcontig_end\tstrand\tn_hits\n")
    (fake_shards / "shard_0.tsv").write_text(header)
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    (out_dir / "census_report.md").write_text("sentinel\n")
    res = subprocess.run(
        [sys.executable, str(SCRIPT), "--shards", str(fake_shards), "--out", str(out_dir)],
        cwd=str(REPO), capture_output=True, text=True, timeout=600,
    )
    assert res.returncode != 0
    assert "refusing to overwrite" in res.stderr
    assert (out_dir / "census_report.md").read_text() == "sentinel\n"
