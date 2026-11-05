from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "experiments" / "ctxm_composition_decomposition.py"
OUT_DIR = REPO / "results" / "ctxm_composition_decomposition"


def test_self_check_runs():
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "--self-check"],
        capture_output=True,
        text=True,
        cwd=REPO,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "self-check OK" in proc.stdout


def test_products_consistent():
    if not OUT_DIR.exists():
        pytest.skip(
            "artifact not in git; regenerate via "
            "experiments/ctxm_composition_decomposition.py --allow-overwrite"
        )
    for name in (
        "lineage_drug_weights.csv",
        "top_buckets.csv",
        "tem_contrast.csv",
        "provenance.json",
    ):
        assert (OUT_DIR / name).exists(), name
    buckets = pd.read_csv(OUT_DIR / "lineage_drug_weights.csv")
    assert len(buckets) > 0
    sums = buckets.groupby("family")["share_of_numerator_pct"].sum()
    assert len(sums) == 3
    for family, value in sums.items():
        assert value == pytest.approx(100.0, abs=1e-6), family
    assert (buckets["n_genomes"] == buckets["n_rows"]).all()
    tops = pd.read_csv(OUT_DIR / "top_buckets.csv")
    assert len(tops) == 15
    contrast = pd.read_csv(OUT_DIR / "tem_contrast.csv")
    dev = (contrast["between_block_share"] + contrast["within_block_share"] - 1.0).abs().max()
    assert dev < 1e-9
    prov = json.loads((OUT_DIR / "provenance.json").read_text())
    assert prov["n_anchors"] == 14
    assert prov["n_anchors_pass"] == 14
    assert prov["crosscheck"]["within_tol"] is True