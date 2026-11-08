"""Accession/QC boundary tests, no downloaded research artifacts required."""
from pathlib import Path
import subprocess
import sys


def test_external_intake_boundaries():
    repo = Path(__file__).resolve().parents[1]
    result = subprocess.run([sys.executable,
        str(repo / 'experiments/external_validation_ccre.py'), '--self-check'],
        cwd=repo, capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == 'SELF-CHECK OK'
