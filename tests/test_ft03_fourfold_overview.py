"""Prevent visually plausible but scientifically wrong aggregate figures."""
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / 'experiments/ft03_fourfold_overview.py'


def check(path):
    return subprocess.run([sys.executable, str(SCRIPT), '--summary', str(path), '--check-only'],
                          capture_output=True, text=True)


def test_reviewed_snapshot_retains_unestimable_comparisons():
    path = ROOT / 'docs/ft03_interval_counts_2026-11-19.json'
    assert check(path).returncode == 0
    data = json.loads(path.read_text())
    assert data['rows'][2]['ani99']['not_evaluable'] == 3
    assert data['rows'][3]['primary_unit'] == 'cluster_id'


@pytest.mark.parametrize('mutation', ['clonal_unit', 'drop_missing', 'tost', 'task_count'])
def test_reject_misleading_scope(tmp_path, mutation):
    data = json.loads((ROOT / 'docs/ft03_interval_counts_2026-11-19.json').read_text())
    if mutation == 'clonal_unit':
        data['rows'][3]['primary_unit'] = 'genome_id'
    elif mutation == 'drop_missing':
        del data['rows'][2]['ani99']['not_evaluable']
    elif mutation == 'tost':
        data['formal_tost'] = True
    else:
        data['rows'][2]['comparable_tasks'] = 17
    path = tmp_path / 'summary.json'
    path.write_text(json.dumps(data))
    result = check(path)
    assert result.returncode != 0 and 'ValueError' in result.stderr
