"""Prevent visually plausible but scientifically wrong aggregate figures."""
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    'fourfold', ROOT / 'experiments/ft03_fourfold_overview.py')
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def test_reviewed_snapshot_retains_unestimable_comparisons():
    data = MODULE.load_summary(ROOT / 'docs/ft03_interval_counts_2026-11-19.json')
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
    with pytest.raises(ValueError):
        MODULE.load_summary(path)
