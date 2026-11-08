"""Concurrent shards must not remove each other's temporary contract files."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

import pytest

pytest.importorskip("numpy")
pytest.importorskip("pandas")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
from exact_sequence_refit import write  # noqa: E402


def test_concurrent_contract_publication(tmp_path):
    path = tmp_path / "run_contract.json"
    payload = {"inputs": {str(i): "a" * 64 for i in range(20)}}
    with ThreadPoolExecutor(max_workers=8) as pool:
        list(pool.map(lambda _: write(path, payload), range(50)))
    assert json.loads(path.read_text()) == payload
    assert list(tmp_path.glob("*.tmp")) == []
