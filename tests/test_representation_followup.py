"""Known-answer oracle, deletion and control-mapping tests; no research artifacts."""
import os
from pathlib import Path
import subprocess
import sys

import pytest

pytest.importorskip("numpy")
pytest.importorskip("pandas")
pytest.importorskip("sklearn")

REPO = Path(__file__).resolve().parents[1]


def test_followup_self_check_is_hash_seed_independent():
    outputs = []
    for seed in ("0", "424242"):
        proc = subprocess.run(
            [sys.executable, str(REPO / "experiments/representation_followup.py"), "--self-check"],
            cwd=REPO, env={**os.environ, "PYTHONHASHSEED": seed},
            capture_output=True, text=True, timeout=60,
        )
        assert proc.returncode == 0, proc.stderr
        outputs.append(proc.stdout.strip())
    assert outputs == ["SELF-CHECK OK"] * 2
