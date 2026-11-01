"""Regression: time_mechanism_oov top-N display order is hash-order independent.

The §4 "R 等位 top" list used Counter.most_common, which breaks count ties by
insertion order — insertion order followed set iteration and therefore flipped
between OXA-181 and SFO-1 (both count 10) across runs with different
PYTHONHASHSEED (docs/known_issues.md, 遗留小事). top_n_counts sorts by
(-count, key) so the order is deterministic; values are untouched.

The script lives under experiments/ (not scripts/), so per the Batch F
precedent it is exercised via subprocess rather than a direct importlib load
(test_ci_hygiene rule 4 only whitelists scripts/). The subprocess runs the
pure-logic helper twice under different hash seeds and once against an
explicit expected order; no gitignored artifact is read.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("numpy")
pytest.importorskip("pandas")
pytest.importorskip("scipy")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "experiments" / "time_mechanism_oov.py"

# Counter built with both tie members inserted in opposite orders; any
# insertion-order-sensitive implementation returns them swapped.
_SNIPPET = """
import importlib.util
import sys
from collections import Counter

spec = importlib.util.spec_from_file_location("tmo", sys.argv[1])
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

order = sys.argv[2].split(",")
c = Counter()
for allele in order:
    c[allele] = {"NDM-5": 59, "OXA-181": 10, "SFO-1": 10, "NDM-4": 8,
                 "NDM-1": 2, "CMY-2": 3}[allele]
print(mod.top_n_counts(c, 10))
print(mod.top_n_counts(Counter(), 10))
"""


def _top_n(seed: str, insertion_order: list[str]) -> str:
    env = dict(os.environ, PYTHONHASHSEED=seed)
    proc = subprocess.run(
        [sys.executable, "-c", _SNIPPET, str(SCRIPT), ",".join(insertion_order)],
        capture_output=True, text=True, env=env, cwd=REPO, timeout=120, check=False,
    )
    assert proc.returncode == 0, proc.stderr
    return proc.stdout.strip()


def test_top_n_counts_tie_order_is_hash_and_insertion_independent():
    # count desc, then key asc inside ties: NDM-5(59), OXA-181(10), SFO-1(10),
    # NDM-4(8), CMY-2(3), NDM-1(2)
    expected_first_line = (
        "[('NDM-5', 59), ('OXA-181', 10), ('SFO-1', 10), "
        "('NDM-4', 8), ('CMY-2', 3), ('NDM-1', 2)]"
    )
    forward = ["NDM-5", "OXA-181", "SFO-1", "NDM-4", "CMY-2", "NDM-1"]
    reverse = list(reversed(forward))
    runs = [
        _top_n("0", forward),
        _top_n("0", reverse),
        _top_n("424242", forward),
        _top_n("424242", reverse),
    ]
    lines = [r.splitlines() for r in runs]
    for first, _empty in lines:
        assert first == expected_first_line
    # identical output across hash seeds AND insertion orders
    assert len({r for r in runs}) == 1


def test_top_n_counts_empty_counter():
    out = _top_n("1", ["NDM-5"])
    assert out.splitlines()[1] == "[]"
