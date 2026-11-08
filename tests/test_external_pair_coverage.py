from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
from external_overlap_screen import record_pair  # noqa: E402


def test_duplicate_pair_cannot_compensate_for_missing_pair():
    seen = bytearray(4)
    refs, queries = {"r1": 0, "r2": 1}, {"q1": 0, "q2": 1}
    record_pair(seen, refs, queries, "r1", "q1", .01, 1e-8)
    with pytest.raises(ValueError, match="duplicate"):
        record_pair(seen, refs, queries, "r1", "q1", .01, 1e-8)
    assert sum(seen) == 1
    for ref, query in [("r2", "q1"), ("r1", "q2"), ("r2", "q2")]:
        record_pair(seen, refs, queries, ref, query, .2, .1)
    assert sum(seen) == 4


@pytest.mark.parametrize("ref,query,distance,pvalue", [
    ("unknown", "q", 0., 0.), ("r", "unknown", 0., 0.),
    ("r", "q", float("nan"), 0.), ("r", "q", .1, float("inf")),
    ("r", "q", -.1, 0.), ("r", "q", .1, 1.1),
])
def test_invalid_pair_rejected(ref, query, distance, pvalue):
    seen = bytearray(1)
    with pytest.raises(ValueError, match="unexpected|invalid"):
        record_pair(seen, {"r": 0}, {"q": 0}, ref, query, distance, pvalue)
    assert sum(seen) == 0
