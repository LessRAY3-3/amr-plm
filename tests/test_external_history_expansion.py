from pathlib import Path
import sys

import pytest

pd = pytest.importorskip("pandas")
pytest.importorskip("sklearn")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
import external_full_history_reconcile as mod  # noqa: E402


def ledger():
    return pd.DataFrame(dict(genome_id=["a", "b"], near_historical_count=[2, 0],
                             nearest_mash_distance=[.001, .1], exact_historical_matches=["x", ""]))


@pytest.mark.parametrize("column,value", [
    ("near_historical_count", 1), ("nearest_mash_distance", .2),
    ("exact_historical_matches", "y"), ("nearest_mash_distance", float("nan")),
])
def test_expansion_cannot_lose_evidence(column, value):
    old, new = ledger(), ledger()
    new.loc[0, column] = value
    with pytest.raises(ValueError):
        mod.validate_expansion(old, new, expected=2)


def test_expansion_allows_more_matches_and_reordered_rows():
    old, new = ledger(), ledger()
    new.loc[0, "near_historical_count"] = 3
    new.loc[0, "exact_historical_matches"] = "x;y"
    mod.validate_expansion(old, new.iloc[::-1], expected=2)
