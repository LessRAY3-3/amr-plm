"""A single correlation group is a structural OOF gap, not an uncaught sklearn error."""
from pathlib import Path
import sys

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("pandas")
pytest.importorskip("sklearn")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import fusion_06_gated_routing as routing  # noqa: E402


@pytest.mark.parametrize("groups,folds", [(["a"] * 4, 2), (["a", "b"], 2),
                                          (["a", "b", "c", "d"], 1)])
def test_invalid_grouped_oof_uses_domain_error(groups, folds):
    # m16=None ensures no estimator fitting is attempted before rejecting the split.
    with pytest.raises(routing.RouteOOFError, match="groups|assignments"):
        routing.oof_base_scores(None, "logreg", np.ones((4, 2)), np.array([0, 1, 0, 1]),
                                np.array(groups), (42, 43, 44), folds)
