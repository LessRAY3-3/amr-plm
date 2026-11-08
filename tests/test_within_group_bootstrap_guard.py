from pathlib import Path
import sys

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("pandas")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
import within_group_dose_law as mod  # noqa: E402


def test_cluster_draw_keeps_whole_blocks_and_can_omit_a_cluster():
    groups = [np.array([0, 1]), np.array([2, 3, 4])]
    draws = [mod._resample(groups, np.random.default_rng(seed)) for seed in range(20)]
    for ix in draws:
        counts = np.bincount(ix, minlength=5)
        assert counts[0] == counts[1]
        assert counts[2] == counts[3] == counts[4]
        assert counts[0] + counts[2] == 2
    assert any(not (ix < 2).any() for ix in draws)
    assert any(not (ix >= 2).any() for ix in draws)


def test_single_cluster_slope_retains_point_without_an_interval():
    x = np.arange(6, dtype=float)
    result = mod.fe_slope(x, 2*x+1, np.zeros(6, dtype=int), 1, n_boot=20, seed=42)
    assert result["beta"] == pytest.approx(2.)
    assert np.isnan(result["ci_lo"]) and np.isnan(result["ci_hi"])
    assert result["n_boot_valid"] == 0
