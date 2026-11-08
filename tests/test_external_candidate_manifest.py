from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from experiments import external_candidate_manifest as mod  # noqa: E402


@pytest.mark.parametrize("pair,category,mic", [((-1, 2), "S", "<=4"), ((2, 3), "S", "8"),
                                              ((3, 4), "SDD", "16"), ((4, 5), "R", "32"),
                                              ((5, 6), "R", "64"), ((6, 9), "R", ">64")])
def test_oxford_interval_censoring_is_not_a_literal_upper_mic(pair, category, mic):
    r = mod.phenotype(dict(cohort="oxford", piptaz_lower=pair[0], piptaz_upper=pair[1]))
    assert r["category"] == category and r["mic_piperacillin_mg_l"] == mic
    assert r["binary_label"] == {"S": 0, "R": 1}.get(category)


def test_unrecognised_interval_and_mic_fail_closed():
    with pytest.raises(ValueError, match="censoring"):
        mod.phenotype(dict(cohort="oxford", piptaz_lower=1, piptaz_upper=9))
    with pytest.raises(ValueError, match="MIC"):
        mod.phenotype(dict(cohort="japan", piptaz_published="unknown"))


def test_japanese_sdd_is_not_susceptible():
    assert mod.phenotype(dict(cohort="japan", piptaz_published="16"))["binary_label"] is None
    assert mod.phenotype(dict(cohort="japan", piptaz_published="≤4"))["binary_label"] == 0
