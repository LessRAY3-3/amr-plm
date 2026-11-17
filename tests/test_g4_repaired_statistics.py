from pathlib import Path
import sys

import pytest

np = pytest.importorskip('numpy')
sys.path.insert(0, str(Path(__file__).parents[1] / 'experiments'))
import g4_repaired_statistics as m  # noqa: E402


def fixture_rows():
    expected = [dict(genome_id='a', group_id='x', y=0),
                dict(genome_id='b', group_id='y', y=1)]
    frames = {s: [dict(genome_id='b', group_id='y', y_true='1', y_prob='.8'),
                  dict(genome_id='a', group_id='x', y_true='0', y_prob='.2')]
              for s in m.SEEDS}
    return frames, expected


def test_alignment_uses_identity_not_order():
    frames, expected = fixture_rows()
    np.testing.assert_allclose(m.align_predictions(frames, expected), [[.2, .8]]*3)


@pytest.mark.parametrize('bad', ['duplicate', 'missing_seed', 'group', 'label', 'nan'])
def test_prediction_corruption_fails_closed(bad):
    frames, expected = fixture_rows()
    if bad == 'duplicate':
        frames[42][0] = frames[42][1]
    elif bad == 'missing_seed':
        del frames[44]
    else:
        key, value = {'group': ('group_id', 'other'), 'label': ('y_true', '0'),
                      'nan': ('y_prob', 'nan')}[bad]
        frames[42][0][key] = value
    with pytest.raises(ValueError):
        m.align_predictions(frames, expected)


def test_legacy_interval_margin_is_strict_and_nonfinite_is_not_evaluable():
    assert m.interval_verdict(-.009, .009) == 'equivalent_to_zero'
    assert m.interval_verdict(.01, .02) == 'uncertain'
    assert m.interval_verdict(.011, .02) == 'superior_to_zero'
    assert m.interval_verdict(-.03, -.011) == 'inferior_to_zero'
    assert m.interval_verdict(float('nan'), .01) == 'not_evaluable'
