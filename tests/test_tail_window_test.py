import numpy as np
import pytest

from actx import tail_window_test as b


def test_common_direction_and_difference_have_different_nulls():
    p = np.array([.2, 1., .4, 2.])
    d = p+np.random.default_rng(99).normal(0., .05, (400, 4))
    fit = b.stats(p, d, 'shape')
    assert fit['statistic'] < 1.e-10 and fit['boot'] == 1.
    alt = b.stats(p, d, 'change')
    assert alt['statistic'] > 80. and alt['boot'] < .005
    idx = [2,3,0,1]
    assert b.stats(p[idx], d[:,idx], 'change')['statistic'] == pytest.approx(alt['statistic'])
    identity = b.stats(np.ones(4), d-p+1., 'change')
    assert identity['statistic'] == 0. and identity['boot'] == 1.
    with pytest.raises(ValueError):
        b.stats(p, d, 'sign')


def test_five_holm_comparisons():
    test = [dict(upper=p, boot=.01) for p in [.1, .01, .02, .04, .9]]
    b.adjust(test)
    np.testing.assert_allclose([r['upper_holm'] for r in test], [.2,.05,.08,.12,.9])
    np.testing.assert_allclose([r['boot_holm'] for r in test], .05)
    with pytest.raises(ValueError):
        b.adjust(test[:4])


def test_resampling_preserves_common_weight_ratio():
    a = np.arange(1., 7.)[:,None] * np.array([1., 2., .5])
    p, d, n = b.bootstrap([a[:4], a[4:]])
    assert n == b.t.REPS
    np.testing.assert_allclose(p, [2., .5])
    np.testing.assert_allclose(d, np.broadcast_to(p, d.shape))
