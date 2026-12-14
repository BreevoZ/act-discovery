import numpy as np
from actx import radio_completeness_levels as m


def test_mixture_and_empty_hit():
    x = np.zeros((2, 1, 2, 81, 9))
    x[..., -1, 0] = 2.
    x[0, 0, 0, 0, 0] = 2.
    x[0, 0, 1, 0, 0] = 6.
    x[:, 0, :, -1, 5] = [4., 10.]
    x[0, 0, :, 0, 5] = [6., 42.]
    raw = m.split(x, 1, 126)
    d = dict(zip(m.METRICS, raw[0, 0], strict=True))
    assert d['initial'] == 2.5 and d['weighted'] == 6.5
    assert d['composition'] == .375
    assert d['veto_change'] == -1.
    assert d['veto_within'] == -.625
    assert raw[1, 0, m.METRICS.index('veto_change')] == 0.
    assert raw[1, 0, m.METRICS.index('composition')] == 0.


def test_weak_denominator_and_normal_inversion():
    cov = np.eye(2)
    assert m.fieller(1., 3., cov, critical=2.)[0] == 'outside'
    assert m.fieller(.1, .1, cov, critical=2.)[0] == 'all'
    assert m.fieller(2., 3., cov, critical=2.)[0] == 'right'
    typ, lo, hi = m.fieller(3., 2., cov, critical=2.)
    assert typ == 'bounded'
    np.testing.assert_allclose([lo, hi], [0., 2.4])
