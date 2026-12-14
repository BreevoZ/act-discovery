import numpy as np
import pytest

from actx import radio_central as m


def test_nested_recovery_against_individual_means():
    rng = np.random.default_rng(82681)
    n = 197
    radius = rng.uniform(0., 180., size=n)
    members = [radius <= r for r in m.RADII[:-1]] + [radius <= 8.]
    val = rng.normal(size=(n, 3, 4))
    val[:, 2] += 1.5 * (radius[:, None] <= 10.)
    data = np.column_stack([np.ones(n), val.reshape(n, -1)])
    raw = data.sum(axis=0, keepdims=True)
    bad = np.array([data[t].sum(axis=0) for t in members])
    p, delta = m.step(raw, bad)
    np.testing.assert_allclose(p, np.mean(members, axis=1))
    part = m.components(delta)
    for j in range(4):
        y = val[:, 2, j] - val[:, 0, j]
        c = y[radius > 10.].mean() - y.mean()
        r = .5 * (y[radius > 72.].mean() + y[radius > 144.].mean()) - y[radius > 10.].mean()
        np.testing.assert_allclose(part[:4, 1, j], [c, r, c - r, c + r])
        np.testing.assert_allclose(part[4, 0, j], val[radius > 8., 1, j].mean() - val[:, 1, j].mean())


def test_zero_hits_and_no_survivors():
    full = np.ones((1, 13))
    p, delta = m.step(full, np.zeros((2, 13)))
    np.testing.assert_array_equal(p, 0.)
    np.testing.assert_array_equal(delta, 0.)
    with pytest.raises(ValueError):
        m.step(full, full)


def test_different_support_shared_draws():
    k = np.arange(14001, 14031)
    x = np.random.default_rng(91).normal(size=(len(k), 2))
    inputs = [('a', ['x', 'y'], k, np.ones(len(k)), x),
              ('b', ['x'], k[::2], np.ones(15), x[::2, :1])]
    test = m.tests(inputs, (6, 0), reps=200, signs=500)
    assert len(test) == 3 and test[2]['blocks'] == 15
    assert all(t['holm'] >= t['p'] for t in test)
    np.testing.assert_allclose(test[2]['value'], x[::2, 0].mean())


def test_alignment_preserves_empty_hit_groups():
    level = np.array([1, 3, 4])
    code = m.s.pack(level, np.ones(3, bool), np.array([12., 2., 21.]), np.ones(3))
    values = np.arange(1., 4.)[:, None, None]
    result = m.align(m.h.SCENARIOS[0], np.array([1, 2, 3, 4]), (code, values))
    np.testing.assert_array_equal(result[:, 0, 0], [1., 0., 0., 3.])
