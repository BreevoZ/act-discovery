import numpy as np
import pytest

from actx import radio_completeness as m


def test_direct_reweighting_before_and_after():
    rng = np.random.default_rng(61)
    tag = rng.integers(0, 81, 4000)
    weights = rng.uniform(.3, 7., size=(len(tag), 6))
    weights[:, 0] = 1.
    field = rng.normal(size=(len(tag), 8))
    obs = np.column_stack([np.ones(len(tag)), field])
    raw = np.zeros((1, 3, 6, 81, 9))
    for j in range(6):
        np.add.at(raw[0, 0, j], tag, weights[:, j, None] * obs)
    raw[:, 1:] = raw[:, 0:1]
    q = m.compute(raw, np.ones(1))
    for j in range(1, 6):
        for k, keep in enumerate([np.ones(len(tag), bool), tag >= 72]):
            value = np.average(field[keep], weights=weights[keep, j], axis=0) - field[keep].mean(axis=0)
            np.testing.assert_allclose(q.field[0, 0, j-1, k], value, atol=1.e-12)
        x = np.average(tag < 72, weights=weights[:, j]) - (tag < 72).mean()
        np.testing.assert_allclose(q.hit[0, 0, j-1], x, atol=1.e-12)
    raw[0, 0, 0, 72:] = 0.
    with pytest.raises(ValueError):
        m.compute(raw, np.ones(1))


def test_radio_only_mixture_has_zero_error_and_honest_refits():
    rng = np.random.default_rng(814)
    levels = 2 * np.r_[14000:14010, 14024:14034]
    n = rng.integers(1, 40, size=(20, 3, 6, 81, 1))
    field = rng.normal(size=(1, 1, 1, 81, 8)) + rng.normal(size=(20, 3, 1, 1, 8))
    trial = m.compute(np.concatenate([n, n * field], axis=-1), rng.uniform(2., 50., size=20))
    actual, err, low, high = m.deletions(m.pooled(trial, levels, np.ones(20)))
    for obj in (actual, err, low, high):
        np.testing.assert_allclose(obj[1][..., -1], 0., atol=1.e-12)
    a, b = m.z.collapse(levels, (6, 0), m.compact(trial))
    obs = m.primary(a.sum(axis=0, keepdims=True), b.sum(axis=0, keepdims=True))
    np.testing.assert_allclose(obs[0, [2, 6]], 0., atol=1.e-12)
    np.testing.assert_equal(m.covered([a, b]), np.ones(len(a), bool))
    a[3, 167] = b[4, 246] = 0.
    np.testing.assert_equal(np.flatnonzero(~m.covered([a, b])), [3, 4])
    np.testing.assert_allclose(obs[0, [0, 4]], actual[0][2, 3:5, 0])
    np.testing.assert_allclose(obs[0, [1, 5]], actual[1][2, 3:5, 0, 0, 1, 0, 0])
