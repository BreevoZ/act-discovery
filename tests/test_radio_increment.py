import numpy as np
import pytest
from actx import radio_increment as j


def test_increment_identity_and_denominators():
    h = np.array([0, 0, 0, 1, 1, 2])
    c = np.array([1., 2., 8., 2., 4., 1.])
    x = np.arange(6.)[:, None]**2
    steps = list(j.increments(h, c, x))
    expected = (j.c.normalize(h, c) - 1.) @ x
    np.testing.assert_allclose(steps[0][3].sum(axis=0), expected)
    np.testing.assert_allclose(sum(e[3].sum(axis=0) for e in steps[1:]), expected)
    for k, ids, move, field in steps[1:]:
        upper = (c >= k)
        np.testing.assert_array_equal(ids, np.flatnonzero(upper))
        v = 0.
        y = 0.
        for group in np.unique(h):
            ok = h == group
            a, b = ok & upper, ok & ~upper
            if a.any() and b.any():
                m = a.sum() * b.sum() / c[ok].sum()
                v += m
                y += m * (x[a].mean() - x[b].mean())
        np.testing.assert_allclose(field.sum(), y, atol=1.e-12)
        np.testing.assert_allclose(move.sum(), v, atol=1.e-12)
    assert sum(e[2].sum() for e in steps[1:]) > steps[0][2].sum()
    fixed = sum(e[3].sum() for e in steps[1:3])
    assert not np.isclose(fixed, ((j.c.normalize(h, c.clip(max=3.)) - 1.) @ x).item())
    with pytest.raises(ValueError):
        list(j.increments(h, c + .2, x))


def test_grouped_reduction_and_pieces():
    h = np.repeat(np.arange(12), np.tile([1, 3, 6], 4))
    rng = np.random.default_rng(5648)
    cell = h // 3
    z = .45 + .05*h
    info = dict(z=z, ntile=cell+1, weight_comp=rng.integers(1, 8, size=len(h)).astype(float))
    field = rng.normal(size=(len(h), 12))
    per = 1./(cell + 1)
    v, s, pieces = j.group_sums(4, cell, h % 2, info, h, per, field)
    np.testing.assert_allclose(s[..., 0].sum(), len(h))
    expected = (per * (j.c.normalize(h, info['weight_comp']) - 1.)) @ field
    for k in [0, 1]:
        np.testing.assert_allclose(pieces[:, k, :, 3:].sum(axis=(0, 1)), expected, atol=1.e-12)
    np.testing.assert_allclose(v[..., 1, 1:].sum(axis=(0, 1, 2, 3)), expected, atol=1.e-12)
    with pytest.raises(ValueError):
        j.group_sums(4, np.arange(len(h)) % 4, h % 2, info, h, per, field)


def test_rebalancing_uses_only_common_support():
    x = np.array([[[1., 3., 0., 2.], [4., 1., 3., 0.]]])
    y = x * np.array([[[2., 4., 8., 9.], [3., 5., 20., 10.]]])
    out = j.overlap(x, y)[0]
    common = np.array([1.6, 1.5])
    np.testing.assert_allclose(out, [np.average([2., 4.], weights=common),
                         np.average([3., 5.], weights=common), 1., 3.1, 2.])
    assert np.isnan(j.overlap(x * 0., y)[0, 2])


def test_primary_shape_and_common_categories():
    rng = np.random.default_rng(181)
    a = rng.uniform(size=(5, 2, 4, 7, 1, 5, 2))
    a[:, 1] = a[:, 0]
    val, support = j.estimands(a)
    np.testing.assert_equal(val.shape, (5, len(j.FAMILY)))
    np.testing.assert_allclose(val[:, -3:], 0.)
    np.testing.assert_equal(support[..., -1], np.tile([28., 28., 84.], (5, 1)))
