import numpy as np
import pytest

from actx import radio_redistribution as z


def test_sky_pairing_holds_depth_distribution_fixed():
    # One cell in each region, unequal coverage shares. Signal only depends on coverage.
    levels = np.array([0, 1, 2, 3])
    _, packed, _, h = z.spatial(levels, np.array([1., 4., 4., 1.]), np.array([[2.], [4.], [2.], [4.]]))
    np.testing.assert_allclose(h, 1.6)
    v = z.arms(packed[:1], packed[1:])
    np.testing.assert_allclose(v[0, 0, :, 0], [2.4, 3.6])
    np.testing.assert_allclose(v[0, 1, :, 0], [2., 4.])
    np.testing.assert_allclose(v[0, 2, :, 0], [3., 3.])
    with pytest.raises(ValueError):
        z.arms(packed[:1] * 0., packed[1:])


def test_redistribution_and_per_unit_terms():
    x = np.ones((1, 1, 2, 1, 3, 2))
    x[0, 0, :, 0, 0, 0] = [.4, .2]
    x[0, 0, :, 0, 0, 1] = [3., 1.2]
    levels, changes = z.split(x)
    np.testing.assert_allclose(levels[0, 0, :, 0, 0, 0, -1], [5., 1.])
    np.testing.assert_allclose(changes[0, 0, 0, 0, 0, :6], [1.8, 4., .6, 1.2, .4, 1.6])
    x[0, 0, 0, 0, 1, 0] = 0.
    with pytest.raises(ValueError):
        z.split(x)


def test_ratio_of_sums_recomputed_on_cell_deletions():
    rng = np.random.default_rng(81)
    x = rng.uniform(0., 1., (40, 2, 3, 6))
    levels = np.arange(40)
    _, packed, _, _ = z.spatial(levels, np.ones(len(x)), x)
    a, b = packed[:10], packed[10:]
    (center, se, _, _), _ = z.observed([a, b])
    for j, use in enumerate([x[20:], x[:20]]):
        truth = (use[:, 0, 0, 1].sum() - use[:, 0, 2, 1].sum()) / use[:, 0, 0, 0].sum()
        np.testing.assert_allclose(center[0, j, 0, 0, 0, -1], truth)
    assert se[0, 0, 0, 0, 0, -1] > 0.
