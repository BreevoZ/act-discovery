import numpy as np
from actx import tail_regions as r


def test_same_depth_means_cancel_after_balance():
    left = np.arange(1., 16.).reshape(1, 3, 5)
    right = left * np.array([9., 2., .1])[None, :, None]
    v, q = r.components(left, right)
    np.testing.assert_allclose(v[0, 2, 1], 0., atol=1.e-14)
    np.testing.assert_allclose(v[0, 2, 0, 0], 33.2/22.1 - 21./18.)
    np.testing.assert_allclose(q.sum(), 1.)
    np.testing.assert_allclose(v[0, 3, 1], v[0, 0, 1])
    total = (left+right).sum(axis=(0, 1))
    np.testing.assert_allclose(v[0, 3, 0], total[1:]/total[0])


def test_mixing_proportional_groups_can_generate_a_shape_difference():
    left = np.tile([1., 1., 0., 8., 0.], (1, 3, 1))
    right = np.tile([1., 0., 8., 0., 1.], (1, 3, 1))
    x = r.components(left, right)[0][0]
    for j in range(2):
        assert r.rank.profile(x[j, 0], np.eye(4))[0]['minimum'] < 1.e-12
    assert r.rank.profile(x[3, 0], np.eye(4))[0]['minimum'] > 6.


def test_account_for_empty_resampled_tile_cells():
    rng = np.random.default_rng(495)
    a = rng.uniform(.1, 2., (100, 15))
    a[1:, 0] = 0.
    b = np.ones((50, 15))
    cloud, n = r.resample([a, b], reps=1000)
    assert 540 < n < 730
    assert len(r.deleted([a, b])) == 149
    assert np.isfinite(cloud).all()
    b[:, 5] = 0.
    assert r.resample([a, b], reps=20) == (None, 0)


def test_equality_uses_entire_covariance():
    rng = np.random.default_rng(441)
    x = np.array([1., 2., 4., 2.])
    clouds = rng.normal(size=(500, 4))
    rows = r.evaluate(x, clouds, clouds[:2], True)
    np.testing.assert_allclose(rows['statistic'], x@np.linalg.solve(np.cov(clouds.T), x))
    assert rows['df'] == 4
