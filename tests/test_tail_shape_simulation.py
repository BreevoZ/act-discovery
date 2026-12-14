import numpy as np
import pytest

from actx import tail_rank as r, tail_shape_simulation as sim


def test_zero_and_exact_proportionality_with_both_charts():
    cov = sim.TRUE
    for x in ([0., 0., 0., 0.], [0., 1., 0., -2.], [1., 0., 3., 0.], [1., -4., .5, -2.]):
        val, _ = r.profile(x, cov)
        assert val['minimum'] < 1.e-12
    val, intervals = r.profile([0., 0., 0., 0.], cov)
    np.testing.assert_allclose(intervals, [[0., 180.]])
    np.testing.assert_equal(val['degrees'], 180.)


def test_identity_covariance_is_squared_smallest_singular_value():
    rng = np.random.default_rng(773)
    for x in rng.normal(size=(48, 4))*4.:
        out, intervals = r.profile(x, np.eye(4))
        truth = np.linalg.svd(x.reshape(2, 2), compute_uv=False)[-1]**2
        np.testing.assert_allclose(out['minimum'], truth, atol=2.e-11)
        points = np.arange(.2, 180., .5)
        accept = ((points[:, None] > intervals[:, 0]) & (points[:, None] < intervals[:, 1])).any(axis=1)
        np.testing.assert_array_equal(accept, r.grid(x, np.eye(4), np.deg2rad(points)) <= r.LEVEL)
    out, intervals = r.profile([4., 0., 0., 4.], np.eye(4))
    np.testing.assert_equal(out['minimum'], 16.)
    assert not len(intervals)


def test_unit_invariance_and_projection_bound():
    rng = np.random.default_rng(11)
    x = np.array([.23, 4., 2., 0.])
    cov = sim.TRUE
    scale = np.array([1.e-7, 1.e-7, 1.e2, 1.e2])
    check, _ = r.profile(x*scale, cov*np.outer(scale, scale))
    val, _ = r.profile(x, cov)
    np.testing.assert_allclose(check['minimum'], val['minimum'])
    y = rng.normal(size=(60, 4))
    distances = r.radius(x, y+x, cov)
    angle = np.arange(200)/200.*np.pi
    for a, d in zip(y, distances, strict=True):
        assert np.max(r.grid(a, cov, angle)) <= d+1.e-10
    with pytest.raises(ValueError):
        r.profile(x, np.ones((4, 4)))


def test_bartlett_ensemble_and_grid_upper_bound():
    rng = np.random.default_rng(678)
    v = sim.matrices(rng, 12000, 20, sim.TRUE)
    np.testing.assert_allclose(v.mean(axis=0), sim.TRUE, atol=.02)
    x = rng.normal(size=(10, 4))*5.
    approx = sim.approximation(x, v[:10], np.deg2rad(np.arange(180.)))
    exact = [r.profile(a, b)[0]['minimum'] for a, b in zip(x, v[:10], strict=True)]
    assert np.all(approx >= np.array(exact)-1.e-9)
