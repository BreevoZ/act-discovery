import numpy as np
from actx import radio_symmetric as z


def test_retention_and_resolution():
    # zone 0 outside has mean 2 and no change. Inside changes from 7 to 4.
    table = np.zeros((1, 2, 2, 3, 4, 13))
    table[:, :, 0, :, :, 0] = [20., 15., 15., 12.]
    table[:, :, 0, :, :, 1:] = table[:, :, 0, :, :, :1] * 2.
    table[:, 0, 1, :, :, 0] = [10., 3., 0., 0.]
    table[:, 0, 1, :, :, 1:] = np.array([70., 12., 0., 0.])[:, None]
    t, pct = z.means(table)
    np.testing.assert_allclose(t[0, 0, :, 0, 0, 1, 1], [-4./3., 0., -.5, -5./6., -4./3.])
    np.testing.assert_allclose(t[0, 0, :, 1, 0, 1, 1], [-5./3., 0., 0., -5./3., -5./3.])
    np.testing.assert_array_equal(t[0, 1], 0.)
    np.testing.assert_allclose(pct[0, 0, 0], [1./3., 1./6., 0., 0.])


def test_bootstrap_different_mass_same_result():
    rng = np.random.default_rng(148)
    w = rng.random((40, 3))
    w[:12, 1] = 0.
    means = np.array([1.5, 2., -.1])
    y, _ = z.joint(w, w * means, 2268)
    np.testing.assert_allclose(y, np.broadcast_to(means, y.shape))


def test_sides_and_union_inclusion():
    loc = np.array([4, 4, 4, 4, 4, 4])
    west = np.array([1, 1, 1, 1, 0, 1], bool)
    keys = z.s.pack(loc, west, np.array([5., 10., 11., 21., 12., 9.]), np.array([11., 9., 10., 11., 3., 10.]))
    table = np.ones((6, 1))
    np.testing.assert_array_equal(z.split((keys, table), 'west', 10., True)[1].ravel(), [1., 4.])
    np.testing.assert_array_equal(z.split((keys, table), 'whole', 10., False)[1].ravel(), [3., 3.])
