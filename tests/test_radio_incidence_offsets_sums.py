import numpy as np

from actx import radio_incidence_offsets_sums as m


def test_missing_endpoints_and_anchor_normalization():
    group = np.array([0, 0, 1])
    ones = np.ones(3, bool)
    left = (ones, ones, np.array([True, True, False]))
    right = (ones, ones, np.array([False, True, False]))
    center = np.array([0, 1, 2])
    end = np.array([2, 0, 1])
    x = m.collect(group, 2, np.array([3., 2., 1.]), center, [end, end, end, end],
                  [left, right, left, right])
    by = dict(zip(m.CASES, x, strict=True))
    np.testing.assert_array_equal(by['pair'], by['west'] + by['east'])
    np.testing.assert_array_equal(by['pair'][0, 0, :3], [1., 2., 0.])
    np.testing.assert_array_equal(by['anchor'][0, 0, :3], [1., 1., 0.])
    np.testing.assert_array_equal(by['anchor'][0, 1, :3], [1., 0., 1.])
    np.testing.assert_array_equal(by['weighted'][0, 0, :3], [3., 4., 0.])
    np.testing.assert_array_equal(by['pair'][1], 0.)
    np.testing.assert_equal(by['raw'][1, 0].sum(), 2)


def test_constant_offsets_and_opposite_random_angles():
    x = np.array([.01, 359.9, 40.])
    y = np.array([-34., 0., 22.])
    sites = m.shifts(x, y, np.random.default_rng(38))
    v = [m.o.geo.vector(x, y, *site) for site in sites]
    np.testing.assert_allclose(abs(np.array(v)), m.DIST, rtol=0., atol=1.e-10)
    np.testing.assert_allclose(v[-1] + v[-2], 0., atol=1.e-10)
