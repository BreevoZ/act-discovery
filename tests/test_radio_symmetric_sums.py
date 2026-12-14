import numpy as np

from actx import radio_symmetric_sums as s


def test_boundary_classes_and_keys():
    a = np.r_[s.BANDS, 20.00001]
    x = np.array([10., 10.1, 10., 6., 4., 12.])
    west = np.arange(6) % 2 == 0
    groups = np.arange(6) * 1000 + 2
    labels = s.unpack(s.pack(groups, west, a, x))
    for actual, expected in zip(labels, [groups, west, np.arange(6), x <= 10.], strict=True):
        np.testing.assert_array_equal(actual, expected)


def test_reference_collapse():
    rng = np.random.default_rng(286218)
    n = 172
    x = rng.normal(size=(n, 4, 3, 2))
    bits = rng.integers(0, 64, n)
    levels = rng.integers(4, 9, n)
    key = s.pack(levels, rng.random(n) > .5, rng.uniform(0., 20., n), rng.uniform(0., 17., n))
    old, values = s.m.crossed(levels * 2 + np.arange(n) % 2, np.ones(n), bits, x)
    assert s.compare(*s.grouped(key, bits, x), dict(group=old, sums=values)) < 1.e-12


def test_catalog_distance_across_meridian():
    c = s.c.Catalog(np.array([0., 45.]), np.array([0., 0.]), np.zeros(2))
    sep, error = s.distance(np.array([359.999, 44.]), np.zeros(2), c)
    np.testing.assert_allclose(sep, [.06, 60.], atol=1.e-10)
    assert error.max() < 1.e-9
