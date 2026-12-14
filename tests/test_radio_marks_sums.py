import numpy as np
import pytest
from scipy.spatial import cKDTree

from actx import radio_marks_sums as z


def test_recover_marks_and_boundaries():
    code = np.array([23114, 29372, 235, 239])
    radius = np.array([5., 5.001, 144., 0.])
    flux = np.array([5., 20., 50., 4.99])
    more = np.array([True, False, False, True])
    limit = np.array([1., 0., 1., 1.])
    result = z.decode(z.marks(code, radius, flux, more, limit))
    for x, y in zip(result, [code, [1, 2, 13, 0], [1, 3, 4, 0], more, limit], strict=True):
        np.testing.assert_array_equal(x, y)
    with pytest.raises(ValueError):
        z.marks(code, radius + 1., flux, more, limit)


def test_nearest_wrap_tie_and_multiplicity():
    cat = dict(ra=np.array([359.999, 359.999, 0.045, 17.]), dec=np.zeros(4),
               compact=np.array([1., 1., 0., 1.]), flux=np.array([3., 5., 13., 51.]))
    tree = cKDTree(z.z.o.rb.xyz(cat['ra'], cat['dec']))
    ra, dec = np.array([0., 16.999, 180.]), np.zeros(3)
    result = z.radio(ra, dec, cat, tree)
    np.testing.assert_array_equal(result[1], [0, 3, -1])
    np.testing.assert_array_equal(result[2], [3, 1, 0])
    n, multiple, error = z.inspect(ra, dec, cat, result)
    assert n == 3 and multiple == 1 and error < 1.e-8


def test_sum_fields():
    rng = np.random.default_rng(8)
    x = rng.normal(size=(70, 4, 3, 2))
    labels = np.arange(70) % 5
    key, row = z.reduce(labels, x)
    np.testing.assert_array_equal(key, np.arange(5))
    y = (x[3::5, ..., 0] - x[3::5, ..., 1]).sum(axis=0)
    np.testing.assert_allclose(row[3], np.r_[14, y[:, 2] - y[:, 0], y[:, 1]])
