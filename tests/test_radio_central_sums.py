import numpy as np
import pytest
from scipy.spatial import cKDTree

from actx import radio_central_sums as m


def test_wrap_missing_and_closest():
    cat = dict(ra=np.array([359.999, 0.003, 100., 100.001]), dec=np.zeros(4))
    tree = cKDTree(m.z.o.rb.xyz(cat['ra'], cat['dec']))
    ra = np.array([0., 100.0008, 217., 100.0211])
    dec = np.zeros(4)
    dist, row = m.nearest(ra, dec, cat, tree)
    np.testing.assert_array_equal(row, [0, 3, 4, 3])
    np.testing.assert_allclose(dist, [3.6, .72, np.inf, 72.36])
    n, hits, err = m.check(ra, dec, cat, dist)
    assert n == 4 and hits == 2 and err < 1.e-8


def test_bin_equality_and_missing_groups():
    rad = np.r_[0., m.EDGES, m.EDGES + .0001]
    keys = np.arange(len(rad)) % 3
    keys[-1] = 5
    y = np.random.default_rng(2621).normal(size=(len(keys), 4, 3, 2))
    i = rad <= 72.
    bins = np.searchsorted(m.EDGES, rad[i])
    old = m.s.grouped(keys, i.astype(np.uint8), y)
    tag, data = m.grouped(keys[i], bins, y[i])
    assert m.validate(*old, tag, data) < 1.e-12
    for j, edge in enumerate(m.EDGES):
        for k, v in enumerate(tag):
            good = (keys == v) & (rad <= edge)
            val = (y[good, ..., 0] - y[good, ..., 1]).sum(axis=0).T
            np.testing.assert_allclose(data[k, :j+1].sum(axis=0), np.r_[good.sum(), val.ravel()])
    data[0, 0, 0] += 1
    with pytest.raises(AssertionError):
        m.validate(*old, tag, data)


def test_bad_bin():
    with pytest.raises(ValueError):
        m.grouped(np.ones(2), np.array([0, len(m.EDGES)]), np.ones((2, 4, 3, 2)))
