import itertools

import numpy as np
import pytest

from actx import lrg_parent_sums as a


def test_boundaries_and_earlier_support():
    z = np.array([.449, .45, .8, 1.049, 1.05, 1.06])
    s = a.selections(z, np.array([1,1,0,1,1,1], bool), z < 1.05, z < .78)
    for v, ids in zip(s, [[0,1,3,4,5],[1,3],[0,4,5],[0],[4,5],list(range(6)),[0,1,3],[1]], strict=True):
        np.testing.assert_equal(np.flatnonzero(v), ids)


def test_low_term_against_every_pair():
    h = np.repeat([0,1,2], [3,2,4])
    u = np.array([1.,3.,4.,2.,1.,2.,2.,1.,1.])
    f = np.arange(len(u))**2 - 2.
    coef = a.low_pair(h, u)
    for j in range(3):
        mask = h == j
        x, y = u[mask], f[mask]
        zs = [[], []]
        for i, k in itertools.combinations(range(len(x)), 2):
            zs[int(max(x[i], x[k]) >= 3)].append((x[i]-x[k])*(y[i]-y[k])/x.sum())
        np.testing.assert_allclose(coef[mask] @ y, sum(zs[0]))
        np.testing.assert_allclose(np.dot(x / x.mean()-1., y) - coef[mask] @ y,
                                   sum(zs[1]), atol=1.e-12)


def test_local_and_direct_totals_including_empty_cell():
    g = np.array([0,0,0,0,1,1,1])
    f = np.arange(28).reshape(-1,4)/20.
    v = np.array([1.,2.,3.,4.,2.,2.,4.])
    w = v + np.arange(7)/10.
    data = dict(weight_comp=v, weight=w, ntile=np.ones(7), z=np.full(7,.72),
                frac_tlobs_tiles=np.array([.9,.9,.9,.85,.83,.83,.83]))
    t = a.totals(g, 3, 0, data, f)
    for j in range(2):
        ix = g == j
        for k, coeff in [(0,v*0.+1.), (1,v), (2,w), (3,w), (4,v), (5,w/v)]:
            weights = coeff.copy()
            if k in (1, 2):
                for indices in [[0,1,2],[3],[4,5,6]]:
                    weights[indices] /= weights[indices].mean()
            np.testing.assert_allclose(t[j,k,1:5], weights[ix] @ f[ix])
            np.testing.assert_allclose(t[j,k,0], weights[ix].sum())
    assert not t[2].any()
    with pytest.raises(ValueError, match="noninteger"):
        a.totals(g, 3, 0, dict(data, weight_comp=v+.5), f)
