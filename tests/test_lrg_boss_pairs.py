from itertools import product

import numpy as np
import pandas as pd
import pytest

from actx import lrg_boss_pairs as s


def test_graph_isolated_pair_and_transitive_neighbours():
    # The chain of three is not an isolated pair. The other pair crosses RA=0.
    ra = np.array([.004, .99, 1., 1.01, 2., 2.019, 359.99])
    ids, n = s.graph(ra, np.zeros(len(ra)))
    np.testing.assert_equal(ids, [[0, 6]])
    assert n == 3


def scene():
    frame = pd.DataFrame(dict(z=[.6, .61, .61, .44, .6, .55, .68],
                              level=[10, 10, 11, 11, 10, 10, 11],
                              i_flux=[4., 3., 1., 8., 3., 5., 1.]))
    pairs = np.array([[0, 1], [2, 3], [4, 5]])
    f = np.array([10., 9., -8., 5., 7., 1., -1.])
    x = np.column_stack([f, -f, f+100., np.ones(len(f))])
    return frame, pairs, x


def test_all_retained_subsets():
    q, pairs, x = scene()
    _, sums = s.summary(q, pairs, x)
    total = sums.sum(axis=0)
    assert (total[:, 8] == 1).all()
    out = s.measures(total)
    mu = x.mean(axis=0)
    choices = list(product([0, 1], repeat=3))
    selected = np.array([x[pairs[np.arange(len(pairs)), pick]].sum(axis=0) for pick in choices])
    raw = (x[6]+selected)/4. - mu
    corrected = (x[6]+2*selected)/7. - mu
    np.testing.assert_allclose(corrected.mean(axis=0), 0., atol=1.e-12)
    np.testing.assert_allclose(-raw.mean(axis=0), out["shortfall"])
    np.testing.assert_allclose(np.sqrt(np.mean(raw**2, axis=0)), out["rmse_equal"])
    np.testing.assert_allclose(np.sqrt(np.mean(corrected**2, axis=0)), out["rmse_double"])
    np.testing.assert_allclose(abs(corrected).max(axis=0), out["worst_double"])
    for key, rule in [("bright", (0, 1, 1)), ("low_z", (0, 1, 1))]:
        pos = choices.index(rule)
        np.testing.assert_allclose(out["bias_equal_"+key], raw[pos])
        np.testing.assert_allclose(out["bias_double_"+key], corrected[pos])
    # Exchange pair orientation without changing the results.
    np.testing.assert_allclose(s.summary(q, pairs[:, ::-1], x)[1], sums)
    for wrong in [np.array([[0, 3]]), np.array([[1, 1]]), np.array([[0, 1], [1, 4]])]:
        with pytest.raises(ValueError):
            s.summary(q, wrong, x)


@pytest.mark.parametrize("sign", [-1., 1.])
def test_absolute_bias_guarantee(sign):
    n, k = 16, 3
    excess, d = sign*3., np.array([4.5, -2., 1.])
    rho, gamma = s.critical(n, k, excess, abs(d).sum())
    assert 0 < rho < 1 and gamma > 1
    np.testing.assert_allclose((gamma-1.)/(gamma+1.), rho)
    for r, expected in [(0., 1), (.99*rho, 1), (rho, 0), (1.01*rho, -1)]:
        outcomes = []
        for choice in product([-r, 0., r], repeat=k):
            shift = sum(d*np.array(choice))
            outcomes.append(abs((-excess+shift/2.)/(n-k))-abs(shift/n))
        margin = min(outcomes)
        if expected:
            assert margin * expected > 0.
        else:
            np.testing.assert_allclose(margin, 0., atol=1.e-12)


def test_critical_boundaries():
    assert s.critical(3, 1, 0., 4.) == (0., 1.)
    for d in (0., 2.):
        r, g = s.critical(7, 1, 9., d)
        assert r > 1 and np.isnan(g)
    with pytest.raises(ValueError):
        s.critical(3, 2, 1., 1.)


def test_resampling_rebuilds_the_target():
    q, pairs, x = scene()
    a = s.summary(q, pairs, x)[1][:, 0]
    blocks = [np.vstack([a, a[1], a[0]]), np.vstack([a, a])]
    info, rows = s.joint(blocks, (6, 0), draws=199)
    assert info["missing"] == 0 and len(rows) == 2
    np.testing.assert_allclose([r["value"] for r in rows], s.selected((4.*a.sum(axis=0))[None])[0])
