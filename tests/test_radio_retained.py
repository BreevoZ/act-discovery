from itertools import product

import numpy as np
import pytest
from actx import radio_retained as r


def test_conditioning_by_enumeration():
    # States 0 and 1 in U, state 2 in S only, 3 fails S.
    rng = np.random.default_rng(939394)
    for n in [1, 2, 3, 4, 6]:
        idx = np.array(list(product(range(4), repeat=n)))
        idx = idx[(idx < 2).any(axis=1)]
        for cut in [2, 3, 4]:
            p = rng.dirichlet([2., 1., 1., 2.])
            f = rng.normal(size=4)
            weights = p[idx].prod(axis=1)
            event = idx < cut
            delta = (f[idx] * event).sum(axis=1) / event.sum(axis=1) - f[idx].mean(axis=1)
            exact = np.average(delta, weights=weights)
            def change(k):
                return np.average(f[:k], weights=p[:k]) - p @ f
            got = r.iid_delta(n, p[:2].sum(), p[:cut].sum().clip(max=1.), change(2), change(cut))
            np.testing.assert_allclose(exact, got, atol=1.e-14)


def test_saturation_and_close_probabilities():
    np.testing.assert_allclose(r.iid_delta(1, .1, .3, 4, 2), 0., atol=1.e-14)
    np.testing.assert_allclose(r.iid_delta(5000, .2, .3, 4, 2), 2.)
    np.testing.assert_allclose(r.iid_delta(42, 1., 1., 0., 0.), 0.)
    a, b = r.factors(7, .1, .10000000000000002)
    np.testing.assert_allclose(b, 7 * a)
    for bad in [(1, .7, .1), (0, .3, .5), (2., 0., .5)]:
        with pytest.raises(ValueError):
            r.factors(*bad)
