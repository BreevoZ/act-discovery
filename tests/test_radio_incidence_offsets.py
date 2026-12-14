import numpy as np
import pytest

from actx import radio_incidence_offsets as v


def test_pair_rates_and_reference():
    n = np.array([[[[1., 3.], [2., 2.]], [[5., 1.], [3., 3.]], [[4., 4.], [1., 7.]]]])
    valid, y = v.endpoint(n, np.ones(1))
    assert valid[0]
    np.testing.assert_allclose(y[0, :3, 2, 0], [-.25, 1./3., 3./8.])
    np.testing.assert_allclose(y[0, 4, 2, 0], 1./3. - 3./8.)
    np.testing.assert_allclose(y[0, 5], y[0, 3] - y[0, 4])
    n[0, 2] = 0.
    valid, _ = v.endpoint(n, np.ones(1))
    assert not valid[0]
    with pytest.raises(ValueError):
        v.totals(np.ones(1), valid, y)


def test_deletion_and_references_survive_mass_scaling():
    x = np.random.default_rng(18).normal(size=(20, 2, 3))
    levels = 2 * np.r_[14000:14010, 14024:14034]
    mass = np.arange(1., 21.)
    mask = mass > 3.
    base = v.estimate(levels, mass, mask, x)
    np.testing.assert_allclose(base[0], np.average(x[mask], axis=0, weights=mass[mask]))
    new = v.estimate(levels, 17. * mass, mask, x)
    np.testing.assert_allclose(base, new)
