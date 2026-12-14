import numpy as np
import pytest

from actx.radio_incidence_depth import match


def test_match_with_one_sided_and_zero_mass_groups():
    b, w, x = match(np.array([0, 1, 3, 4, 5, 6, 7]), np.array([2., 6., 1., 0., 1., 4., 4.]),
                    np.arange(14.).reshape(7, 2))
    np.testing.assert_array_equal(b, np.arange(4))
    np.testing.assert_allclose(w, [3., 0., 0., 4.])
    np.testing.assert_array_equal(x[w == 0.], 0.)
    np.testing.assert_array_equal(x[w > 0., 2], 2.)
    np.testing.assert_array_equal(x[:, 2], x[:, 1] - x[:, 0])
    with pytest.raises(ValueError):
        match(np.array([2, 2]), np.ones(2), np.ones((2, 2)))
