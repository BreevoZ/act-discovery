import numpy as np
import pytest

from actx import radio_populations_coincident as c


def test_complete_subtraction_and_missing_key():
    x = dict(group=np.array([5, 8]), sums=np.array([[1., 6.], [2., 7.]]))
    y = c.remove(x, [5], [[1., 6. + 1.e-12]])
    np.testing.assert_array_equal(y['sums'], [[0., 0.], [2., 7.]])
    np.testing.assert_equal(x['sums'][0, 0], 1.)
    for k, s in [([4], [[1., 6.]]), ([8], [[3., 7.]]), ([5, 5], [[0., 0.], [0., 0.]])]:
        with pytest.raises(ValueError):
            c.remove(x, k, s)


def test_126_is_excluded_and_offsets_cancel():
    n = np.zeros((1, 81))
    n[0, [71, 72, -1]] = [3., 1., 2.]
    y = np.zeros_like(n)
    y[0, [71, 72, -1]] = [9., 4., 5.]
    np.testing.assert_allclose(c.direct(n, y), 0.)
    y[0, 71] = 0.
    np.testing.assert_allclose(c.direct(n, y + 7. * n), 1.5)
    with pytest.raises(ValueError):
        c.direct(n * ~c.KEPT, y)


def test_folds_are_held_out_and_deletions_refit():
    x = np.zeros((8, 1, 81, 9))
    y = x.copy()
    x[:, 0, [0, -1], 0] = [10., 10.]
    y[:, 0, -1, 0] = 20.
    f = np.arange(8) // 4
    n = np.ones((8, 80))
    profile = np.arange(8)[:, None] * n
    wt = (f + 1.)[:, None]
    v, side = c.evaluate(x, y, wt, f, profile, n, np.arange(8))
    np.testing.assert_allclose(v[0, 1], -.5 * (5.5 + 2. * 1.5) / 3.)
    np.testing.assert_allclose(v[1, 1], -.5 * (5.5 * 3. + 2. * 8.) / 11.)
    np.testing.assert_equal(side, f)
    np.testing.assert_allclose(v[:, 2], -v[:, 1])
