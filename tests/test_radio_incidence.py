import numpy as np
import pytest

from actx import radio_incidence as z


def test_conditional_is_not_average_of_conditional():
    x = np.array([[.5, .25], [.2, .1]])
    np.testing.assert_allclose(z.hazard(x)[:, 1], [.5, .125])
    np.testing.assert_allclose(z.hazard(x.mean(axis=0))[1], .175 / .65)
    with pytest.raises(ValueError):
        z.hazard(np.array([[.5, .5]]))
    with pytest.raises(ValueError):
        z.hazard(np.array([-.3, .1]))


def test_full_contrasts_and_cancelled_reference():
    bands = np.array([[[.1, .3], [.1, .1], [.05, .4]], [[.3, .05], [.4, .2], [.2, .1]]])
    w = np.array([.25, .75])
    data = z.Design('toy', np.arange(2), w, bands * w[:, None, None],
                    z.hazard(bands) * w[:, None, None])
    val, = z.estimate(z.summary(data, w > 0.).sum(axis=0, keepdims=True))
    expected = np.average(bands, weights=w, axis=0)
    np.testing.assert_allclose(val[0, :3], expected.cumsum(axis=1))
    np.testing.assert_allclose(val[2, :3], z.hazard(expected))
    np.testing.assert_allclose(val[3, :3], np.average(z.hazard(bands), weights=w, axis=0))
    np.testing.assert_allclose(val[:, 5], val[:, 3] - val[:, 4], atol=1.e-14)


def test_stratified_sums_resample_with_joint_deletions():
    blocks = [np.array([[1., 1.], [1., 3.]]), np.array([[2., 2.], [2., 5.], [2., 8.]])]
    x = z.boot(blocks, reps=1200)
    np.testing.assert_array_equal(x[:, 0], 8.)
    assert x[:, 1].min() >= 8. and x[:, 1].max() <= 30.
    val, err, loo = z.leave(blocks, lambda w: w[:, 1] / w[:, 0])
    assert val == 19. / 8.
    np.testing.assert_allclose(loo, [18. / 7., 16. / 7., 17. / 6., 14. / 6., 11. / 6.])
    np.testing.assert_allclose(err**2, 1. / 49. + 1. / 3.)
