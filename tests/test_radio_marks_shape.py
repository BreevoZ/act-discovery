import numpy as np

from actx import radio_marks_shape as r


def sample():
    rng = np.random.default_rng(3565)
    g = np.r_[14000:14008, 14023:14034] * 2
    n = rng.integers(1, 11, (len(g), 2, 10, 16)).astype(float)
    n[..., 0] = 0.
    n[:8, 1, 0, 3] = 0.
    sums = rng.normal(size=n.shape + (2, 4)) * n[..., None, None]
    sizes = np.concatenate([n.sum(axis=3), np.ones((len(g), 2, 1)) * 125.], axis=2)
    y = np.concatenate([sums.sum(axis=3), rng.normal(size=(len(g), 2, 1, 2, 4))], axis=2)
    return r.t.Sample(g, sizes[:, 0].sum(axis=1), sizes, y, r.t.BINS), n, sums


def test_shared_zero_and_one_sided_failure():
    data, n, v = sample()
    result, good = r.restrict(data, n, v)
    assert good.sum() == 150 and good[3]
    assert not good[::16].any()
    assert r.m.one_fit(data, result, (6, 0), 100) is None


def test_marginalization_and_predictions():
    data, n, v = sample()
    for kind in ['limit_only', 'flux_limit']:
        x, y = r.narrow(n, v, kind)
        np.testing.assert_array_equal(x.sum(axis=3), n.sum(axis=3))
        expanded, good = r.restrict(data, x, y)
        obs = r.m.one_fit(data, expanded, (6, 0), 120).obs
        pred, shift = r.literal(data, x, y)
        np.testing.assert_allclose(pred, obs[2, :2, 3:, 0, 1], atol=1.e-12)
        old = r.m.one_fit(data, r.t.model(data), (6, 0), 120).obs
        np.testing.assert_allclose(shift.sum(axis=1), (obs-old)[2, :2, 3:, 0, 1], atol=1.e-12)
