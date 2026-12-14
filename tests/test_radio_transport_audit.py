import numpy as np

from actx import radio_transport_audit as a


def sample():
    rng = np.random.default_rng(19470)
    level = 2 * np.repeat(np.r_[14000:14009, 14023:14032], 2) + np.arange(36) % 2
    n = rng.integers(3, 39, size=(len(level), 2, 11)).astype(float)
    sums = rng.normal(size=n.shape + (2, 1))
    return a.t.Sample(level, rng.uniform(1., 20., len(n)), n, sums, a.t.BINS)


def test_weight_gradient_with_joint_refit():
    data = sample()
    d = a.Direct(data)
    direction = np.cos(np.arange(d.size))
    x = d.influences().sum(axis=1)
    eps = 1.e-5
    measured = (d.literal(1. + eps * direction) - d.literal(1. - eps * direction)) / (2. * eps)
    np.testing.assert_allclose(direction @ x, measured[2], atol=1.e-11, rtol=1.e-8)


def test_change_reference_and_zero_tail_on_original():
    d = a.Direct(sample())
    anchor = d.allocation(False)
    adjusted = d.allocation(True)
    np.testing.assert_allclose(anchor[:, -1], 0., atol=1.e-15)
    np.testing.assert_allclose(anchor.sum(axis=1), adjusted.sum(axis=1), atol=1.e-14)
    assert np.max(abs(adjusted[:, -1])) > .0001


def test_compare_explicit_and_coefficient_means():
    data = sample()
    direct = a.Direct(data)
    group = a.t.blocks(data, a.t.model(data), (6, 0))
    obs, _, _, _ = a.t.resample(group, reps=3)
    np.testing.assert_allclose(obs[2, 2, :, 0], direct.literal(np.ones(direct.size))[:3].T, atol=1.e-12)
