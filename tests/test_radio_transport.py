import numpy as np
import pytest

from actx import radio_transport as z


def toy(vary=False):
    rng = np.random.default_rng(7362)
    # Include both depths in every toy cell so bootstrap draws always have support.
    level = 2 * np.repeat(np.r_[14000:14009, 14023:14032], 2) + np.arange(36) % 2
    n = rng.integers(1, 65, size=(len(level), 2, 11)).astype(float)
    intercept = rng.normal(size=(len(level), 2, 1, 2, 3))
    profile = rng.normal(size=(1, 1, 11, 2, 3))
    y = (intercept + profile) * n[..., None, None]
    if vary:
        y[:, 0] += rng.normal(size=y[:, 0].shape)
    return z.Sample(level, n[:, 0].sum(axis=1), n, y, z.BINS)


def test_recovery_with_arbitrary_group_and_population_offsets():
    data = toy()
    for depth in (False, True):
        groups = z.blocks(data, z.model(data, depth), (6, 0))
        obs, draws, loo, _ = z.resample(groups, 102)
        for x in [obs, draws, *loo]:
            np.testing.assert_allclose(x[..., 2], 0., atol=1.e-13)


def test_no_microwave_leak_across_evaluation_regions():
    data = toy(True)

    def output():
        tables = z.blocks(data, z.model(data), (6, 0))
        return z.resample(tables, 53)[0]
    base = output()
    fold, gap = z.assignment(data.levels)
    assert gap > 12.
    data.sums[fold == 0] += 500.
    predicted = output()
    np.testing.assert_array_equal(predicted[0, ..., 1], base[0, ..., 1])
    assert np.max(abs(predicted[1, ..., 1] - base[1, ..., 1])) > 1.
    assert np.max(abs(predicted[0, ..., 0] - base[0, ..., 0])) > 1.
    np.testing.assert_array_equal(predicted[1, ..., 0], base[1, ..., 0])


def test_coarsening_preserves_measured_shifts_and_randoms_only_fit():
    v = toy(True)
    old = z.model(v)
    new = z.model(z.coarsen(v, z.COARSE))
    np.testing.assert_allclose(old.measured, new.measured, atol=1.e-12)
    v.sums[:, 0] *= 17.
    other = z.model(v)
    for k in ['mass', 'exposure', 'count', 'field']:
        np.testing.assert_array_equal(getattr(old, k), getattr(other, k))


def test_zero_support_rejection():
    v = toy()
    missing = z.model(v)
    missing.count[0, 0] = 0.
    with pytest.raises(ValueError, match='missing training'):
        z.predict(missing, missing)
    v.n[0, 0, -1] = 0.
    with pytest.raises(ValueError):
        z.model(v)
    with pytest.raises(ArithmeticError):
        z.simultaneous(np.ones(2), np.ones((42, 2)))


def test_confidence_maximum_uses_draws_jointly():
    rng = np.random.default_rng(0)
    draws = rng.normal(size=(1999, 4))
    obs = np.array([1., 2., 3., 4.])
    se, zstar, lo, hi = z.simultaneous(obs, draws + obs)
    np.testing.assert_allclose(se, draws.std(axis=0, ddof=1))
    assert zstar > 2.2
    assert np.mean(np.all((lo <= draws + obs) & (draws + obs <= hi), axis=1)) >= .95
