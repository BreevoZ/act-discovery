import numpy as np
import pytest

from actx import radio_populations as z


def test_nonempty_support_and_harmonic_mass():
    x = np.zeros((1, 3, 81, 9))
    y = x.copy()
    x[0, :, -1, 0] = [20., 40., 60.]
    y[0, :, -1, 0] = [60., 19., 0.]
    y[0, 2, 0, 0] = 200.
    np.testing.assert_allclose(z.harmonic([x, y]), [[30., 0., 0.]])
    with pytest.raises(ValueError):
        z.summarize(y, np.ones((1, 3)))


def test_explicit_sums_against_individuals():
    rng = np.random.default_rng(17)
    bins = rng.integers(0, 81, 4000)
    redshift = rng.integers(0, 3, len(bins))
    y = rng.normal(size=(len(bins), 2, 4))
    raw = np.zeros((1, 3, 81, 9))
    np.add.at(raw[0], (redshift, bins), np.column_stack([np.ones(len(bins)), y.reshape(-1, 8)]))
    w = np.array([[.1, .3, .6]])
    value, coeff = z.summarize(raw, w)
    x = np.r_[np.repeat(z.t.BINS, 8), np.inf][bins]
    for j, (edge, obs) in enumerate([(10., 0), (60., 1), (126., 1)]):
        kept = x > edge
        total = np.zeros(4)
        for i in range(3):
            mask = redshift == i
            total += w[0, i] * (y[mask & kept, obs].mean(axis=0) - y[mask, obs].mean(axis=0))
        np.testing.assert_allclose(total, value[0, [0, 3, 4][j]], atol=1.e-12)
    np.testing.assert_allclose(coeff[:, 0] + coeff[:, 1], coeff[:, 2], atol=1.e-12)


def test_same_field_recovered_with_two_region_resampling():
    rng = np.random.default_rng(621)
    nsites, k = 20, 3
    levels = 2 * np.r_[14000:14010, 14024:14034]
    field = rng.normal(size=(80, 2, 4))
    v = rng.uniform(1., 12., size=(nsites, k, 5, 80))
    w = rng.uniform(12., 55., size=(nsites, k))
    y = np.einsum('nsjb,bjf->nsjf', v, field[:, z.t.TARGET, :])
    n = rng.integers(1, 50, size=(nsites, 80))
    model = z.t.Model(w, y, v, n, n[..., None, None] * field[None])
    data = z.t.Sample(levels, None, None, None, None)
    trial = z.Trial(data, model, ['a', 'b', 'c'])
    obs, draws, loo, _ = z.resample(trial, (6, 0), reps=100)
    for result in [obs, draws, *loo]:
        np.testing.assert_allclose(result[..., -1], 0., atol=1.e-12)
