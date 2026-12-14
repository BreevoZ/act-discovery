import numpy as np

from actx import radio_marks as m


def make_data():
    rng = np.random.default_rng(3535)
    levels = np.r_[14000:14008, 14023:14034] * 2
    n = rng.integers(1, 20, (len(levels), 2, 10, 8)).astype(float)
    known = rng.normal(size=(10, 8, 2, 4))
    intercept = rng.normal(size=(len(levels), 2, 2, 4))
    sums = n[..., None, None] * (known + intercept[:, :, None, None])
    tail = np.full((len(levels), 2, 1), 130.)
    x = np.concatenate([n.sum(axis=3), tail], axis=2)
    y = np.concatenate([sums.sum(axis=3), 130. * intercept[:, :, None]], axis=2)
    data = m.t.Sample(levels, x[:, 0].sum(axis=1), x, y, m.t.BINS)
    return data, n, sums


def test_transport_known_conditional_means():
    data, n, sums = make_data()
    expanded = m.model(data, n, sums)
    small = m.t.model(data)
    a = m.one_fit(data, expanded, (6, 0), 113)
    b = m.one_fit(data, small, (6, 0), 113)
    np.testing.assert_allclose(a.draws[..., 2], 0., atol=1.e-13)
    change = m.compare(a.draws, b.draws)
    np.testing.assert_allclose(change[..., 1], b.draws[..., 2], atol=1.e-13)
    assert np.max(np.abs(change)) > .01


def test_missing_support_resamples_do_not_fill_zeros():
    data, n, sums = make_data()
    x = m.model(data, n, sums)
    x.count[:7, 0] = 0.
    x.field[:7, 0] = 0.
    result = m.one_fit(data, x, (6, 0), 700)
    assert .2 < np.mean(~result.mask) < .55
    assert np.isnan(result.draws[~result.mask]).all()
    assert np.isfinite(result.draws[result.mask]).all()
    x.count[7, 0] = 0.
    assert m.one_fit(data, x, (6, 0), 700) is None


def test_mark_splits_and_flux_thresholds():
    data, n, sums = make_data()
    items = []
    groups, r, u = np.indices(n[:, 0].shape)
    code = m.a.marks(data.levels[groups].ravel(), m.t.BINS[r].ravel(),
                     np.array([4., 5., 10., 50.])[u // 2].ravel(),
                     (u % 2).ravel(), (r % 2).ravel())
    for j in range(2):
        x = np.column_stack([n[:, j].ravel(), sums[:, j].reshape(-1, 8)])
        items.append((code, x))
    parent, count, raw = m.table(data, items, 'joint')
    np.testing.assert_array_equal(count, n)
    np.testing.assert_array_equal(raw, sums)
    _, flux, _ = m.table(data, items, 'flux')
    np.testing.assert_array_equal(flux, n.reshape(*n.shape[:3], 4, 2).sum(axis=4))
    np.testing.assert_array_equal(parent.n, data.n)
