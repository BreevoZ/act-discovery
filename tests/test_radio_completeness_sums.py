import numpy as np
import pytest

from actx import radio_completeness_sums as c


def test_exact_fraction_cap_and_singletons():
    d = dict(z=np.array([.8, .81, .85, .82, .86, .9]),
             ntile=np.array([2, 2, 2, 2, 1, 2]),
             frac_tlobs_tiles=np.array([1., 1., np.nextafter(1., 0.), 1., 1., 1.]),
             weight_comp=np.array([1., 5., 2., 4., 3., 1.]),
             weight=np.array([1., 10., 6., 8., 3., 1.]))
    group = np.zeros(6, int)
    cap = np.array([0, 0, 0, 1, 0, 0])
    w, support, moved, sq, peak = c.weights(group, cap, d, 2)
    np.testing.assert_allclose(w[1], [1./3., 5./3., 1., 1., 1., 1.])
    np.testing.assert_allclose(w[3, :2], [2./3., 4./3.])
    np.testing.assert_allclose(w[4], [.5, 1.5, 1., 1., 1., 1.])
    np.testing.assert_equal(support[0, :4], [5., 4., 2., 2.])
    np.testing.assert_allclose(moved[1, 0], 2. / 3.)
    np.testing.assert_allclose(w[:-1].sum(axis=1), 6.)
    np.testing.assert_allclose(sq[:, 0], (w**2).sum(axis=1))
    np.testing.assert_equal(peak[:, 0], w.max(axis=1))
    with pytest.raises(ValueError):
        c.normalize(np.array([0, 2]), np.ones(2))


def test_actual_fields_and_joint_counts():
    rng = np.random.default_rng(7583)
    raw = rng.normal(size=(47, 4, 3, 2))
    v = c.measurements(raw)
    w = rng.uniform(.5, 3., size=(6, len(v)))
    codes = rng.integers(0, 7, len(v)) * 10
    ids, out = c.reduce(codes, v, w)
    for k, a in enumerate(ids):
        use = codes == a
        np.testing.assert_allclose(out[k], w[:, use] @ v[use], atol=1.e-12)
    val = raw[..., 0] - raw[..., 1]
    np.testing.assert_array_equal(v[:, 1:5], val[:, :, 2] - val[:, :, 0])
    np.testing.assert_array_equal(v[:, 5:], val[:, :, 1])
