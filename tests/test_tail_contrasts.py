import numpy as np
import pytest
from actx import tail_contrasts as tc, radio_tail as old


def test_fast_contrasts_against_all_pairs_and_common_counts():
    rng = np.random.default_rng(964)
    h = np.repeat(np.arange(25), rng.integers(1, 90, size=25))
    w = rng.integers(1, 16, size=len(h)).astype(float)
    y = rng.normal(size=(len(h), 4))
    q = rng.uniform(.1, 10., size=25)
    cell = h % 5
    sums, meta = tc.reduce(cell, 6, h, w, y, q[h])
    n, fields = old.collapse(h, w, y)
    expected = np.zeros((6, 3, 4))
    for _, b, i, _, vals in old.pairwise(n, fields, q):
        np.add.at(expected[:, 0], i % 5, vals)
        np.add.at(expected[:, 1 if b == 2 else 2], i % 5, vals)
    np.testing.assert_allclose(sums[:, 1:4, 1:], expected, atol=1.e-12)
    np.testing.assert_allclose(sums[:, 4, 1:], expected[:, 2]-expected[:, 1], atol=1.e-12)
    assert meta[:, 0].sum() == len(h)
    assert (sums[-1] == 0.).all()
    for length, key in [(3, 'curve'), (4, 'four_curve')]:
        a, m, f = old.common(n, fields, q, length, False)
        curve = m[:, None] * (f[:, 2] - 2*f[:, 1] + f[:, 0])
        out = np.zeros((6, 5))
        np.add.at(out, np.arange(len(n)) % 5, np.column_stack([m, curve]))
        np.testing.assert_allclose(sums[:, tc.TERMS.index(key)], out, atol=1.e-12)


def test_no_support_and_invalid_grouping():
    y = np.arange(8.).reshape(4, 2)
    h = np.array([0, 1, 0, 2])
    w = np.array([1., 2., 3., 7.])
    v, meta = tc.reduce(h, 3, h, w, y)
    np.testing.assert_array_equal(tc.lookup(v, 'curve'), 0.)
    np.testing.assert_array_equal(meta[:, 1], 1.)
    with pytest.raises(ValueError):
        tc.reduce(np.arange(4), 4, h, w, y)
    with pytest.raises(ValueError):
        tc.reduce(h, 4, h, w, y, per=np.arange(1., 5.))
    with pytest.raises(ValueError):
        tc.reduce(h, 3, h, w+.25, y)
