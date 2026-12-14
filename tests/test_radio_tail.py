import numpy as np
import pytest
from actx import radio_tail as m


def samples():
    h = np.repeat([0, 1, 2, 3], [6, 3, 3, 2])
    w = np.array([1., 2., 3., 1., 2., 4., 1., 2., 3., 1., 3., 5., 5., 5.])
    x = np.column_stack([w**2, w + 2.*h])
    q = np.array([1.25, .25, 2., 3.])
    return h, w, x, q


def test_unordered_pairs_close_without_a_chosen_baseline():
    h, w, x, per = samples()
    n, y = m.collapse(h, w, x)
    total = np.zeros((4, 2))
    mass = np.zeros(4)
    for a, b, idx, u, d in m.pairwise(n, y, per):
        assert b > a
        total[idx] += d
        mass[idx] += u
    expected = m.v.reduce(h, (per[h]*(m.c.normalize(h, w) - 1.))[:, None]*x, 4)
    np.testing.assert_allclose(total, expected)
    for i in range(4):
        selected = w[h == i]
        truth = abs(selected[None] - selected[:, None]).sum() * .5*per[i] / selected.sum()
        np.testing.assert_allclose(mass[i], truth)
    offset = np.array([3., 7., -10., 2.])
    diff = m.collapse(h, w, x + offset[h, None])[1]
    check = np.zeros_like(total)
    for _, _, idx, _, d in m.pairwise(n, diff, per):
        check[idx] += d
    np.testing.assert_allclose(check, total)


def test_remove_weights_and_clip():
    h, w, x, per = samples()
    n, y = m.collapse(h, w, x)
    for key, wt, dy, count in m.exclusions(n, y, per, 2):
        for j in range(len(n)):
            i = (h == j) & ((w <= 2.) | (key == 'clip2'))
            assert count[j] == i.sum()
            if not i.any():
                assert wt[j] == 0.
                np.testing.assert_allclose(dy[j], 0.)
                continue
            change = np.average(x[i], axis=0, weights=w[i].clip(max=2.)) - x[i].mean(axis=0)
            mass = (n[j].sum() if key == 'restore2' else i.sum())*per[j]
            assert wt[j] == mass
            np.testing.assert_allclose(change*mass, dy[j], atol=1.e-14)


def test_common_support_curvature_and_pool():
    h, w, x, per = samples()
    n, y = m.collapse(h, w, x)
    _, q, means = m.common(n, y, per, 3, False)
    np.testing.assert_allclose(q, [1.25*1.5, .25, 0., 0.])
    curve = means[:, 2] - 2.*means[:, 1] + means[:, 0]
    np.testing.assert_allclose(curve[q > 0.], [[2., 0.], [2., 0.]])
    _, _, pool = m.common(n, y, per, 4, True)
    np.testing.assert_allclose(pool[2, 3, 0], 25.)
    with pytest.raises(ValueError):
        m.common(n, y, per, 8, True)
    with pytest.raises(ValueError):
        m.collapse(h, w+.1, x)
