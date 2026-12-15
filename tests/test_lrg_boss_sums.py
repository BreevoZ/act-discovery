import numpy as np
import pandas as pd
import pytest

from actx import lrg_boss_sums as b


def sample():
    return pd.DataFrame(dict(
        ra=[31.1] * 7, dec=[2.] * 7, cap=[0, 0, 0, 0, 0, 1, 1],
        distance=[1., 1., 0., 2., 7.1, 0., 9.], paired=[True, True, False, False, True, False, True],
        z=[.51, .53, .54, .61, .55, .51, .52], sector=[7, 7, 7, 7, 8, 7, 7],
        cp=[1., 2., 3., 4., 1., 2., 5.], weight=np.arange(1., 8.), base=np.ones(7)))


def test_positions_and_nearest():
    x, y = b.positions(np.array([0., 359.999, 180.]), np.array([-34.5, 1., 22.9]))
    assert x[1] > 359. and x[5] < 1.
    np.testing.assert_allclose(b.nearest(x, y, x[::3], y[::3]).reshape(-1, 3),
                               np.tile([0., 12., 12.], (3, 1)), rtol=0., atol=1.e-9)
    np.testing.assert_allclose(b.nearest(x, y, x, y), 0., atol=1.e-12)


def test_sector_and_offset_invariance():
    q = sample()
    fields = np.arange(28.).reshape(7, 4)
    group = q.cap.values
    v, c = b.totals(group, 2, q, fields)
    np.testing.assert_array_equal(c[:, :3], [[3, 2, 3], [1, 0, 2]])
    np.testing.assert_allclose(v[:, :, 0], np.tile([[5.], [2.]], (1, len(b.MODES))))
    expected = (-.5*fields[0] + .5*fields[2])
    np.testing.assert_allclose(v[0, 1, 1:5] - v[0, 0, 1:5], expected)
    assert v[0, 1, 1] != v[0, 3, 1]
    shifted = b.totals(group, 2, q, fields + np.arange(4)[None] + 20.*q.sector.values[:, None])[0]
    use = [1, 2, 4, 5]
    np.testing.assert_allclose(shifted[:, use, 1:5] - shifted[:, :1, 1:5],
                               v[:, use, 1:5] - v[:, :1, 1:5], atol=1.e-11)
    q.loc[2, "cp"] = 0.
    with pytest.raises(ValueError):
        b.totals(group, 2, q, fields)


def test_paired_covariation():
    q = sample()
    rng = np.random.default_rng(546)
    values = rng.normal(size=(len(q), 3, 4))
    data = b.assemble(q, values)
    f = data["values"]
    np.testing.assert_allclose(f[:, :, 0, 0], [[5, 4, 3, 3, 3, 1], [2, 1, 1, 1, 1, 1]])
    np.testing.assert_allclose(f[:, 4, :, 1:5], f[:, 2, :, 1:5] - f[:, 3, :, 1:5])
    # The unmatched triplet with the largest CP is a singleton in its cap.
    np.testing.assert_allclose(f[1, 4, 1], f[1, 4, 0])
    # Renormalize after exclusions rather than carrying over the three-site mean.
    diff = values[:, 0] - values[:, 1:].mean(axis=1)
    np.testing.assert_allclose(f[0, 4, 1, 1:5] - f[0, 4, 0, 1:5], (diff[1]-diff[0])/3.)
    alt = b.assemble(q, values + rng.normal(size=(len(q), 1, 4)))["values"]
    np.testing.assert_allclose(f[:, 4], alt[:, 4], atol=1.e-13)
