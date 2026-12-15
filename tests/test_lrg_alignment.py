import numpy as np
import pytest

from actx import lrg_alignment as q


def test_exact_difference_with_crowded_stratum():
    # All seven sites lie in the same stratum, the first two are included only in the larger sample.
    c = np.array([5., 3., 1., 1., 3., 2., 1.])
    f = np.arange(len(c))**2
    arrays = np.zeros((1,2,2,2,2))
    for j, start in enumerate([0,2]):
        sub = c[start:]
        arrays[0, :, j, :, 0] = len(sub)
        arrays[0, 0, j, :, 1] = (f[start:].sum(), (f[start:] * sub/sub.mean()).sum())
    inside = np.array([[[np.dot(c[:2]/c.mean()-1., f[:2])], [0.]]])
    ans = q.partition(arrays, inside)
    direct = np.dot(c/c.mean()-1., f)/len(c)-np.dot(c[2:]/c[2:].mean()-1., f[2:])/5.
    np.testing.assert_allclose(ans[0, 2, 2, 0], direct)
    residual = np.dot(c[2:]/c.mean()-c[2:]/c[2:].mean(), f[2:])/len(c)
    np.testing.assert_allclose(ans[0, 0, 4, 0], residual)
    np.testing.assert_allclose(ans[0, 2, 3:, 0].sum(), direct)


def test_joint_profile_matches_primary():
    rng = np.random.default_rng(14382)
    field = rng.normal(size=(11,2,3,4,7,2,5))
    both = rng.uniform(1., 8., size=(11,2,2,2,5))
    nums = q.categories(field, both)
    out = q.all_cells(field, both[:, :, 0, 0, 0])
    expected = np.column_stack([out[:, 2, 0, i, 0, 1, :2] for i in [0,4]])
    np.testing.assert_allclose(q.primary(nums), expected)
    np.testing.assert_allclose(out[:, :, -1, -1], out[:, :, :-1, :-2].sum(axis=(2,3)))
    with pytest.raises(ValueError):
        q.all_cells(field,np.zeros((11,2)))
