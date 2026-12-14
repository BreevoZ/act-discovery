import numpy as np
import pytest

from actx import tail_shape as s


def test_common_pair_matrix_and_six_contrasts():
    x = np.zeros((3, len(s.tc.TERMS), 3))
    for metric, values in [('d21', [1., 2.]), ('d32', [5., 7.]), ('curve', [4., 5.])]:
        x[:, s.tc.TERMS.index(metric)] = [3., *values]
    y = s.matrix(x)
    np.testing.assert_allclose(y, np.tile([3., 1., 5., 2., 7.], (3, 1)))
    np.testing.assert_allclose(s.six(y[:, 1:]), np.tile([1., 5., 4., 2., 7., 5.], (3, 1)))
    x[1, s.tc.TERMS.index('d21'), 0] = 2.
    with pytest.raises(AssertionError):
        s.matrix(x)


def test_identical_displacements_with_different_field_scalings():
    rng = np.random.default_rng(981)
    center = np.array([1., 2., 4., 8.])
    draws = center + rng.normal(size=(2000, 4))*.25
    meta = dict(tag='joint', cut='all', width=6)
    dest = {k: [] for k in ['sets', 'tests', 'rank']}
    s.pair_check(('a','b'), [0, 1, 2, 3], meta, center, draws, center[None], dest)
    assert dest['rank'][0]['upper_p'] > .99999
    assert abs(dest['rank'][0]['angle'] - np.degrees(np.arctan(2.))) < 1.e-6
    assert len(dest['sets']) and len(dest['tests']) == 6


def test_all_diagnostic_columns_are_available():
    for name in ['act', 'joint']:
        for cut in s.s.CUTS:
            for p in s.comparisons(name, cut, (6, 0)):
                assert set(p) <= set(s.s.FIELDS[name])
