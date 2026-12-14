import numpy as np
import pytest

from actx import radio_populations_sums as p


def test_map_truncation_distinct_from_bad_pixels():
    y = np.array([31.99, 32., 33., 66., 67., 67.01])
    expected = np.array([False, True, True, True, True, False])
    np.testing.assert_array_equal(p.whole_cap(y, 100, 16., 1./120.), expected)


def test_absent_and_marked_sites():
    r = np.array([np.inf, 144., 144.0001, 10., 10., 21.])
    i = np.array([-1, 0, -1, 1, 1, 2])
    num = np.array([0, 2, 0, 1, 2, 3])
    cat = dict(flux=np.array([6., 10., 22.]))
    np.testing.assert_array_equal(p.grouping(r, i, num, cat), [80, 75, 80, 12, 13, 39])
    with pytest.raises(ValueError):
        p.grouping(np.zeros_like(r), i, num, cat)


def test_overlap_excludes_exact_redshift_endpoints_and_unseen_levels():
    levels = np.array([258, 273, 726])
    group = np.array([258, 258, 258, 273, 273, 22, 258])
    z = np.array([.8, .8001, .85, 1.049999, 1.05, .9, .61])
    code = p.key(group, z, np.full(7, 80))
    data = dict(group=code, sums=np.ones((7, 9)))
    all_rows = p.align([data], levels)
    split = p.align([data], levels, split=True)
    single = p.align([data], levels, overlap=True)
    np.testing.assert_array_equal(split.sum(axis=1, keepdims=True), single)
    np.testing.assert_array_equal(split.sum(axis=(0, 2))[:, 0], [1, 1, 0, 0, 1])
    assert all_rows[..., 0].sum() == 6
    np.testing.assert_array_equal(2 * all_rows, p.align([data, data], levels))
