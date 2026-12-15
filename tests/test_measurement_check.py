"""Independent checks for the public tables, including deliberate data errors."""
import numpy as np
import pytest

from actx import lrg_cells as export
from actx import measurement_check as audit


def test_merge_depth_after_normalizing():
    levels = np.array([22004, 22005])
    data = np.zeros((2, 2, 2, 8, 8, 7))
    # Two depth groups in a single SGC cell, with one LRG apiece.
    data[:, 0, 1, 0, :2, 0] = 1.
    data[:, 0, 1, 0, :2, 1] = [[2., 2.], [3., 3.]]
    data[:, 0, 1, 0, 3, :2] = [[4., 8.], [1., 3.]]
    rows = list(export.records(levels, data))
    assert len(rows) == 6 and rows[0]["cell"] == 11002
    assert rows[0]["equal_sum"] == rows[0]["local_sum"] == 5000.
    assert rows[0]["catalogue_weight"] == 5. and rows[0]["catalogue_sum"] == 11000.
    assert rows[1]["n"] == 0 and rows[1]["population"] == "random"
    with pytest.raises(ValueError, match="one cap"):
        list(export.records(levels, data + data[:, :, ::-1]))


def test_ratio_requires_nonzero_denominator():
    trials = np.array([[1., 4.], [2., 4.1], [3., 3.9]])
    with pytest.raises(ValueError, match="bounded"):
        audit.fieller(.5, 4., trials)
    lo, hi = audit.fieller(10., 4., trials)
    assert lo < .4 < hi


def test_detection_of_bad_sums(monkeypatch):
    original = audit.read

    def wrong_total(name):
        df = original(name)
        if name == "lrg_parent_cells":
            df.loc[0, "catalogue_sum"] += 1.e3
        return df

    monkeypatch.setattr(audit, "read", wrong_total)
    with pytest.raises(AssertionError):
        audit.lrg_data()


def test_keep_pairing_across_populations():
    cells, x = audit.lrg_data()
    # A common field offset changes all galaxy and random means by the same amount.
    shift = 12.5
    y = x.copy()
    y[..., 2:4] += shift*y[..., :1]
    y[..., 5] += shift*y[..., 4]
    before, after = audit.lrg_means(x.sum(axis=0)), audit.lrg_means(y.sum(axis=0))
    for left, right in zip(before, after, strict=True):
        np.testing.assert_allclose(left, right)
    assert len(cells) == 246


def test_public_inference():
    levels = audit.weights()
    assert [round(x, 2) for x in levels[0]] == [20.50, 30.82, 33.07]
    rows = audit.radio()
    assert len(rows) == 96
    assert len(audit.filters()) == 376
