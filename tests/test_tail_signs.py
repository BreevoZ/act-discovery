import numpy as np
import pytest
from actx import tail_signs as s


def test_recentered_signs_match_individual_blocks():
    rng = np.random.default_rng(347)
    h = rng.normal(size=(20, 4))
    w = np.arange(1., 21.)
    w /= w.sum()
    signs = 2*rng.integers(2, size=(53, len(h))) - 1
    draw, cov = s.recentered(w, h, signs)
    for j, row in enumerate(signs):
        unit = row[:, None]*h
        y = unit.sum(axis=0)
        centered = unit - w[:, None]*y
        np.testing.assert_allclose(y, draw[j])
        np.testing.assert_allclose(centered.T @ centered * (20./19.), cov[j], atol=1.e-12)
    with pytest.raises(ValueError):
        s.recentered(w, h, signs*.9)


def test_nearest_proportional_means_and_sizes():
    rng = np.random.default_rng(6)
    x = rng.normal(size=(30, 15))
    x[:, ::5] = rng.uniform(.125, 1., size=(30, 3))
    x[:3] = 0.
    w, obs, h = s.influences(x)
    assert len(w) == 27
    y, _, stats = s.common(obs, h.T@h)
    np.testing.assert_allclose(np.linalg.det(y.reshape(2, 2)), 0., atol=1.e-12)
    assert stats['minimum'] >= 0.
    rows = []
    s.experiment(w, obs, h, True, {}, rows, reps=320)
    for entry in rows:
        assert entry['fixed'] >= entry['rejection']
        assert entry['lost'] == 0
