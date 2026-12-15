import numpy as np
import pytest

from actx import lrg_example


def test_example_selection_uses_catalogue_only():
    n = 6
    s = {k: np.ones(n, bool) for k in ("one", "radio", "no_public_spec")}
    s.update(tag=np.array([0, 2, 0, 1, 1, 1]), dz=np.array([0, 2, 2, 2, 2, 2]),
             n_orbit=np.array([16, 16, 16, 15, 16, 16]), comp=np.full(n, 3),
             score=np.array([10., 9., 5., 8., 6., 6.]), r=np.full(n, 1.5))
    assert lrg_example.example(s) == (4, 3)
    s["one"][4] = False
    assert lrg_example.example(s) == (5, 2)
    s["comp"][:] = 1
    assert lrg_example.example(s) == (None, 0)


def test_area_weighted_aperture_and_bad_pixels():
    positions = np.array([1., 2.1, 2.11, 2.6, 3.5])
    ok = np.ones(5, bool)
    value = np.array([1., 2., -1., 2., 4.])
    dec = np.array([0., 60., 60., 0., -20.])
    diff, measured, zone, _ = lrg_example.contrast(positions, dec, value, ok)
    np.testing.assert_allclose(diff, value-1.)
    assert np.isclose(measured, 1./3.)
    np.testing.assert_array_equal(zone, [1, 1, -1, -1, 0])
    ok[2] = False
    with pytest.raises(ValueError):
        lrg_example.contrast(positions, dec, value, ok)
