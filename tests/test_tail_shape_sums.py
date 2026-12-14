import numpy as np
import pytest
from actx import tail_shape_sums as s


def test_direct_against_ducc_at_poles_and_generic_sites():
    rng = np.random.default_rng(404)
    n = 120
    size = (n + 1)*(n + 2)//2
    alm = rng.normal(size=size) + 1j*rng.normal(size=size)
    alm[:n+1].imag = 0.
    loc = np.array([[0., 0.], [.17, 1.1], [1.1, 2.5], [2.7, 5.6], [np.pi, 1.]])
    exact = s.direct(alm, n, loc)
    rapid = s.maps.L.synth(alm, loc, n, epsilon=1.e-11)
    np.testing.assert_allclose(exact, rapid, atol=2.e-8, rtol=0.)
    with pytest.raises(ValueError):
        s.direct(alm[:-1], n, loc)


def test_sky_geometry_preserves_declination_and_wraps():
    ac, ga = s.positions(np.array([359.9]), np.array([0.]))
    lon = np.rad2deg(ac[:, 1])
    np.testing.assert_allclose(lon, (359.9+s.p.r.g.OFFSET/60.) % 360.)
    np.testing.assert_allclose(ac[:, 0], np.pi/2.)
    np.testing.assert_allclose(ga, s.p.pr.galactic(lon, np.zeros(len(lon))))


def test_nested_control_coverage():
    w = np.array([[1., -.5, -.5, 0.]])
    j = np.array([[1., -1., 0., 0.]])
    a, b, center = s.project(w, j, [0, 1, 2], [3., 1., 0.])
    np.testing.assert_equal([a.item(), b.item(), center.item()], [2.5, 2., 3.])
    with pytest.raises(ValueError):
        s.project(j, w, [0, 1], [3., 1.])


def test_original_reference_closure_without_lensing():
    # All three depth classes, two cells, and a positive constant weight per stratum.
    n = 36
    cells = np.arange(n) // 18
    w = np.tile([1., 2., 3., 1., 2., 4.], 6)
    info = dict(z=np.full(n, .51), ntile=np.tile(np.repeat([1, 2, 4], 6), 2),
                frac_tlobs_tiles=np.full(n, 1.), weight_comp=w)
    x, meta = s.reduce(np.arange(2), cells, cells, 1.+cells, info, np.ones(n, bool), w[:, None]**2)
    np.testing.assert_allclose(meta[0, :, 0], 18)
    np.testing.assert_allclose(x[0, :, s.tc.TERMS.index('curve'), 1] /
                               x[0, :, s.tc.TERMS.index('curve'), 0], 2.)
