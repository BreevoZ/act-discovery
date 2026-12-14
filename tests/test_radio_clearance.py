import numpy as np
import pytest
from astropy.coordinates import SkyCoord

from actx import radio_clearance as z, cap_mask


def test_periodic_native_with_partial_tile_and_edges():
    rng = np.random.default_rng(817)
    ny, nx = 61, 14400
    step = 360. / nx
    image = np.ones((ny, nx), np.uint8)
    image[31, [0, nx - 1, 1]] = 0
    image[rng.integers(0, ny, 1200), rng.integers(0, nx, 1200)] = 0
    hdr = dict(NAXIS1=nx, NAXIS2=ny, CTYPE1='RA---CAR', CTYPE2='DEC--CAR',
               CRVAL1=0., CRVAL2=0., CRPIX1=1., CRPIX2=31., CDELT2=step, CDELT1=-step)
    f = z.Mask(hdr, cap_mask.prefix(image, .99))
    ra = np.r_[rng.uniform(0., 360., 8000), .002, 359.998, 0.]
    dec = np.r_[rng.uniform(-1., 1., 8000), .001, .001, .001]
    for r in [3.7, 16.]:
        ok = f.query(ra, dec, r, 2)
        np.testing.assert_array_equal(ok, z.pc.caps(f.prefix, hdr, ra, dec, r))
        np.testing.assert_array_equal(ok, f.query(ra, dec, r, 1))
        assert 0 < ok.sum() < len(ok) and not ok[-3:].any()
        assert f.compare(ra, dec, r, ok) > 100
    with pytest.raises(ArithmeticError):
        f.query(ra, dec, 3., 10)


def test_offsets_are_inverses_and_exact_across_wrap():
    ra, dec = np.array([.05, 359.99, 180., 0.]), np.array([0., -34.49, 22.9, 1.])
    x, y = z.parallel(ra, dec, 12., 1)
    a, b = z.parallel(x, y, 12., -1)
    np.testing.assert_allclose(abs(z.geo.vector(ra, dec, a, b)), 0., atol=1.e-10)
    np.testing.assert_allclose(abs(z.geo.vector(ra, dec, x, y)), 12., atol=1.e-10)
    with pytest.raises(ValueError):
        z.parallel(ra, dec, 12., 0)


def test_coverage_and_nearest():
    rng = np.random.default_rng(14)
    x, y = rng.uniform(0., 360., 10000), rng.uniform(-39., 25., 10000)
    exact = SkyCoord(x, y, unit='deg').galactic.b.deg
    np.testing.assert_equal(z.inside(x, y), (y < 23.) & (y >= -34.5) & (abs(exact) > 20.))
    near = z.Nearby([359.99, 0., 180.], [.0, 2., 0.])
    v = near.angles(np.array([.01, 180., 90.]), np.zeros(3), 3.)
    np.testing.assert_allclose(v, [1.2, 0., np.inf], atol=1.e-10)
