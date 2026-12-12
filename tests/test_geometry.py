import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u
from actx.geometry import destination, vector, modes, sample, car_xy
from astropy.wcs import WCS


def test_geometry():
    rng = np.random.default_rng(402)
    ra = rng.uniform(0,360,1000)
    ra[:3] = [0.0001, 179.999, 359.9999]
    dec = rng.uniform(-82,60,1000)
    phi = rng.uniform(-np.pi,np.pi,len(ra))
    radii = rng.uniform(0,50,len(ra))
    a,d = destination(ra,dec,radii,phi)
    ref = SkyCoord(ra*u.deg,dec*u.deg).directional_offset_by((phi-np.pi/2)*u.rad,radii*u.arcmin)
    np.testing.assert_allclose(ref.separation(SkyCoord(a*u.deg,d*u.deg)).arcsec,0,atol=1e-8)
    np.testing.assert_allclose(vector(ra,dec,a,d), radii*np.exp(1j*phi),atol=1e-10)


def test_interpolation():
    iy,ix = np.mgrid[:20,:30]
    x = np.array([0.25,5.1,8.64,18.0,12.33,29.5])
    y = np.arange(6)+4.1
    image = 10*iy+ix
    for cubic in [False,True]:
        t = sample(image,x,y,cubic=cubic)
        np.testing.assert_allclose(t[1:-1],(10*y+x)[1:-1])
        np.testing.assert_allclose(t[-1],10*y[-1]+14.5)
        np.testing.assert_allclose(t,sample(image,x-30,y,cubic=cubic))
        assert np.isnan(sample(image,x,y+25,cubic=cubic)).all()


def test_wcs():
    h = dict(CTYPE1='RA---CAR', CTYPE2='DEC--CAR', CRPIX1=21601., CRPIX2=7561.,
             CRVAL1=0.,CRVAL2=0.,CDELT1=-1./120,CDELT2=1./120,NAXIS=2,NAXIS1=43200,NAXIS2=10320)
    ra=np.array([0, 250, 179.999, 180.1, 359.97])
    dec=np.array([0, -60, -29.8, 22, 3])
    np.testing.assert_allclose(car_xy(h,ra,dec),WCS(h).world_to_pixel_values(ra,dec),atol=1.e-9)


def test_modes():
    a = np.arange(128)*np.pi/64
    for m in range(1,5):
        v = 17+3*np.cos(m*(a-1.2))
        target = np.zeros(5,complex)
        target[0]=17
        target[m]=3*np.exp(1.2j*m)
        np.testing.assert_allclose(modes(v),target,atol=1e-13)
