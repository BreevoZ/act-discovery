import numpy as np
from scipy.integrate import quad
from actx.velocity_aperture import integrate,ARCMIN,radii_in_radians
from actx.geometry import car_xy


def header():
    return dict(CTYPE1='RA---CAR',CTYPE2='DEC--CAR',CRVAL1=0.,CRVAL2=0.,
                CRPIX1=1.,CRPIX2=41.,CDELT1=-.5/60.,CDELT2=.5/60.,
                NAXIS1=43200,NAXIS2=81)


def test_flux_and_wrap():
    hdr=header()
    h=np.ones((81,43200),dtype='>f4')
    x=h*0.
    x=x.astype('>f4')
    x[40,0]=1.
    ra=np.array([0.,.0002,359.9998])
    dec=np.zeros(len(ra))
    r=np.array([1.5,2.1,6.])
    phot,err=integrate(hdr,[h,x],ra,dec,radii=r,ng=32,workers=1)
    np.testing.assert_allclose(phot[...,0],0.,atol=2.e-12)
    assert err.max()<2.e-6
    # The central pixel is wholly in the disk at all three centers.
    pixel=(.5*ARCMIN)*2.*np.sin(.25*ARCMIN)
    truth=pixel/(4.*np.pi*np.sin(.5*r*ARCMIN)**2)
    np.testing.assert_allclose(phot[...,1],np.tile(truth,(3,1)),rtol=2.e-6)


def test_spherical_zone_and_pixel_boundary():
    hdr=header()
    hdr['CRPIX2']-=60.*120.
    image=np.zeros((81,43200),dtype='>f4')
    image[41:]=1.
    dec=np.array([60.0004])
    ra=np.array([359.9997])
    r=np.array([2.1])
    phot,_=integrate(hdr,[image],ra,dec,radii=r,ng=48)
    # Independent latitude integration of the part of the disk intersecting a step in T.
    _,y=car_xy(hdr,ra,dec)
    d=np.deg2rad(dec[0])
    lower=(40.5-y[0])*.5*ARCMIN
    u,v=radii_in_radians(r)
    def flux(radius):
        def width(delta):
            arg=(np.cos(radius)-np.sin(d)*np.sin(d+delta))/(np.cos(d)*np.cos(d+delta))
            return 2.*np.arccos(np.clip(arg,-1.,1.))*np.cos(d+delta)
        return quad(width,lower,radius,epsabs=1.e-14)[0]
    expected=(2.*flux(u)-flux(v))/(4.*np.pi*np.sin(.5*u)**2)
    np.testing.assert_allclose(phot[0,0,0],expected,atol=2.e-6)

