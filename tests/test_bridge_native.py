import numpy as np
from actx.geometry import ARCMIN
from actx.bridge_mock import grid,contrast
from actx.two_center import evaluate
from actx.bridge_native import native
from actx.bridge_pairs import midpoints


def test_midpoint():
    ra,dec,sep,phi=midpoints(359.9,0.,.1,0.)
    np.testing.assert_allclose([min(ra,360-ra),dec,sep,abs(phi)],[0.,0.,12.,np.pi],atol=1e-10)


import pytest


@pytest.mark.parametrize('axis',[True,False])
def test_native_matches_numpy(axis):
    rng=np.random.default_rng(7160)
    hdr=dict(CTYPE1='RA---CAR',CTYPE2='DEC--CAR',CRVAL1=0.,CRVAL2=0.,
             CRPIX1=1.,CRPIX2=101.,CDELT1=-1/120,CDELT2=1/120,NAXIS1=43200,NAXIS2=201)
    im=rng.normal(size=(201,43200)).astype('>f4')
    ra=rng.uniform(-.1,.1,6)
    dec=rng.uniform(-.25,.25,6)
    phi=rng.uniform(0.,2*np.pi,6)
    sep=rng.uniform(8,26,6)
    for factor in [1.,1.5,2.]:
        result=native(ra,dec,sep,phi,factor,im,hdr,2,axis=axis)
        for i,r in enumerate(ra):
            x,y,s,a,ix=grid(r,dec[i],sep[i],phi[i],factor,hdr)
            c=sep[i]*ARCMIN/2
            h=2*np.sin(factor*c/2)
            for j in [1,2,3]:
                k=evaluate(s,x*x,h*h,(h/(2*np.tan(c)))**2,j,axis=axis)
                v=im[ix].astype(float)
                got=result[i,j-1]
                np.testing.assert_allclose(got[:2],[contrast(k,a,v),contrast(k*y,a,v)],atol=1.e-11)
                np.testing.assert_allclose(got[2]-got[3],got[0],atol=1.e-13)
