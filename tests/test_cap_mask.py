import numpy as np
from actx.cap_mask import prefix,caps
from actx.geometry import ARCMIN


def test_polar_and_wrap():
    rng=np.random.default_rng(1582)
    im=(rng.uniform(size=(341,720))>.002).astype(float)
    h=dict(CTYPE1='RA---CAR',CTYPE2='DEC--CAR',CRVAL1=0.,CRVAL2=0.,
           CRPIX1=1.,CRPIX2=171.,CDELT1=-.5,CDELT2=.5,NAXIS1=im.shape[1])
    u=rng.uniform(-10,10,160)
    v=rng.uniform(-84,84,len(u))
    r=rng.uniform(30,490,len(u))
    valid=caps(prefix(im,.99),h,u,v,r)
    j,i=np.where(im<.99)
    d=np.deg2rad(v[:,None])
    dec=np.deg2rad((j-170)*.5)
    dot=np.sin(dec)*np.sin(d)+np.cos(dec)*np.cos(d)*np.cos(np.deg2rad(u[:,None]+.5*i))
    expected=(np.arccos(dot).min(axis=1)>r*ARCMIN)&(abs(v)+r/60<=85)
    np.testing.assert_array_equal(valid,expected)
