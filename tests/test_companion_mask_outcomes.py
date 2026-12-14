import numpy as np
import pandas as pd
import pytest
from actx import companion_mask_outcomes as m


def test_control_distances_associations_and_radius_rounding():
    q=pd.DataFrame(dict(ra=[.001,359.97,177.9],dec=[-34.,-31.,6.]))
    on=m.positions(q,0)
    ra,dec=m.o.geo.destination(*on,np.array([39.9997,40.0001,62.])/60.,0.)
    r,d=m.positions(q,3)
    u,v=m.o.geo.destination(r,d,np.array([12.,18.,21.])/60.,np.pi/2.)
    ref=np.r_[ra,u],np.r_[dec,v],np.arange(6)+3,np.arange(6)%4+1
    for j in range(1,m.SLOTS):
        np.testing.assert_allclose(abs(m.o.geo.vector(*on,*m.positions(q,j))),12.,atol=1.e-8)
    g=m.identify(q,'required',ref,False)
    np.testing.assert_equal(g['required'][:,0],[40000,40001,65535])
    np.testing.assert_equal(g['required_id'],[3,4,-1])
    np.testing.assert_equal(g['kind'][:,0],[1,2,0])
    np.testing.assert_equal(g['kind'][:,3],[4,1,2])
    assert (g['required'][:,1:3]==65535).all()
    z=m.identify(q,'nvss',ref,False)
    f=np.where(g['kind']>0,5,0)
    m.check(dict(**g,**z,mask=f))
    with pytest.raises(ArithmeticError):
        m.check(dict(**g,**z,mask=f&1))


def test_rounding_longitude_wrap_on_native_mask():
    h=dict(NAXIS1=43200,CDELT1=-1/120.,CDELT2=1/120.,CRPIX1=21601.,CRPIX2=2.,
           CRVAL1=0.,CRVAL2=0.,CTYPE1='RA---CAR',CTYPE2='DEC--CAR')
    img=np.full((3,43200),128)
    img[1,0]=129
    q=m.pixel(img,h,np.array([180.,179.9999,180.0001,180.006]),np.zeros(4))
    np.testing.assert_equal(q,[1,1,1,0])
