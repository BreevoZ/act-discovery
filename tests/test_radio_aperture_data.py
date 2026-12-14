import numpy as np
import pytest
from astropy.coordinates import angular_separation
from actx import radio_aperture_data as p


def test_native_centers_spherical_radius_and_constant_rejection():
    ra=np.array([0.,.00021,359.996,179.9999,180.0001,87.828])
    dec=np.array([-34.5,0.,15.,2.,21.,-7.])
    i,x,y,k,w=p.layout(ra,dec)
    assert ((x>=0)&(x<43200)).all()
    assert (x==0).any() and (x==43199).any()
    fields=[np.ones(len(i)),0.*x+3.,np.sin(x)+.001*y]
    out=p.measure(len(ra),i,k,w,fields)
    np.testing.assert_allclose(out[:,0],1.,atol=1.e-12)
    np.testing.assert_allclose(out[:,1],3.,atol=1.e-12)
    for j in range(len(ra)):
        u,v=np.meshgrid(np.arange(-14,15)+round(21600.-120.*ra[j]),
                        np.arange(-14,15)+round(7559.5+120.*dec[j]))
        u=u%43200
        a,b=(21600.-u)/120.,(v-7559.5)/120.
        dist=np.rad2deg(angular_separation(*[np.deg2rad(t) for t in (ra[j],dec[j],a,b)]))*60.
        sel=dist<=p.EDGE[-1]
        np.testing.assert_equal(x[i==j],u[sel])
        np.testing.assert_equal(y[i==j],v[sel])
        np.testing.assert_equal(k[i==j],np.searchsorted(p.EDGE,dist[sel]))
        for l,r in enumerate(p.RADII):
            for m,t in enumerate([dist<=r,(dist>r)&(dist<=np.sqrt(2.)*r)]):
                expected=np.average(np.sin(u[t])+.001*v[t],weights=np.cos(np.deg2rad(b[t])))
                assert np.isclose(out[j,2,l,m],expected,rtol=0.,atol=1.e-11)


def test_off_footprint_and_empty_rejected():
    with pytest.raises(ValueError):
        p.layout(np.array([1.]),np.array([60.]))
    with pytest.raises(ArithmeticError):
        p.measure(1,np.array([0]),np.array([0]),np.ones(1),[np.ones(1)])
