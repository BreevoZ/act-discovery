import numpy as np
import pytest
from astropy.coordinates import SkyCoord
import astropy.units as u
from actx import racs_pair_data as a


def test_position_angle_east_of_north_and_ra_wrap():
    p=SkyCoord([359.99999,0.,120.,216.],[-35.,-40.,-43.,-54.],unit='deg')
    q=p.directional_offset_by([90.,0.,180.,270.]*u.deg,1.2*u.arcsec)
    z=a.vector(p.ra.deg,p.dec.deg,q.ra.deg,q.dec.deg)
    np.testing.assert_allclose(z,[1.2j,1.2,-1.2,-1.2j],atol=1.e-8)


def test_major_minor_and_rotations():
    x=np.array([1.j,1.j,-1.,-.5j])
    y=np.array([.4j,1.,.3j,1.j])
    p=np.array([90.,0.,45.,0.])
    v=a.components(x,y,p)
    np.testing.assert_allclose(v['q'],[.4,0.,-.3,.5],atol=1.e-12)
    np.testing.assert_allclose(v['dot'],[.4,0.,0.,-.5],atol=1.e-12)
    np.testing.assert_allclose(a.components(x,y,p+90.)['q'],-v['q'],atol=1.e-12)
    np.testing.assert_allclose(a.components(x,y,p+45.)['q'],v['q45'],atol=1.e-12)
    for angle in [32.,-18.,90.,246.]:
        h=np.exp(1.j*np.deg2rad(angle))
        w=a.components(x*h,y*h,p+angle)
        for key in w:
            np.testing.assert_allclose(w[key],v[key],atol=1.e-12)


def test_external_median_is_componentwise_and_radius_limited():
    z=np.array([1.j,2.+4.j,3.+9.j,6.-12.j])
    i=np.array([[0,2,1,3],[0,1,2,3]])
    dist=np.array([[.1,1.,2.,3.],[1.,2.,5.1,6.]])
    v,n=a.local(z,i,dist,3,3)
    assert v[0]==2.+4.j and np.isnan(v[1])
    np.testing.assert_array_equal(n,[3,2])
    with pytest.raises(ValueError):
        a.local(z,i,dist,5,3)
