import numpy as np
import pytest
from scipy.special import eval_legendre
from actx import racs_modes as m
from actx.geometry import vector


@pytest.fixture(scope='module')
def filters():
    return m.design()


def test_modes_are_compensated_and_supported(filters):
    q,w=np.polynomial.legendre.leggauss(128)
    x=(q+1.)/2.
    for key,mode in filters.items():
        np.testing.assert_allclose(w@mode(x),0.,atol=1.e-11)
        np.testing.assert_allclose(mode(1.),0.,atol=1.e-11)
        np.testing.assert_allclose(np.polynomial.legendre.legder(mode.c).sum(),0.,atol=1.e-10)
        np.testing.assert_allclose(w@mode(x)**2,2.,atol=1.e-10)
        lo,hi=m.BANDS[key]
        np.testing.assert_allclose(mode.energy()[lo:hi+1].sum(),mode.concentration,atol=1.e-10)
        assert mode.second<mode.concentration<=1.+1.e-7
        np.testing.assert_allclose(mode.response(17000),1.,atol=2.e-5)
        if key=='low':
            assert abs(mode.response(4000)-1.)<.003
        if key=='mid':
            assert abs(mode.response(11000)-1.)<.001
        for l in [1000,4300,9800,16780]:
            val=w@(mode(x)*eval_legendre(l,1.-m.D*x))/2.
            np.testing.assert_allclose(val,mode.transfer[l],atol=1.e-8)


def test_spherical_layout_and_discrete_normalization(filters):
    ra=np.array([0.,180.,180.0001,359.99999,72.])
    dec=np.array([-25.,-30.13,-26.,-35.,-55.])
    i,u,v,x,a=m.layout(ra,dec)
    theta=abs(vector(ra[i],dec[i],((21600.-u)/120.)%360.,(v-7559.5)/120.))
    np.testing.assert_allclose(theta,m.radius(x),atol=1.e-9)
    np.testing.assert_allclose(x,m.coordinate(m.radius(x)),atol=1.e-14)
    w=m.pixel_weights(x,a,i,len(ra),filters)
    values=17.+3.*m.profile(theta)
    for j in range(3):
        np.testing.assert_allclose(np.bincount(i,w[:,j]*values),3.,atol=1.e-9)
    with pytest.raises(ValueError):
        m.pixel_weights(x,a,i,len(ra)+1,filters)
    with pytest.raises(ValueError):
        m.layout(ra,dec-80.)


def test_invalid_geometry():
    with pytest.raises(ValueError):
        m.design(8,4)
