import numpy as np
from actx import racs_spt as h


def test_ra_wrap_and_control_membership():
    ra=np.array([0.,99.9,100.,301.,305.,359.])
    dec=np.array([-55.,-52.,-45.,-45.,-45.,-41.])
    np.testing.assert_equal(h.u.window(ra,dec),[True,True,False,False,True,False])
    z=np.array([[1,1,1,0,0],[0,0,1,0,1]],bool)
    valid=np.array([[1,0,1,0,1],[1,0,1,1,1]],bool)
    a,b,g=h.u.average(z,valid)
    np.testing.assert_allclose(g,[.5,-2./3.])
    np.testing.assert_array_equal(a,[1.,0.])


def test_two_slope_deletion_algebra():
    rng=np.random.default_rng(86316)
    x=rng.normal(size=(500,4))
    x[:,0]=abs(x[:,1])
    cell=rng.integers(0,8,len(x))
    y=x@np.array([.04,-.02,.1,.3])+cell
    _,z=h.fit(x,y[:,None],cell,rng.integers(0,12,len(x)))
    np.testing.assert_allclose(z['up'],.02,atol=1.e-10)
    np.testing.assert_allclose(z['down'],.06,atol=1.e-10)
