import numpy as np
import pytest
from actx import act_filter_native as a


def test_dual_recovery_and_flux_derivative():
    ra=np.array([0.,180.002,359.9,12.12])
    dec=np.array([-40.,-54.999,-26.25,-32.987])
    col,row,r,area=a.layout(ra,dec)
    w,g,d,e,c=a.kernels(r,area)
    assert (col>=0).all() and (row>=0).all() and e.max()<1.e-12
    target=np.array([1.,-4.,.5,1.2,2.,324.])
    v=(w@(a.basis(r)@target)[...,None])[:,:,0]
    np.testing.assert_allclose(v[:,:a.K],np.tile(target[:-1],(4,1)),atol=1.e-11)
    def response(s):
        inp=np.exp(-2.*s-.5*(r/a.SIGMA)**2*np.exp(-2.*s))
        return (w@inp[...,None])[:,:,0]
    deriv=(response(1.e-5)-response(-1.e-5))/2.e-5
    np.testing.assert_allclose(deriv,np.c_[np.tile([0.,1.,0.,0.,0.],(4,1)),d],atol=2.e-9)
    assert g.min()>0. and c.max()<1.e4 and (d<0.).all()
    assert not np.any(w.transpose(0,2,1)[r>a.CAP])


def test_native_bounds():
    with pytest.raises(ValueError):
        a.layout(np.array([100.]),np.array([60.]))
    with pytest.raises(ValueError):
        a.kernels(np.full((2,50),4.),np.ones((2,50)))
