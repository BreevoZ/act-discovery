import numpy as np
import pytest
from actx import act_filter_band_kernel as b


def test_center_limit_moments_and_exact_area():
    for limit in [3000,11000,17000,50000]:
        vec=b.radial(np.array([0.]),limit)[0]
        z=.5*(b.SIG*limit)**2
        np.testing.assert_allclose(vec,[1.-np.exp(-z),2.*((z+1.)*np.exp(-z)-1.)],atol=4.e-13)
    x=np.array([0.,.8,.85,.90,1.,1.1])
    y=b.taper(x,.2)
    assert y[0]==y[1]==1. and np.all(np.diff(y)<=0.) and abs(y[3]-.5)<1.e-12 and y[-1]==0.
    with pytest.raises(ValueError):
        b.taper(x,1.2)


def test_bandlimited_native_response():
    a=b.a
    _,_,r,area=a.layout(np.array([180.,.003]),np.array([-40.3,-25.2]))
    w,_,d,*_=a.kernels(r,area)
    mat=b.moments(w,r)@b.representation(b.TOP)
    for j,(L,roll) in enumerate(b.TOP):
        np.testing.assert_allclose(mat[:,:,2*j:2*j+2],w@b.radial(r,L,roll),atol=2.e-11,rtol=0.)
    np.testing.assert_allclose(mat[:,a.K:,-2],1.,atol=1.e-11)
    np.testing.assert_allclose(mat[:,a.K:,-1],d,atol=1.e-11)
