import numpy as np
from actx import bearing_sign as s
from test_bearing_model import fake


def test_fixed_and_refit():
    data,sep=fake()
    reg=s.regional(data,sep)
    x,y,a=s.maps(reg,np.eye(len(sep)),True)
    base=s.b.baseline(data)
    np.testing.assert_allclose(x.sum(axis=0),base[0][...,2],atol=2.e-13)
    np.testing.assert_allclose(y.sum(axis=0),base[2][...,2],atol=2.e-13)
    np.testing.assert_allclose(a.sum(axis=0),s.b.angular(data,sep)[0][...,2],atol=2.e-13)
    w=np.random.default_rng(9234).exponential(size=(12,len(sep)))
    x,y,a=s.maps(reg,w,False)
    np.testing.assert_allclose(s.m.fits(data[0],w)-s.m.fits(data[1],w),y,atol=2.e-13)
    np.testing.assert_allclose(a.sum(axis=1),x,atol=2.e-13)


def test_signs():
    z=np.array([[1.,2.,3.,4.],[1.,1.,2.,0.]]).T
    z/=np.linalg.norm(z,axis=0)
    p,adj,meta=s.probabilities(z,z.sum(axis=0),0)
    np.testing.assert_allclose(p,[.125,.25])
    assert (adj>=p).all() and meta['draws']==8
