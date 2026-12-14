import numpy as np
from actx import racs_transfer as h


def test_prediction_comparison_is_direct_squared_error():
    rng=np.random.default_rng(50100)
    z=rng.normal(size=(21,200,3))
    a=np.swapaxes(z,1,2)@z/200.
    beta=rng.normal(size=(21,2))
    v=h.risk(a,beta)
    error=z[:,:,1:]-z[:,:,:1]*beta[:,None,:]
    np.testing.assert_allclose(v['mse0']-v['improvement'],(error**2).mean(axis=1))
    fixed=np.array([-.05,.2])
    v=h.risk(a,fixed)
    error=z[:,:,1:]-z[:,:,:1]*fixed
    np.testing.assert_allclose(v['fraction'],1.-(error**2).mean(axis=1)/v['mse0'])


def test_overcorrection_yields_negative_benefit():
    rng=np.random.default_rng(88888)
    n=2400
    ra=rng.uniform(0.,360.,n)
    dec=rng.uniform(-55.,-48.,n)
    q,w,j=h.h.template(ra,dec)
    u=rng.normal(size=n)
    strata=h.s.region(ra)*1000+np.floor((dec+60.)*2.)
    x=np.column_stack([q,w,u,u**2])
    y=np.column_stack([-.012*q-.05*w+u+.01*strata,.3*q+w-2.*u+u*u])
    z=h.b.Table(ra,dec,j,strata,x,y,h.b.KEYS)
    a=h.cross(z,np.ones(n,bool))
    v=h.risk(a,np.array([-.05,.3]))
    np.testing.assert_allclose(v['estimate'],[-.012,.3],atol=1.e-10)
    assert v['fraction'][0]<0.
    np.testing.assert_allclose(v['fraction'][1],1.)
