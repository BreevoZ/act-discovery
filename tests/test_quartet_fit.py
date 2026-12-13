import numpy as np
import pytest
from actx import quartet_fit as f


def synthetic():
    rng=np.random.default_rng(87751)
    m=654
    area=rng.integers(0,14,m)
    k=rng.integers(0,4,m)
    strata=np.c_[area,k]
    u=rng.normal(size=(m,3))
    w=rng.uniform(.05,1.,m)**2
    a=rng.normal(size=m)+u[:,2]+.1*area
    b=rng.normal(size=m)
    y=np.c_[.47*a+k+2.*u[:,2]+area*k,.1*b+.4*a+u[:,0]+k+rng.normal(size=m)]
    return strata,w,u,np.c_[a,b],y


def normal(s,w,u,x,y):
    return f.moments(s,w,u,x,y,['c0','c1','c2'],['a','b'],['injected','free'])


def direct(s,w,u,x,y,ix=0):
    _,g=np.unique(s,axis=0,return_inverse=True)
    design=np.c_[np.eye(g.max()+1)[g],u,x[:,ix]]
    return np.linalg.lstsq(design*np.sqrt(w[:,None]),y*np.sqrt(w[:,None]),rcond=1.e-12)[0][-1]


def test_multivariate_regional_fit_and_derivative():
    s,w,u,x,y=synthetic()
    h=normal(s,w,u,x,y)
    fit,z,lev,metrics=h.solve('a')
    assert abs(fit.value[0]-.47)<1.e-10
    np.testing.assert_allclose(fit.value,direct(s,w,u,x,y))
    np.testing.assert_allclose(z.sum(axis=0),fit.value*metrics['ss']/np.sqrt(h.gram[:,3,3].sum()))
    assert lev.min()>0
    for j,b in enumerate(fit.block):
        sel=s[:,0]!=b
        np.testing.assert_allclose(fit.deleted[j],direct(s[sel],w[sel],u[sel],x[sel],y[sel]))
        diff=[direct(s,w*(1.+i*(~sel)),u,x,y) for i in [1.e-4,-1.e-4]]
        np.testing.assert_allclose((diff[0]-diff[1])/2.e-4,fit.score[j],atol=1.e-9)
    fit2=h.solve('b',False)[0]
    np.testing.assert_allclose(fit2.value,direct(s,w,u[:,:0],x,y,1))


def test_zero_and_aliased_features_and_singletons():
    s,w,u,x,y=synthetic()
    u[:,0]=2.*u[:,2]
    h=normal(s,w,u,x,y)
    assert len(h.controls)==2
    np.testing.assert_allclose(h.solve('a')[0].value,direct(s,w,u,x,y))
    with pytest.raises(f.Sparse):
        normal(s,w,u,np.zeros_like(x),y).solve('a')
    with pytest.raises(f.Sparse):
        normal(np.c_[s,np.arange(len(w))],w,u,x,y)


def test_weighted_location_and_refit():
    s,w,_,x,_=synthetic()
    e,n,m=f.location(s[:,0],w,x,['a','b'])
    np.testing.assert_allclose(e.value,np.average(x,axis=0,weights=w))
    np.testing.assert_allclose(e.score.sum(axis=0),0.,atol=1.e-14)
    for i,k in enumerate(e.block):
        keep=s[:,0]!=k
        np.testing.assert_allclose(e.deleted[i],np.average(x[keep],axis=0,weights=w[keep]))
    np.testing.assert_allclose(n.sum(axis=0)/m.sum(),e.value)
