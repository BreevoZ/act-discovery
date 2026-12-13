from itertools import product
import numpy as np
from actx import shell_pair_model as m


def moments(w,h,positive):
    a=np.zeros((len(positive),int(h.max())+1,2,3))
    for j,u in enumerate(w):
        a[np.arange(len(a)),h[j],1-positive[:,j]]+=np.array([1.,u,u**2])
    return a


def test_conditional_mean():
    w=np.array([.1,-.6,.31,.45,.25,-.6,.88,.13])
    h=np.array([0,1,1,1,2,2,0,2])
    mu=np.array([-.8,.1,.23])
    p=np.array(list(product([0,1],repeat=len(w))))
    prob=np.prod(.5*(1.+(2*p-1)*mu[h]),axis=1)
    a=moments(w,h,p)
    data,grad=m.prediction(a,np.broadcast_to(mu,(len(p),len(mu))),batch=27)
    z=dict(zip(m.TERMS,data.T))
    meas=(2*p-1)@w*w.sum()
    np.testing.assert_allclose(z['raw'],meas,atol=1.e-13)
    np.testing.assert_allclose(z['one_field'],(w@mu[h])*w.sum())
    np.testing.assert_allclose(prob@(meas-z['single']-z['pair']),0.,atol=1.e-14)
    np.testing.assert_allclose(prob@(z['same']-z['single']),0.,atol=1.e-14)
    np.testing.assert_allclose(prob@(z['distinct']-z['pair']),0.,atol=1.e-14)
    # Independent signs make the one-field adjustment unbiased too.
    np.testing.assert_allclose(prob@(meas-z['one_field']),0.,atol=1.e-14)
    assert abs(prob@(z['distinct']-z['linear_pair']))>1.e-4
    direct=np.zeros(len(a))
    for i,wi in enumerate(w):
        for j,wj in enumerate(w):
            if i==j:
                continue
            b,c=mu[h[i]],mu[h[j]]
            direct+=(p[:,i]==p[:,j])*wi*wj*(b+c)/(1+b*c)
    np.testing.assert_allclose(z['pair'],direct,atol=2.e-14)


def test_derivatives():
    rng=np.random.default_rng(6172)
    n=37
    h=rng.integers(0,18,140)
    h[:18]=np.arange(18)
    w=rng.normal(size=len(h))
    q=moments(w,h,rng.integers(0,2,(n,len(h)))).reshape(n,3,6,2,3)
    counts=rng.integers(0,51,(9,n,3,6,2))
    mu,g=m.radial(counts)
    data,grad=m.prediction(q,mu)
    predicted=np.einsum('nfij,rnij->nfr',grad,g)
    eps=1.e-5
    def calc(a):
        t,_=m.radial(a)
        z,_=m.prediction(q,t)
        return z[:,[m.TERMS.index(v) for v in m.FORECAST]]
    for i in range(9):
        delta=counts*(np.arange(9)==i)[:,None,None,None,None]*eps
        np.testing.assert_allclose((calc(counts+delta)-calc(counts-delta))/(2*eps),
                                   predicted[:,:,i],rtol=1.e-7,atol=1.e-7)


def test_nonidentifiable():
    v=np.ones((1,2,2,3))
    a,g=m.prediction(v,np.array([[1.,-1.]]))
    assert a[0,m.TERMS.index('opposite')]==2.
    assert a[0,m.TERMS.index('opposite_abs')]==4.
    assert a[0,m.TERMS.index('saturated')]==4.
