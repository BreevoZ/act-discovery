from itertools import permutations
import numpy as np
import pytest
from actx import shell_motion as k


def sample():
    def pairs(R,chi):
        t=2.*np.arcsin(np.asarray(R)/2000.)
        return np.column_stack([np.cos(t),np.sin(t),t*0.,chi])
    target=pairs([0.,14.,37.],[1000.,996.,1004.])
    source=pairs([0.,8.,21.,38.,64.,84.,114.],[1044.,999.,981.,1036.,944.,993.,891.])
    return target,source


def test_small_exact_null():
    t,s=sample()
    g=np.zeros(len(s))
    u,x,e=k.reference(t[0],s,g)
    np.testing.assert_allclose(u.sum(axis=0),0.,atol=1.e-14)
    np.testing.assert_allclose(u.T@u,np.diag((u*u).sum(axis=0)),atol=1.e-14)
    a,c,v=k.evaluate(t[:1],s,g,1)
    np.testing.assert_allclose(a[0],np.stack((u.T@x,u.T@e)),atol=1.e-13)
    np.testing.assert_allclose(v[0,1],(u*u).sum(axis=0))
    y=np.array([u.T@x[list(p)] for p in permutations(range(len(s)))])
    np.testing.assert_allclose(y.mean(axis=0),0.,atol=1.e-14)
    expected=np.zeros((4,4,4,4))
    for i in range(4):
        expected[i,:,i,:]=c[0,i]
    np.testing.assert_allclose(np.cov(y.reshape(len(y),-1),rowvar=False,bias=True),
                               expected.reshape(16,16),atol=1.e-12)
    np.testing.assert_allclose(k.variance(c).sum(),((y*k.WEIGHT).sum(axis=(1,2))).var())


def test_exclusions_and_directions():
    a,s=sample()
    t=a[:1]
    g=np.array([0,0,0,1,0,0,1])
    y,c,v=k.evaluate(t,s,g)
    rev=s.copy()
    rev[:,3]=2.*t[0,3]-s[:,3]
    b,d,w=k.evaluate(t,rev,g)
    np.testing.assert_allclose(y[:,0],-b[:,0])
    np.testing.assert_allclose(y[:,1],b[:,1])
    np.testing.assert_allclose(c,d)
    np.testing.assert_allclose(v,w)
    for i in range(4):
        q=s[i+1:]
        a1=k.evaluate(t,q,g[i+1:])[0]
        np.testing.assert_allclose(y[:,:,i:],a1[:,:,i:])
    # No projected shell contrast can depend on a singleton source.
    np.testing.assert_allclose(k.evaluate(t,s,np.arange(len(s)))[0],0.)


def test_random():
    rng=np.random.default_rng(411)
    def coords(n):
        return np.column_stack([k.xyz(rng.normal(size=n),rng.normal(size=n)),
                                rng.normal(1580.,38.,n)])
    t,s=coords(39),coords(731)
    h=rng.integers(2,7,len(s))
    y,c,u=k.evaluate(t,s,h,3)
    order=rng.permutation(len(s))
    alt=k.evaluate(t,s[order],h[order],1)
    for a,b in zip([y,c,u],alt):
        np.testing.assert_array_equal(a,b)
    for j,row in enumerate(t):
        x,odd,even=k.reference(row,s,h)
        np.testing.assert_allclose(y[j],np.stack([x.T@odd,x.T@even]),atol=1.e-12)
        np.testing.assert_allclose(u[j,1],(x*x).sum(axis=0),atol=1.e-12)
        np.testing.assert_allclose(x.T@x,np.diag(u[j,1]),atol=1.e-12)
    with pytest.raises(ValueError):
        k.evaluate(t*0.,s,h)
    with pytest.raises(ValueError):
        k.evaluate(t,s,h,0)
