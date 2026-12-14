import numpy as np
from actx import sweep_stats as a

b=a.b


def test_exposure_and_sweep():
    assert np.isclose(b.PROJECT[b.NAMES.index('old_less_fresh')].sum(),0.)
    mid=.5*(b.CHOICES['adjacent']+b.CHOICES['fresh'])
    np.testing.assert_allclose(b.CHOICES['all_new'],mid)
    for key in ['old','fresh','all_new','adjacent']:
        w=b.CHOICES[key]
        assert np.isclose(w.sum(),1.) and np.isclose(w@a.x.ARC,0.)
    v=np.arange(a.x.K)
    for j in range(6):
        idx=(b.x.DISTANCE[:,j]<60)&b.x.FRESH
        assert len(v[7:127][idx])==10


def test_projection_and_derivatives():
    rng=np.random.default_rng(834273)
    n=9
    shape=(n,3)
    norm=rng.uniform(3.,5.,size=shape)
    h=rng.normal(size=shape+(3,))
    l=rng.normal(size=shape+(2,3,b.x.K,3))
    x=rng.normal(size=shape+(2,b.x.K,3))
    data=(norm,h,l,x)
    raw=b.measure(data)
    assert max(b.audit(data,raw).values())<1.e-9
    y,u,terms=[b.apply(v) for v in raw]
    fast=a.project(data)
    w=rng.uniform(size=(5,n))
    np.testing.assert_allclose(b.primary(b.apply(b.fit(data,w))),a.fit(fast,w),atol=1.e-12)
    np.testing.assert_allclose(b.primary(y),b.primary(terms).sum(axis=0),atol=1.e-12)
    np.testing.assert_allclose(b.primary(u).sum(axis=0),0.,atol=1.e-12)


def test_anchored_weights():
    rng=np.random.default_rng(12975)
    shape=(44,3)
    n=rng.uniform(.1,1.,size=shape)
    h=rng.normal(size=shape+(3,))
    profile=rng.normal(size=(3,2,3,9,3))
    fixed=n[...,None,None,None,None]*profile
    x=b.trace(h,profile)
    result=b.measure((n,h,fixed,x))
    np.testing.assert_allclose(result[0],0.,atol=1.e-12)
    np.testing.assert_allclose(result[1],0.,atol=1.e-12)
