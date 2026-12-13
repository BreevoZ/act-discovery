from itertools import product
import numpy as np
import pytest
from actx import even_sign as s


def test_complete_studentization_and_orbit():
    rng=np.random.default_rng(916)
    y=rng.normal(size=(8,4))
    d=rng.uniform(.5,1.5,y.shape)
    d[1:3,-1]=0.
    y[d==0]=0.
    a=s.Family(y,d)
    sample=np.array(list(product([1.,-1.],repeat=len(y))))
    t,u=a.stats(sample)
    for ix,w in enumerate(sample):
        data=w[:,None]*y
        est=data.sum(axis=0)/d.sum(axis=0)
        m=(d>0).sum(axis=0)
        se=np.linalg.norm(data-d*est,axis=0)/d.sum(axis=0)*np.sqrt(m/(m-1.))
        np.testing.assert_allclose(t[ix],est/se,atol=1.e-12)
        np.testing.assert_allclose(u[ix],data.sum(axis=0)/np.linalg.norm(data,axis=0))
    v=s.orbit(a)
    assert v['exact'] and len(v['t'])==128
    for tag,h in [('t',t),('raw',u)]:
        np.testing.assert_allclose(np.repeat(np.sort(v[tag]),2),np.sort(abs(h).max(axis=1)))
        assert s.tail(v[tag],max(v[tag]),True)==1./128.
    assert np.all(abs(sample@a.centered(sample[0]))<=np.sqrt(a.n-1.)+1.e-9)
    assert np.allclose(s.tail([.2,.5,1.],[.2,.5,1.,1.1],False),[1.,.75,.5,.25])


def test_cancelled_error_and_bad_support():
    y=np.linspace(.88,1.12,10)[:,None]
    t=s.Family(y,np.ones_like(y))
    assert t.stats(np.ones((1,10)))[0].item()>np.sqrt(9.)
    with pytest.raises(ValueError):
        s.Family(y,np.zeros_like(y))
    with pytest.raises(ValueError):
        s.Family(y[:2],np.ones_like(y[:2]))
    m=np.vstack(list(s.signs(19,711,18)))
    assert m.shape==(711,19) and set(np.unique(m))=={-1.,1.}
