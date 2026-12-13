import numpy as np
import pytest
from actx import radius_layer_stats as r


def test_splits():
    q=np.random.default_rng(971)
    n=q.integers(120,640,size=21)
    x=q.normal(size=(len(n),4,2,9,3,3))
    a=r.split(x)
    val,u,drop=r.means(n,a)
    np.testing.assert_allclose(u.sum(axis=0),0.,atol=1.e-14)
    np.testing.assert_allclose(val[5],x.sum(axis=(0,1))/n.sum(),atol=1.e-15)
    np.testing.assert_allclose(val[0]-val[4],val[6],atol=1.e-15)
    np.testing.assert_allclose(drop[8],np.delete(a,8,axis=0).sum(axis=0)/(n.sum()-n[8]),atol=1.e-15)
    np.testing.assert_allclose(u[:,5],u[:,0]+u[:,4],atol=1.e-15)


def test_unbounded():
    h=np.zeros(7)
    h[0]=1.
    v=np.random.default_rng(637).normal(size=(30,7))*.02
    assert r.share(h,v)['set95']=='outside'
    h[5]=2.
    assert r.share(h,v)['set95']=='bounded'
    assert r.share(h,v)['ratio']==pytest.approx(.5)
