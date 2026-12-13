import numpy as np
import pytest
from scipy.stats import t
from actx import even_gaussian as g


def test_limit_and_equal_weight_monotonicity():
    m,p=16,12
    a=2*t.sf(np.sqrt(15.),15)
    np.testing.assert_allclose(g.floor(m,p),1.-(1.-a)**p)
    rng=np.random.default_rng(1827)
    d=np.full((m,p),1./m)
    y=rng.normal(size=(m,p))
    fam=g.s.Family(y,d)
    w=2.*rng.integers(0,2,(127,m))-1.
    u,v=fam.stats(w)
    np.testing.assert_allclose(u,v*np.sqrt((m-1)/(m-v**2)),atol=1.e-10)
    out=g.generate(d,None,'normal',0.,32,127)['results']
    assert np.array_equal(out[:,7],out[:,8])


def test_rank_one_whitening():
    x=np.arange(1.,13.)
    x/=sum(x)
    for amp in [.5,1.,1.5]:
        cov=np.diag(x)+amp**2*np.outer(x,x)
        W,d=g.whiten(np.eye(len(x)),x[:,None],amp)
        np.testing.assert_allclose(W@cov@W.T,np.diag(x),atol=1.e-12)
        np.testing.assert_allclose(W@x,d[:,0],atol=1.e-12)


def test_balanced_grid_seam_order_invariance():
    block=np.r_[15000+np.arange(5),15000+np.arange(55,60),16000+np.arange(6)]
    w=np.arange(1.,17.)
    p=np.random.default_rng(247).permutation(len(w))
    a=g.split(block,w,8)
    assert np.array_equal(a[p],g.split(block[p],w[p],8))
    assert set(a)==set(range(8))
    assert (g.split(block,np.ones(16),16)>=0).all()
    with pytest.raises(ValueError):
        g.split(block,w,7)
