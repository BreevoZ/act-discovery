import numpy as np
import pytest
from actx import pair_angle as a


def test_cov():
    rng=np.random.default_rng(408)
    x=rng.normal(size=(17,5,44))
    x[:,-1]=x[:,1]-.147*x[:,2]+.09*x[:,-1]
    coherent,pooled=a.covariance(x)
    np.testing.assert_allclose(coherent,np.cov(x.sum(axis=0)))
    np.testing.assert_allclose(pooled,sum(np.cov(t) for t in x))
    x=np.broadcast_to(x[0],x.shape)
    coherent,pooled=a.covariance(x)
    np.testing.assert_allclose(coherent,pooled*len(x))


def test_constant_and_trend():
    rng=np.random.default_rng(813)
    m=rng.uniform(1.,10.,32)
    t=np.array([.7,-1.3])
    val,err=a.estimate(m[:,None]*t,m)
    np.testing.assert_allclose(val,m.sum()*t)
    np.testing.assert_allclose(err,0.,atol=1.e-12)
    with pytest.raises(ValueError):
        a.estimate(m,m-10.)


def test_zero_and_contaminant():
    rng=np.random.default_rng(902)
    shift=a.d.SHIFT
    n=36
    x=rng.normal(size=(n,5,len(shift)))
    x[:,4]=x[:,1]-.175*x[:,2]+.03*x[:,4]
    x[:,4,shift==0]+=1.
    c=np.full((n,len(shift)),.81)
    c[:,shift==0]=1.
    v=a.s.S-a.s.Y
    o=a.summarize(x,c,shift,v,-.175,'all')
    p=a.summarize(x,c,shift,v,-.175,'scaled')
    assert abs(o['residual']-n)<.6
    assert abs(o['gain']+.175)<.004
    assert o['res_tail']==0.
    np.testing.assert_allclose(p['res_sd'],o['res_sd']/.9)
