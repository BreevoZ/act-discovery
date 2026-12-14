import numpy as np
import pytest
from actx import racs_width_transfer as m


def test_frozen_targets_cannot_retrain_north():
    rng=np.random.default_rng(103)
    n=600
    x=np.c_[np.ones(n),rng.normal(size=(n,6))]
    cols=[x[:,:k] for k in [4,5,6,7]]
    north=np.arange(n)%2==0
    y=rng.integers(0,2,n).astype(float)
    est=m.learn(cols,y,north)
    old=m.apply(cols,est,~north)
    y[~north]=np.nan
    new=m.apply(cols,m.learn(cols,y,north),~north)
    np.testing.assert_array_equal(new,old)
    y[~north]=1.
    risk=m.evaluate(y[~north],old,np.arange(300)%2==0)
    assert risk.shape==(3,4,7)
    np.testing.assert_allclose(m.delta(risk)[:,:,2:],0.)


def test_rank_at_a_fixed_count_and_comparison_direction():
    x=np.arange(10,dtype=float)
    logits=np.c_[-x,x*0.,x,x]
    y=(x>=8.).astype(float)
    np.testing.assert_array_equal(m.precision(y,logits,.2),[0.,0.,1.,1.])
    np.testing.assert_array_equal(m.precision(y,logits,.4),[0.,0.,.5,.5])
    with pytest.raises(ValueError):
        m.precision(y,logits,1.)
    y=y.repeat(2)
    a=m.delta(m.evaluate(y,logits.repeat(2,axis=0),np.arange(len(y))%2==0))
    assert a[0,0,4]==100.
    np.testing.assert_allclose(a[:,2],0.)
