from itertools import combinations
import numpy as np
import pytest
from actx import radio_dilation_bound as r


def test_bound_even_for_the_worst_feasible_binary_outcome():
    gen=np.random.default_rng(821)
    for k in range(1,8):
        for _ in range(18):
            x=np.exp(gen.normal(0.,2.,size=8))
            x*=k/x.sum()
            q=r.project(x)
            assert np.all((q>0.)&(q<=1.))
            assert np.isclose(x.sum(),q.sum())
            if x.max()<=1.:
                np.testing.assert_equal(x,q)
            for choice in combinations(range(len(x)),k):
                z=np.zeros_like(x)
                z[list(choice)]=1.
                gain=r.divergence(z,x)-r.divergence(z,q)
                assert gain>=r.divergence(q,x)-1.e-10


def test_saturated_and_zero():
    np.testing.assert_allclose(r.project([0.,2.5,.4,.1]),[0.,1.,1.,1.])
    np.testing.assert_allclose(r.project([1.8,.4,.1,.1]),[1.,14./15.,7./30.,7./30.])
    np.testing.assert_allclose(r.project([1.8,.5,.05,.05]),[1.,1.,.2,.2])
    np.testing.assert_equal(r.project([0.,0.]),[0.,0.])
    with pytest.raises(ValueError):
        r.project([1.8,0.])
    with pytest.raises(ValueError):
        r.constrain(np.array([0,0]),np.ones(2),np.array([1.,0.]))


def test_fractional_control_scores():
    z=np.array([.3,1.,.7,.5,.5,.8])
    x=np.array([1.2,.5,.2,.5,.1,1.3])
    ids=np.array([0,0,0,1,0,0])
    p,val=r.constrain(ids,z,x)
    assert np.all(p<=1.) and np.all(p>0.)
    np.testing.assert_allclose(np.bincount(ids,z),np.bincount(ids,p))
    assert (val[:,0]>=val[:,1]-1.e-11).all()
