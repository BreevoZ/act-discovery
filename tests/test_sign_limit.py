from itertools import product
import numpy as np
import pytest
from actx import sign_limit as l


def test_ties_fractions_and_brackets():
    rng=np.random.default_rng(281)
    p=np.array([.5,.54,.7])
    for x in [np.array([1.,-1.,2.,2.,-1.,-2.,0.]),np.array([0.]),rng.normal(size=13)]:
        signs=np.array(list(product([-1.,1.],repeat=len(x))))
        count=(signs>0).sum(axis=1)
        keep=signs@abs(x)>=x.sum()-1.e-12
        expected=np.array([(v**count*(1.-v)**(len(x)-count))[keep].sum() for v in p])
        np.testing.assert_allclose(l.exact(x,p),expected,atol=1.e-12)
        prev=l.bracket(x,p,8)
        for bits in (10,12,16):
            a=l.bracket(x,p,bits)
            assert (a[0]<=expected+1.e-14).all() and (a[1]>=expected-1.e-14).all()
            assert (a[0]>=prev[0]-1.e-12).all() and (a[1]<=prev[1]+1.e-12).all()
            prev=a
    assert np.allclose(l.exact(np.ones(9),p),p**9)
    assert np.allclose(l.exact(-np.ones(9),p),1.)
    with pytest.raises(ValueError):
        l.limit(x,[.6])


def test_exact_large_integers_and_monotonicity():
    p=np.array([.5,.8])
    rng=np.random.default_rng(375)
    x=rng.integers(-10,13,23).astype(np.int64)
    np.testing.assert_allclose(l.convolve(x,p),l.exact(x,p),atol=1.e-12)
    y=rng.normal(size=12)
    assert np.all(l.exact(y+rng.random(len(y)),p)<=l.exact(y,p)+1.e-12)
    z=np.r_[np.full(33,1.),-1.]
    a=l.limit(z)
    assert a.shape==(2,8) and np.all(np.diff(a,axis=1)>=0.)


def test_successive_biased_signs_and_negative_shifts():
    m=np.array([1.,2.,.25,4.,3.,1.25,7.])
    p=.62
    totals=np.zeros(3)
    mass=0.
    for s in product([-1.,1.],repeat=len(m)):
        conditional=np.where(np.r_[1.,s[:-1]]>0.,p,.21)
        prob=np.prod(np.where(np.array(s)>0.,conditional,1.-conditional))
        mass+=prob
        y=m*np.array(s)
        v=l.exact(y,[p])[0]
        shifted=l.exact(y-.07,[p])[0]
        assert shifted>=v-1.e-12
        totals+=prob*(v<=np.array([.05,.1,.2]))
    assert np.isclose(mass,1.) and (totals<=np.array([.05,.1,.2])+1.e-12).all()
