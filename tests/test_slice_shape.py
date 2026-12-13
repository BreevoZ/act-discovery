from fractions import Fraction as F
from itertools import permutations
import numpy as np
import pytest
from actx import slice_shape as s,slice_validate as v


@pytest.mark.parametrize('n',[2,3,5,11,29,63,128])
def test_exact_conditional_moments(n):
    t=np.array([1./8.,1.,1.5,n*.25,n*.5,n*.75,n-.5])
    x=s.moments(n,t)
    ref=np.array([v.rational(n,F(float(y))) for y in t],float)
    np.testing.assert_allclose(x,ref,atol=0.,rtol=2.e-10)
    np.testing.assert_array_equal(x,s.moments(n,n-t,1))


def test_pair_limit():
    x=np.linspace(.01,1.99,201)
    d=np.minimum(x,2.-x)
    y=s.moments(2,x)
    np.testing.assert_allclose(y,np.c_[d*d/6.,d**4/45.],rtol=2.e-13)


def test_orthogonal_margins():
    rng=np.random.default_rng(440)
    pairs=rng.random(size=(6,2))
    index=np.array(list(permutations(range(6))))
    x=np.broadcast_to(pairs,(len(index),6,2)).copy()
    x[:,:,1]=pairs[index,1]
    t=s.from_positions(x)
    np.testing.assert_allclose(t[:,2].mean(),0.,atol=1.e-12)
    np.testing.assert_allclose(t[:,2].var(),1.,atol=1.e-12)
    np.testing.assert_allclose(t[0],s.from_positions(pairs),atol=1.e-12)
    x[:,:,1]=1.-x[:,:,1]
    np.testing.assert_allclose(t,s.from_positions(x)*[1.,1.,-1.],atol=1.e-12)


def test_conditional_rejection_and_tilt():
    rng=np.random.default_rng(2726)
    u=v.reject(rng,13000,8,3.8)
    v0=v.reject(rng,13000,8,4.5)
    np.testing.assert_allclose(u.sum(axis=1),3.8)
    for p in [np.stack([u,v0],axis=-1),v.tilt(rng,len(u),8,'mixed')]:
        h=s.from_positions(p)
        assert abs(h.mean(axis=0)).max()<.042
        np.testing.assert_allclose(np.cov(h.T),np.eye(3),atol=.06)


def test_invalid_inputs():
    for n,x in [(1,.3),(4,0.),(4,4.),(7,np.nan),(1000,200.),(4.,1.)]:
        with pytest.raises(ValueError):
            s.moments(n,x)
    with pytest.raises(ValueError):
        s.from_positions(np.ones((12,2)))
    with pytest.raises(ValueError):
        s.from_positions(np.full((12,2),-1.))
