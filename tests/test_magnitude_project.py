import numpy as np
import pytest
from actx import magnitude_project as p


def test_matrix():
    rng=np.random.default_rng(1256)
    q=rng.normal(size=3887)
    h=rng.integers(2,13,len(q))
    c=p.design(q,h)
    np.testing.assert_allclose((c.D@c.D.T).toarray(),np.eye(len(c.index)),atol=2.e-14)
    z=rng.normal(size=(len(q),7))
    w=rng.normal(size=(len(c.root),7))
    np.testing.assert_allclose(c.forward(z).T@w,z.T@c.back(w),atol=1.e-12)
    a=c.forward(z)
    np.testing.assert_allclose(c.remove(a),a,atol=2.e-14)
    np.testing.assert_allclose(c.forward(c.back(a)),a,atol=2.e-14)
    np.testing.assert_allclose(c.separate(a).sum(axis=1),a.sum(axis=1),atol=2.e-14)


def test_nuisance():
    rng=np.random.default_rng(6009)
    q=rng.normal(size=9999)
    h=rng.integers(0,13,len(q))
    z=rng.random(len(q))
    survey=rng.normal(size=(len(q),3))+.4*q[:,None]
    env=rng.normal(size=(len(q),2))+.2*q[:,None]
    env[:,0]=survey[:,0]
    w,rank,n=p.project(q,h,z,survey,env)
    assert rank[-1]==3*13+2*4 and n>rank[-1]
    t=q*.03+rng.normal(size=13)[h]*abs(q)+rng.normal(size=26)[2*h+(q>0)]*z
    t+=p.signed(q,np.column_stack([survey,env]))@rng.normal(size=10)
    t+=rng.normal(size=26)[2*h+(q>0)]
    x=w[:,-1]
    assert x@q>0.
    assert x@t/(x@q)==pytest.approx(.03,abs=1.e-10)
    # A sign times magnitude term equals q and cannot be distinguished.
    assert x@(t+.1*abs(q)*np.sign(q))/(x@q)==pytest.approx(.13)


def test_singular():
    q=np.array([.1,.45,.67])  # Interior points of three distinct bins.
    x=q[:,None]
    w,rank,n=p.project(q,q,q,x,x)
    assert n==0 and rank.max()==0 and not w.any()
    q=np.r_[q,-q]
    x=q[:,None]
    w,rank,n=p.project(q,q*0,q,x,x)
    assert n==2 and rank.max()==1 and w[:,0]@q>0.
    assert not w[:,-1].any()
    with pytest.raises(ValueError):
        p.design(q*0,q)
