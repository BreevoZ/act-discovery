"""Symmetric decomposition, matching, and deletion checks."""
import numpy as np
import pytest
from actx import radio_declination as d
from actx import stack_cost as a


def example():
    rng=np.random.default_rng(834)
    cells=np.r_[13000:13059,14000:14060,15000:15060,16000:16059]
    z=rng.normal(size=(len(cells),30,3*d.c.K))
    z=np.concatenate([np.ones((*z.shape[:2],1)),z],axis=-1)
    gram=a.tr(z)@z
    count=rng.integers(40,100,size=(len(cells),len(d.c.GROUPS)))
    x=rng.normal(size=(*count.shape,3*d.c.K))+rng.normal(size=(count.shape[1],3*d.c.K))
    return d.c.Inputs(cells,gram,count[:,:2],x[:,:2],gram,count,x)


def test_midpoint_decomposition_and_reversal():
    s=example()
    keep=np.ones((2,len(s.cells)))
    keep[1,:44]=0.
    w=d.weights(s,'main',keep)
    raw,t,x,mass=d.samples(s,w,'main')
    a0=d.c.second(raw)
    v=d.fit(a0,t)
    terms=d.split(x,v)
    rev=d.split(x[:,::-1],v[:,::-1,::-1])
    for k in d.PARTS:
        np.testing.assert_allclose(terms[k],-rev[k],atol=1.e-11)
    # Only changing validation X must leave the learned combination fixed.
    ss=d.split(x,d.fit(a0[:,[0,0]],t))
    np.testing.assert_allclose(ss['control'],0.,atol=1.e-11)
    q=d.split(x,d.fit(a0,t[:,[0,0]]))
    np.testing.assert_allclose(q['endpoint'],0.,atol=1.e-11)
    for i in [0,1]:
        for j in [0,1]:
            prior=d.c.fit(a0[:,i],t[:,j])[0][:,[0,d.c.FULL]]
            np.testing.assert_allclose(prior,v[:,i,j],atol=1.e-11)


@pytest.mark.parametrize('case',d.CASES)
def test_selection_and_accounting(case):
    s=example()
    w=d.weights(s,case,np.ones((1,len(s.cells))))
    assert not np.any(w[:,0]*w[:,1])
    raw,t,x,mass=d.samples(s,w,case)
    n=d.pool(w,s.n)[:,:,2:]
    if case=='upper':
        n[:,:,0]=0.
    if case=='belt':
        np.testing.assert_equal(np.sum(w),120.)
    if case=='longitude':
        np.testing.assert_allclose(mass[:,0,0],mass[:,1,0])
    frac=n/n.sum(axis=-1,keepdims=True)
    if case=='compose':
        frac=frac.mean(axis=1,keepdims=True)
    np.testing.assert_allclose(x[:,:,0],(frac[...,None]*x[:,:,1:]).sum(axis=2))
    np.testing.assert_allclose(mass[:,:,0],n.sum(axis=2))
