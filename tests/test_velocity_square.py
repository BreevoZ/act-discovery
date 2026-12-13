"""Verify the exact label identity and the correspondence with Z1 filters."""
import numpy as np
import pytest
from actx import velocity_square as s


def test_distinct_labels():
    rng=np.random.default_rng(53210)
    n=9
    a=rng.normal(size=(n,n))
    w=a-a.T
    basis=s.basis(rng.normal(size=(n,3)))
    eps=2.*((np.arange(1<<n)[:,None]>>np.arange(n))&1)-1.
    rms=1.75
    info,q,err=s.project(w,basis,rms,eps.T,tile=4)
    u=(np.eye(n)-basis@basis.T)@w/rms
    np.testing.assert_allclose(u.sum(axis=1),q,atol=1.e-12)
    np.testing.assert_allclose(info[:,1],np.diag(u),atol=1.e-12)
    np.fill_diagonal(u,0.)
    np.testing.assert_allclose((u*u).sum(axis=1),info[:,0],atol=1.e-12)
    pair,p=s.product(q,info[:,1],info[:,0])
    direct=np.array([sum(x*y for j,x in enumerate(row) for k,y in enumerate(row) if j!=k)
                     for row in u])
    np.testing.assert_allclose(pair,direct,atol=1.e-12)
    split=(u@(1.+eps.T))*(u@(1.-eps.T))
    np.testing.assert_allclose(err,split-pair[:,None],atol=1.e-12)
    np.testing.assert_allclose(err.mean(axis=1),0.,atol=1.e-12)
    assert np.any(p!=0.)
    with pytest.raises(ValueError):
        s.project(w+np.eye(n),basis,rms,eps.T)


def test_edge_components():
    rng=np.random.default_rng(4567)
    n=130
    chi=np.sort(1300.+rng.uniform(0.,265.,n))
    x=s.vp.xyz(rng.uniform(0.,5.,n),rng.uniform(0.,4.,n))
    x[1]=x[0]
    chi[14]=chi[13]
    chi[6]=chi[5]+min(5.,chi[7]-chi[5])
    w,raw=s.matrix(x,chi,1850.)
    assert np.array_equal(w,-w.T)
    true,_=s.k.evaluate(x,chi,1850.)
    np.testing.assert_allclose(w.sum(axis=1),true[:,:5]@s.k.COMBINE,atol=1.e-11)
    np.testing.assert_allclose(raw[:,0],true[:,-1],atol=1.e-11)
    r=chi[:,None]-chi
    d=np.linalg.norm(x[:,None]-x,axis=2)
    local=np.zeros_like(w)
    for sig,c in zip(s.k.SCALE,s.k.COMBINE):
        u=r/sig
        v=d*1850./sig
        local+=c*u*np.exp(-.5*(u**2+v**2))*(abs(u)<=5.)*(v<=5.)
    local*=((abs(r)>=s.k.GAP)&(d>=2*np.sin(s.k.ANGLE*s.k.ARCMIN*.5)))
    np.testing.assert_allclose(raw[:,1],abs(local).sum(axis=1),atol=1.e-11)
    np.testing.assert_allclose(raw[:,2],(local*local).sum(axis=1),atol=1.e-11)
    with pytest.raises(ValueError):
        s.matrix(x,chi[::-1],1850.)


def test_memory_batches():
    n=[400,500,300,20000,26500,16000,14989,4000,4000]
    blocks=list(s.schedule(n))
    assert sum(blocks,[])==list(range(len(n)))
    assert all(len(v)<=3 and sum(8*n[j]**2 for j in v)<7<<30 for v in blocks)
    with pytest.raises(ValueError):
        list(s.schedule([35000]))
