import numpy as np
import pytest
from actx import radius_sign as s


def test_circle():
    rng=np.random.default_rng(334)
    z=rng.normal(size=(7,3,3))
    a=np.linspace(0,np.pi,124,endpoint=False)
    q=s.al.Q@np.stack([np.cos(a),np.sin(a)])
    np.testing.assert_allclose(s.evaluate(s.coefficients(z),a),np.einsum('ix,nij,jx->nx',q,z,q),
                               atol=2.e-14)


def test_ties():
    # Two opposite semicircles meet at both endpoints. A point arc is attained there.
    a=np.array([[0.,1.,0.],[0.,-1.,0.],[-1.,0.,1.],[0.,0.,0.],[-1.,0.,0.]])
    n,t=s.sweep(a,pad=0.)
    assert n==4
    np.testing.assert_allclose(t,np.pi/4.,atol=1.e-15)
    zero=np.zeros((32,3))
    assert s.sweep(zero)==(32,0.)
    assert s.sweep(np.column_stack([-np.ones(9),zero[:9,1:]]))==(0,0.)
    assert s.sweep(np.array([[-1.,1.,0.],[0.,1.,1.]]),pad=0.)[0]==2
    with pytest.raises(ValueError):
        s.sweep(np.full((2,3),np.nan))


@pytest.mark.parametrize('seed',range(8))
def test_intervals(seed):
    rng=np.random.default_rng(seed)
    a=rng.normal(size=(34,3))
    n,t=s.sweep(a)
    # Exhaustive independent root search in tangent coordinates.
    roots=[0.,np.pi*.5]
    for h,g,k in a:
        x=np.roots([h-g,2*k,h+g])
        roots.extend((np.arctan(x.real[x.imag==0])%np.pi).tolist())
    roots=np.sort(roots)
    probe=np.r_[roots,.5*(roots+np.roll(roots,1)),t]
    counts=(s.evaluate(a,probe)>=-1.e-10).sum(axis=0)
    assert n==counts.max()==counts[-1]


def test_exhaustive():
    neg=s.subsets(7,99)
    assert len(neg)==128 and len(np.unique(neg,axis=0))==128
    c=np.zeros((7,3))
    assert s.test(c,neg,True)['all']==1.
    c[:,0]=1.
    assert s.test(c,neg,True)['all']==1./128.
    c[:,1]=1.
    assert s.test(c,neg,True)['all']==1.
    assert s.test(c,neg,True)['trace']==1./128.
    assert s.subsets(21,51,draws=400).shape==(400,21)
    with pytest.raises(ValueError):
        s.test(c,1.-neg)


def test_exact_size():
    # e2 is a null direction. All sign patterns for that projection are equally likely.
    v=np.arange(1,9)**1.33
    neg=s.subsets(8,399)
    cnt=0
    for signs in 1.-2.*neg:
        e2=signs*v
        c=np.stack([(70.+e2)/2.,(70.-e2)/2.,np.zeros_like(v)],axis=1)
        out=s.test(c,neg)
        cnt+=out['all']<=.05
    assert cnt==12
