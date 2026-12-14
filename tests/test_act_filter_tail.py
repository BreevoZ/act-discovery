import numpy as np
import pytest
from scipy.special import eval_legendre
from actx import act_filter_tail as m


def test_derivative_prefix_and_diagonal():
    theta=np.linspace(.0,np.pi,235)
    x=np.cos(theta)
    for n in [1,9,37,67,126]:
        k=m.kernel(n,x)
        direct=sum((2*j+1)*eval_legendre(j,x) for j in range(n))
        np.testing.assert_allclose(k,direct,atol=2.e-9,rtol=1.e-10)
        assert abs(k[0]-n*n)<1.e-12
        assert np.max(abs(k)/m.bounds(n,np.sin(theta)))<=1.+1.e-12


def test_weighted_tail_inequality_and_bracket():
    rng=np.random.default_rng(24701)
    q=m.k.w.loc(rng.uniform(0.,360.,41),rng.uniform(-58.,10.,41))
    y=rng.normal(size=(41,2))*[1.,.51]
    t=m.tail(q,y,chunk=8)
    x=m.xyz(q)
    cos=np.clip(x@x.T,-1.,1.)
    u,v=y.T
    z=m.k.BASE*np.outer(u,u)-np.outer(v,v)
    n=t['cut']
    for b in [n,2*n,4*n+1]:
        a=b//2
        value=((m.kernel(b,cos)-m.kernel(a,cos))*z).sum()
        diag=t['margin']*(b*b-a*a)
        assert value>0.
        assert abs(value-diag)<=m.KAPPA*(np.sqrt(a)+np.sqrt(b))*t['T']
    assert n<=t['loose'] and n<=t['pad']
    other=m.tail(q,y,chunk=1)
    np.testing.assert_allclose(other['T'],t['T'])


def test_duplicate_antipode_and_nonpositive_diagonal():
    z=np.array([[1.,.4],[2.,1.]])
    for p in [0.,180.]:
        L=m.k.w.loc(np.array([0.,p]),np.zeros(2))
        with pytest.raises(ValueError,match='duplicate'):
            m.tail(L,z)
    with pytest.raises(ValueError,match='diagonal'):
        m.tail(L,z[:,::-1])
    with pytest.raises(ValueError):
        m.threshold(1.,2.,1.)
