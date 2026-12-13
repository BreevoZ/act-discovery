"""Analytic limits, asymmetric responses and independent minimization."""
import numpy as np
import pytest
from scipy.optimize import minimize_scalar
from scipy.stats import t
from actx import radius_alignment as r


def impacts(k=32):
    z=np.random.default_rng(141).normal(size=(k,3,3))
    return (z-z.mean(axis=0))/k


def direct(b,u,angle):
    w=r.Q@np.array([np.cos(angle),np.sin(angle)])
    return (w@b@w)/np.linalg.norm(w@u@w)*np.sqrt((len(u)-1.)/len(u))


def test_annuli():
    for key,x in r.FILTERS.items():
        assert abs(sum(x))<1.e-15
        if key=='edge':
            assert abs(x@(.5*(r.BINS[1:]+r.BINS[:-1])))<1.e-15
        else:
            np.testing.assert_allclose(x@[2,3,6,8,5],5.-(3+3+6)/3.)


def test_weights():
    np.testing.assert_allclose(r.Q.T@r.Q,np.eye(2),atol=1.e-15)
    np.testing.assert_allclose(r.Q.sum(0),0,atol=1.e-15)
    np.testing.assert_allclose(r.TRACE,np.where(np.eye(3),1./3.,-1./6.))
    np.testing.assert_allclose(r.TRACE,np.mean(list(r.WEIGHTS.values())[1:],axis=0))
    v=np.array([[.4,.2,.1],[.2,1.3,3.3],[.1,3.3,18.]])
    a=np.linspace(-2,2,500)
    p=np.column_stack([a**0,a,a*a])
    np.testing.assert_allclose(np.polynomial.polynomial.polyval(a,r.polynomial_variance(v)),
                               ((p@v)*p).sum(axis=1))


def test_matrix():
    u=impacts()
    w=np.arange(1,len(u)+1)
    b,z,leave=r.matrices(u+np.eye(3)[None,:,:]*w[:,None,None],w)
    np.testing.assert_allclose(b,np.eye(3),atol=1.e-13)
    np.testing.assert_allclose(z*w.sum(),u,atol=2.e-13)
    np.testing.assert_allclose(leave[0],np.eye(3)-u[0]/w[1:].sum(),atol=1.e-13)
    np.testing.assert_allclose(r.eigenvalues(leave),np.array([r.eigenvalues(q) for q in leave]))
    with pytest.raises(ValueError):
        r.matrices(u,w-1)


@pytest.mark.parametrize('seed',range(8))
def test_worst(seed):
    rng=np.random.default_rng(seed)
    b=rng.normal(size=(3,3))+np.eye(3)*(seed-4)
    u=impacts(9+seed)
    out=r.directions(b,u,check=True)
    assert out['defined']
    angle=np.linspace(0,np.pi,101)
    v=min(minimize_scalar(lambda x:direct(b,u,x),bounds=(a,d),
           method='bounded',options={'xatol':1.e-12}).fun for a,d in zip(angle[:-1],angle[1:]))
    np.testing.assert_allclose(out['stat'],v,rtol=1.e-9,atol=1.e-10)
    assert out['one']==pytest.approx(t.sf(v,len(u)-1),abs=1.e-10)
    # A common row or column trend, transposition and a relabeling cancel.
    change=b+rng.normal(size=(1,3))+rng.normal(size=(3,1))
    np.testing.assert_allclose(r.directions(change.T,u)['stat'],v,atol=1.e-9)
    idx=np.array([2,0,1])
    np.testing.assert_allclose(r.directions(b[idx][:,idx],u[:,idx][:,:,idx])['stat'],v,atol=1.e-9)


def test_separable_trap():
    v=np.array([0.,1.,3.])
    for b in (np.outer(v,v),np.outer(v,v**2),np.outer(v,np.array([-1.,2.,2.]))):
        assert (r.TRACE*b).sum()>0.
        z=r.directions(b,impacts(),check=True)
        assert z['one']>=.5-1.e-12
    assert r.directions(np.eye(3),impacts())['one']<.01


def test_rank_and_zero_cases():
    rng=np.random.default_rng(718)
    a=rng.normal(size=(21,1,1))
    a-=a.mean()
    ok=r.directions(np.eye(3),a*np.eye(3),check=True)
    assert ok['defined']
    for b in [np.zeros((3,3)),np.outer([1.,2.,.1],[1.,2.,.1])]:
        bad=r.directions(np.eye(3),a*b)
        assert not bad['defined'] and bad['one']==1.
    with pytest.raises(ValueError):
        r.directions(np.eye(2),impacts())
