import numpy as np
import pytest
from actx import angular_pair as g


def graph(n,rng):
    i,j=np.triu_indices(n//2,1)
    i,j=np.r_[i,i+n//2],np.r_[j,j+n//2]
    angles=rng.uniform(2.5,9.5,len(i))
    gap=rng.uniform(100.,500.,len(i))
    return g.subset((i,j,angles,gap),n,3.,8.,250.)


@pytest.mark.parametrize('eta',[0.,1.,4.])
def test_primal(eta):
    n=27
    rng=np.random.default_rng(4027)
    q=rng.normal(size=n)
    e=graph(n,rng)
    z=rng.normal(size=(n,3))
    z=np.column_stack([z,np.ones(n),z[:,2],np.sign(q)])
    sol=g.optimize(e,q,z,eta,[3,6])
    B=np.eye(n)[e.i]-np.eye(n)[e.j]
    A=np.diag(1./e.h)+eta*B@B.T
    for stop,u in zip([3,6],sol):
        T=B@np.column_stack([q,z[:,:stop]])
        V=np.linalg.solve(A,T)
        ref=V@np.linalg.pinv(T.T@V)[:,0]
        np.testing.assert_allclose(ref,u.f/u.exposure,atol=1.e-12)
        np.testing.assert_allclose(ref@B,u.r/u.exposure,atol=1.e-12)
        np.testing.assert_allclose((u.r/u.exposure)@(q+.12*z[:,0]),1.,atol=1.e-12)
        assert u.r[-1]==0.
        if stop==6:
            np.testing.assert_allclose(u.r@np.sign(q),0.,atol=1.e-12)
    rev=e._replace(i=e.j,j=e.i)
    alt=g.optimize(rev,q,z,eta)[0]
    np.testing.assert_allclose(alt.f,-sol[-1].f,atol=1.e-12)
    np.testing.assert_allclose(alt.r,sol[-1].r,atol=1.e-12)
    assert sol[1].exposure<=sol[0].exposure


def test_bins_and_wrap():
    t=np.deg2rad(np.array([359.96,.05,122.,.25]))
    a=np.column_stack([np.cos(t),np.sin(t),np.zeros_like(t),np.array([1000.,1250.,1270.,2000.])])
    e=g.subset(g.candidates(a),len(t),4.5,8.,250.)
    np.testing.assert_array_equal(e.i,[0])
    np.testing.assert_array_equal(e.j,[1])
    np.testing.assert_allclose(e.theta,[5.4])
    assert e.gap[0]==250.
    q=np.arange(4.)
    sol=g.optimize(e,q,q[:,None])[0]
    assert abs(sol.exposure)<1.e-10
    e0=g.subset(g.candidates(a),len(t),4.5,8.,251.)
    v=g.optimize(e0,q,q[:,None])[0]
    assert not np.any(v.r)
