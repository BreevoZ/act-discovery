import numpy as np
import pytest
from scipy.optimize import minimize
from actx.response_rank import (precondition,evaluate,templates,boxes,variance,
                                test_rank as assess)


def example(seed=32,n=130,d=4,p=3):
    g=np.random.default_rng(seed)
    z=g.normal(size=(n,d*p))
    h=g.normal(size=(d*p,d*p))
    a=z@(h+3.*np.eye(d*p))
    score=(a-a.mean(axis=0)).reshape(n,d,p)/n
    M=g.normal(size=(d,p))
    return M,score


def test_spherical_singular_value_exact():
    M,z=example()
    n,d,p=z.shape
    u=np.linalg.qr(z.reshape(n,d*p))[0]*np.sqrt((n-1.)/n)
    res=assess(M,u.reshape(z.shape),tol=2.e-8)
    q=np.linalg.svd(M,compute_uv=False)[-1]**2
    assert res['q_low']<=q<=res['q_high']+1.e-10
    assert res['gap']<5.e-8


def test_rank_invariance_and_local_upper_checks():
    g=np.random.default_rng(75)
    for p in [1,2,3]:
        M,s=example(p=p)
        z=assess(M,s)
        A=g.normal(size=(4,4))
        R=g.normal(size=(p,p))
        r=assess(A@M@R,A@s@R)
        assert abs(z['q_low']-r['q_low'])<3.e-6
        assert z['gap']<3.e-6
        u=np.array([z['v'+str(i)] for i in range(p)])
        def objective(v):
            y=M@v
            t=s@v
            return y@np.linalg.solve(t.T@t*len(s)/(len(s)-1),y)
        assert abs(objective(u)-z['q_high'])<1.e-7
        v=np.array([minimize(objective,x,method='BFGS').fun for x in g.normal(size=(12,p))])
        assert v.min()>=z['q_low']-1.e-7 and v.min()<=z['q_high']+1.e-7


def test_concave_bound_on_arbitrary_points():
    M,s=example()
    g=np.random.default_rng(3412)
    a,W,R=precondition(M,s)
    for r in [1.,.1,.01,.0001]:
        ix=g.integers(0,3,80)
        v=g.uniform(-1.+r,1.-r,(80,3))
        v[np.arange(len(ix)),ix]=1.
        q,l=boxes(a,W,v,r,templates(3)[ix])
        for j in range(7):
            t=v+g.uniform(-r,r,v.shape)
            t[np.arange(len(ix)),ix]=1.
            assert (evaluate(a,W,t)[0]>=l-1.e-10).all()
        assert (q>=l-1.e-10).all()


def test_rank_deficient_and_singular_cases():
    M,s=example()
    M[:,0]=M[:,1]-3.*M[:,2]
    r=assess(M,s)
    assert r['q_low']==0. and r['q_high']<1.e-6 and r['p']==1.
    s[:,:,0]=s[:,:,1]
    with pytest.raises((ValueError,np.linalg.LinAlgError)):
        assess(M,s)
    with pytest.raises(ValueError):
        assess(M,s[:4])

