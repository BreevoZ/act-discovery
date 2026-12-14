import numpy as np
import pytest
from scipy.optimize import linprog
from actx import thin_support as b,thin_scan as s,thin_retrain as r


def example(seed=4625):
    n=10
    rng=np.random.default_rng(seed)
    d=b.N
    f=b.F
    x=rng.normal(size=(n,d+19,d))
    y=rng.normal(size=(n,d+19,f))
    a=x.swapaxes(-2,-1)
    z=rng.normal(size=(n,1,2))
    z-=z.mean(axis=0)
    p=b.f.Problem(np.arange(n),np.ones((n,n))-np.eye(n),a@x,a@y,(y*y).sum(axis=1),
         rng.normal(size=(n,1,d)),rng.normal(size=(n,1,2,d)),np.ones((n,1))/n,z,
         rng.normal(size=(n,1,f)),rng.normal(size=(n,1,2,f)))
    return b.t.Joint(p,np.broadcast_to(np.eye(d)*30.,p.gram.shape),
         rng.normal(size=(n,1,2,d)),rng.normal(size=(n,1,1,2,d)),np.arange(n)[:,None])


def test_exact_change_and_nested_support():
    real=example()
    n=b.mc.combine(real,b.t.injection(real,b.coefficients()))
    records=[]
    for k in [1,2,b.PIVOT,b.M]:
        out,q,beta=b.trace(n,k)
        b.verify_profile_span(k,out)
        assert q['error']<1.e-10
        records.append((out,beta))
    for i,rate in enumerate([1.,.5]):
        short,full=records[-2:]
        part=b.residualize_outer(n,b.PIVOT,full[1][i],short[1][i],rate)
        name=['prediction','retained'][i]
        true=full[0][name]-short[0][name]
        np.testing.assert_allclose(part['part'].sum(axis=1),true.value,atol=1.e-11)
    with pytest.raises(ValueError):
        b.upto(0)


def test_extreme_rays_and_vertices():
    v=b.rays()
    u=v[:,b.M:]
    np.testing.assert_allclose(v[:,:b.M],u.reshape(b.N,b.Z,b.M).sum(axis=1))
    rng=np.random.default_rng(1193)
    test=np.sort(rng.random((b.Z,b.M)),axis=1)[:,::-1].ravel()
    factor=np.linalg.solve(u,test)
    assert factor.min()>0.
    for n in [5,22,44]:
        signal=rng.normal(size=n)
        signal[0]=1.
        value=rng.normal(size=n)
        threshold=.5
        cand=list(s.vertices(signal,value,threshold))
        for i,j,w,o,h in cand:
            assert 0.<=w<=1. and o>=threshold
            assert np.isclose(signal[i]*w+signal[j]*(1.-w),o)
            assert np.isclose(value[i]*w+value[j]*(1.-w),h)
        for sign in [-1.,1.]:
            answer=linprog(sign*value,A_ub=-signal[None],b_ub=[-threshold],
                      A_eq=np.ones((1,n)),b_eq=[1.])
            assert answer.success
            np.testing.assert_allclose(min(q[4]*sign for q in cand),answer.fun,atol=1.e-10)


def test_simultaneous_and_refit():
    systems=r.cases(example(5566))
    actual,influence=r.derivatives(systems)
    n=len(influence)
    np.testing.assert_allclose(actual,r.evaluate(systems,np.ones(n)),atol=1.e-11)
    direction=np.linspace(-1.,.8,n)
    eps=2.e-5
    diff=(r.evaluate(systems,1.+eps*direction)-r.evaluate(systems,1.-eps*direction))/(2.*eps)
    np.testing.assert_allclose(diff,np.einsum('g,gif->if',direction,influence),rtol=1.e-6,atol=1.e-8)
    check=list(s.simultaneous(actual[0],influence[:,0],seed=9,draws=999))
    assert len(check)==len(r.FIELDS) and check[0]['cutoff']>1.9
    with pytest.raises(ValueError):
        list(s.simultaneous(actual[0],influence[:,0]*0.))
