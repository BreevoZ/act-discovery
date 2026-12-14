import numpy as np
from actx import racs_survivor_spectrum as s


def test_arbitrary_crossed_deletions():
    rng=np.random.default_rng(90431)
    n=320
    x=rng.normal(size=(n,8))
    x[:,5]+=x[:,1]-2.*x[:,0]
    y=rng.normal(size=(n,3))
    cell=rng.integers(0,24,size=n)
    group=rng.integers(0,9,size=n)
    q=s.moments(x,y,cell,group)
    columns=[0,1,2,3,5]
    extra=[4,7]
    h=q.solve(columns+extra)
    for j,g in enumerate(np.r_[-1,q.groups]):
        ok=group!=g
        d=np.c_[x[:,columns+extra],np.eye(24)[cell]]
        coef=np.linalg.lstsq(d[ok],y[ok],rcond=None)[0]
        np.testing.assert_allclose(h[j],coef[:7],atol=1.e-11)
    parts,omega,outcome=q.decomposition(columns,extra)
    np.testing.assert_allclose(parts,-omega[:,:,None]*outcome,atol=1.e-12)
    np.testing.assert_allclose(parts.sum(axis=1),h[:,0]-q.solve(columns)[:,0],atol=1.e-12)


def test_omitted_slope_sign():
    rng=np.random.default_rng(9387)
    n=850
    x=rng.normal(size=n)
    prior=x*.8+rng.normal(size=n)*.45
    y=(x-.4*prior)[:,None]
    q=s.moments(np.c_[x,prior],y,np.arange(n)%9,np.arange(n)%13)
    h=q.solve([0,1])
    np.testing.assert_allclose(h[:,0,0],1.,atol=1.e-12)
    np.testing.assert_allclose(h[:,1,0],-.4,atol=1.e-12)
    delta,radio,fit=q.decomposition([0],[1])
    assert (delta>0.).all() and (radio>0.).all()


def test_absorption_only_if_constant_within_all_cells():
    import pytest
    n=60
    rng=np.random.default_rng(167)
    cell=np.arange(n)%3
    region=np.arange(n)//15
    flag=(cell==1).astype(float)
    flag[51]=1.-flag[51]
    x=np.c_[rng.normal(size=n),flag]
    y=rng.normal(size=(n,1))
    a=s.moments(x,y,cell,region)
    missing=s.absorb_flag(a,x,cell,region,1)
    np.testing.assert_equal(missing,[4])
    q=a.solve([0,1])
    np.testing.assert_allclose(q[4,0],a.solve([0])[4,0])
    a=s.moments(x,y,cell,region)
    a.X[1,1,1]=0.
    with pytest.raises(ValueError,match='still varies'):
        s.absorb_flag(a,x,cell,region,1)
