import numpy as np
import pytest
from scipy.optimize import minimize
from actx import patch_velocity as p
from actx.measure import sky_blocks


def test_fixed_effects_and_gradient():
    rng=np.random.default_rng(7801)
    n=330
    z=rng.normal(size=(n,4))
    z=np.column_stack([z,np.ones(n),z[:,0]])
    xy=rng.random((n,2))
    q,_=p.residual(z,rng.normal(size=n))
    power=q@q
    for width in [60.,30.,15.]:
        k,count=p.patch(xy,width,0.)
        r,h,s,patch,rank=p.project(z,q,k,count)
        assert r@r<power
        power=r@r
        X=np.column_stack([np.eye(count)[k],z])
        real,rk=p.residual(X,q)
        assert rk==rank+np.count_nonzero(h)
        np.testing.assert_allclose(real,r,atol=1.e-11)
        y=.041*q+z@np.arange(z.shape[1])+rng.normal(size=count)[k]
        np.testing.assert_allclose(r@y/(r@r),.041,atol=1.e-12)
        nuisance=s[k]/h[k]
        np.testing.assert_allclose(nuisance@nuisance,patch)
        np.testing.assert_allclose(q@nuisance,patch)
        np.testing.assert_allclose(r@nuisance,0.,atol=1.e-12)


def test_zeros_and_invalid():
    n=36
    q=np.arange(n)-(n-1.)/2.
    r,nj,_,_,_=p.project(np.ones((n,1)),q,np.arange(n),n)
    assert not r.any() and (nj==1).all()
    with pytest.raises(ValueError):
        p.patch(np.ones((3,2)),15.,0.)
    with pytest.raises(ValueError):
        p.inverse(np.ones((2,2)))


def test_grid():
    import pandas as pd
    rng=np.random.default_rng(14242)
    tab=pd.DataFrame(dict(ra=rng.uniform(-359.,720.,800),dec=rng.uniform(-89.9,89.9,800)))
    tab['block']=sky_blocks(tab.ra.values,tab.dec.values)
    for key,part in tab.groupby('block'):
        u=p.unit_position(part,key)
        for grid in [p.GRIDS[0],p.GRIDS[-1]]:
            idx,n=p.patch(u,*grid)
            assert idx.min()>=0 and idx.max()<n


def test_minimum():
    rng=np.random.default_rng(17)
    for k in range(12):
        v=rng.normal(size=(24,3))
        d=rng.integers(1,500,24)
        s=d.sum()*v.T@(v/d[:,None])
        b=rng.normal(size=3)
        amp=d.sum()*(v@np.linalg.solve(s,b))/d
        np.testing.assert_allclose(v.T@amp,b)
        np.testing.assert_allclose(d@amp**2/d.sum(),b@np.linalg.solve(s,b))
        half=rng.uniform(.02,.6,3)
        rms,arg=p.box(s,b,half)
        sol=minimize(lambda x:x@np.linalg.solve(s,x),b,jac=lambda x:2*np.linalg.solve(s,x),
                 method='SLSQP',bounds=list(zip(b-half,b+half)),tol=1.e-14)
        np.testing.assert_allclose(rms**2,sol.fun,atol=1.e-10)
        assert (abs(arg-b)<=half+1.e-12).all()
    assert p.box(np.eye(3),np.ones(3),2*np.ones(3))[0]==0.
