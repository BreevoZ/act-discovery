import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from actx import random_radius as s


def make():
    rng=np.random.default_rng(761)
    n=860
    data=pd.DataFrame(dict(id=np.arange(n),block=15000,chi=rng.uniform(1000.,1250.,n),ra=rng.normal(size=n)*.4,
                dec=rng.normal(size=n)*.3,kind=rng.integers(0,4,n),weight=rng.uniform(.3,3.,n),
                z=rng.uniform(.48,.57,n),donor_near=np.zeros(n,bool),donor_core=np.zeros(n,bool)))
    tab=data.copy()
    tab['id']=-tab.id-1
    return rng,data,tab


def test_geometry():
    rng,parent,tab=make()
    g=s.grids(parent,tab.chi.min())
    idx,t=s.geometry(tab,g)
    assert len(idx)>200 and t[:,0,6].min()>=1.
    for k in range(0,len(idx),25):
        p=s.c.coords(tab.iloc[[idx[k]]])[0]
        for j,u in enumerate(g):
            ref=s.c.brute(p,u.points,u.radius,s.c.L,3.,same=False)
            np.testing.assert_allclose(ref,t[k,j],atol=1.e-9)
    a=tab.iloc[idx]
    real=cKDTree(s.c.points(parent.ra.values,parent.dec.values))
    fake=np.ones((len(a),3,5,13))
    cases,near,core=s.sample_labels(a,t,real,fake,fake)
    assert near.all() and core.all() and not cases['core0'].any()


def test_weighted():
    rng,parent,tab=make()
    g=s.grids(parent,tab.chi.min())
    idx,y=s.geometry(tab,g)
    t=y.copy()
    a=tab.iloc[idx]
    x=s.c.evaluate(y.reshape(-1,9)).reshape(len(y),3,3)
    net,w,v,k=s.projected(a,t,x,'weighted')
    for i in range(3):
        z=s.r.basis(a,t[:,i],x[:,i],True)
        response=x[:,i,0]
        beta=np.linalg.lstsq(z*np.sqrt(w[:,None]),response*np.sqrt(w),rcond=1.e-10)[0]
        np.testing.assert_allclose(w*(response-z@beta),net[:,i],atol=1.e-8)
    unit=s.projected(a.assign(weight=1.),t,x,'weighted')
    ordinary=s.projected(a,t,x,'joint')
    np.testing.assert_allclose(unit[0],ordinary[0],atol=1.e-8)
    np.testing.assert_allclose(v,(net**2/w[:,None]).sum(axis=0))
