"""Coverage, radial controls and masking tests on artificial data."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from actx import moving_radius as s

r=s.r


def example(n=730):
    rng=np.random.default_rng(885)
    tab=pd.DataFrame(dict(id=np.arange(n),ra=rng.normal(size=n)*.15+12.,
       dec=rng.normal(size=n)*.2,chi=rng.uniform(1430.,1700.,n),kind=rng.integers(1,4,n),
       weight=rng.uniform(.5,1.4,n),z=rng.uniform(.5,.9,n)))
    t=rng.uniform(.1,.9,size=(n,3,9))
    t[:,:,0]=rng.integers(3,9,size=(n,3))+np.array([0,3,6])
    t[:,:,6]=rng.integers(0,3,size=(n,1))
    t[:,:,8]*=t[:,:,0]
    x=rng.normal(size=(n,3,3))
    return rng,tab,t,x


def test_controls():
    _,a,t,x=example()
    for key in ['joint','main','shared']:
        v,rank=r.residuals(a,t,x,key)
        assert np.min(rank)>10 and np.max(rank)<len(t)
        z=[r.basis(a,t[:,k],x[:,k],key!='main') for k in range(3)]
        for j in range(3):
            q=np.column_stack(z) if key=='shared' else z[j]
            expected=x[:,j,0]-q@np.linalg.lstsq(q,x[:,j,0],rcond=1.e-10)[0]
            np.testing.assert_allclose(v[:,j],expected,atol=1.e-8)
    r1,r2=r.remove(np.eye(10),np.arange(10.))
    np.testing.assert_array_equal(r1,0.)
    assert r2==10


def test_counts():
    _,a,_,_=example(320)
    g=s.c.Grid(a,a.chi.min(),np.sqrt(1.2)*16.,24.)
    y=np.stack([s.c.Grid(a,a.chi.min(),radius,24.).evaluate(a,3.,workers=1) for radius in r.RADII],axis=1)
    full=r.optical(a,y,g)
    v=s.c.coords(a)[::3,:3]
    z=a.z.values[::3]
    cls=r.catalog(a,cKDTree(v),z)
    for j in range(0,len(a),7):
        row=a.iloc[[j]]
        np.testing.assert_array_equal(r.direct(row,g.points)[:,:,0],full[j])
        np.testing.assert_array_equal(r.direct(row,v,z),cls[j])


def test_support():
    rng,a,t,x=example()
    n=len(t)
    band=np.ones((n,3,5,13))
    band[...,3:]=rng.normal(size=band[...,3:].shape)
    band[...,2]=.2
    band[:60,2,0,1]=.9
    band[:10,1,1,1]=.799
    band[10:21,0,4,1]=.8
    spec=np.zeros((n,3,5))
    spec[:,:,2]=t[:,:,0]
    cat=rng.poisson(.3,size=(n,3,5,2))
    ans=s.empty(1,[n]*3)
    s.region(ans,a,t,x,band,spec,cat)
    np.testing.assert_array_equal(ans['n'],[n-10,n-10,n-10,n-60])
    for i in [1,2]:
        np.testing.assert_allclose(ans['total'][i],ans['total'][0])
    assert np.max(abs(ans['response']))>0.
