import numpy as np
from actx import microwave_shift_stats as s


def test_interpolation_support():
    grid=np.arange(4.)
    f=np.array([[2,1,-2,-3],[2,1,0,-3],[-1,1,2,-1],[0,0,0,0],[4,3,2,1]])
    n,x=s.roots(f,grid)
    np.testing.assert_array_equal(n,[1,1,2,4,0])
    np.testing.assert_allclose(x,[4./3.,2.,np.nan,np.nan,np.nan])
    np.testing.assert_allclose(s.interpolate(f,x,grid),[0.,0.,np.nan,np.nan,np.nan],atol=1.e-13)


def test_spatial_identity():
    rng=np.random.default_rng(7331)
    group=np.indices((7,3,3,2)).reshape(4,-1).T
    count=rng.integers(1,15,len(group))
    z=rng.normal(size=(len(group),2,9,4,3))
    d=dict(group=group,n=count,total=z*count[:,None,None,None,None])
    sel=s.include(group,'B_miss')
    code,w,f=s.spatial(d,sel)
    point,se,loo=s.estimates(w,f)
    for k,axis in enumerate([1,2]):
        idx=np.repeat(np.flatnonzero(sel),count[sel])
        lab=group[idx,axis]//2
        y=z[idx,:,:,:,axis].reshape(len(idx),-1)
        _,p,q,_,_=s.s.combine(group[idx,0],[(lab,y)])
        y,e,v=s.s.estimate(p,q)
        np.testing.assert_allclose(y,point[k].ravel(),atol=1.e-12)
        np.testing.assert_allclose(e,se[k].ravel(),atol=1.e-12)
        np.testing.assert_allclose(v,loo[:,k].reshape(len(code),-1),atol=1.e-12)


def test_maximum_reference():
    b=np.arange(1,6,dtype=float)
    z=np.outer(b,np.arange(3,dtype=float))
    c,lo,hi=s.simultaneous(np.zeros(3),np.array([1.,2.,1.]),z,.5)
    assert c==6.
    np.testing.assert_array_equal(lo,[-6.,-12.,-6.])
    np.testing.assert_array_equal(hi,-lo)
