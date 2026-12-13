import numpy as np
import pandas as pd
import pytest
from scipy.spatial import cKDTree
from actx import cylinder_bearing as s


def test_arc_union_shared_centers_wrapping():
    i=np.array([0,0,1,1,2,2,2,3,4,4])
    phase=np.array([.98,.04,0.,.5,.2,.3,.4,.1,.15,.85])
    prob=np.array([.1,.1,.3,.1,.2,.2,.2,.23,.9,.4])
    expected=[.16,.4,.4,.23,.95,0.]  # Only (.60,.65) is uncovered at site 4.
    for offset in [0.,.1,-.005,.25,.5,.62,1.1]:
        np.testing.assert_allclose(s.union(6,i,phase+offset,prob),expected,atol=1.e-12)
    with pytest.raises(ValueError):
        s.union(4,i,phase,prob)


def test_fraction_and_exact_spherical_occupancy():
    tab=pd.DataFrame(dict(ra=[359.91],dec=[-18.],chi=[1510.],z=[.58]))
    ra=np.array([.22,.218,359.61,.06,359.852,359.85])
    dec=np.array([-18.,-18.04,-18.,-18.01,-17.70,-17.70])
    z=np.array([.55,.72,.21,.58,.60,.59])
    ref=s.c.points(ra,dec)
    tree=cKDTree(ref)
    source=s.candidates(tab,tree,z)
    pair=s.pair(tab,source,tree,18.,True)
    assert pair[0,0,0]==1. and pair[0,0,1]==.5
    ra0=np.deg2rad(tab.ra.iloc[0])
    center=s.c.points(tab.ra.values,tab.dec.values)[0]
    east=np.array([-np.sin(ra0),np.cos(ra0),0.])
    north=np.cross(center,east)
    shift=s.c.points((tab.ra.values+.3)%360.,tab.dec.values)[0]
    delta=np.arccos(center@shift)
    phase=np.arange(131072)*2.*np.pi/131072.
    xyz=(np.cos(delta)*center+np.sin(delta)*(np.cos(phase[:,None])*east+np.sin(phase[:,None])*north))
    belongs=(xyz@ref.T)>np.cos(s.TAU)
    best=belongs[:,abs(z-.58)<.03*1.58]
    expected=[belongs.any(axis=1).mean(),best.any(axis=1).mean(),
           (belongs.any(axis=1)&~best.any(axis=1)).mean(),belongs.sum(axis=1).mean(),
           best.sum(axis=1).mean()]
    np.testing.assert_allclose(pair[0,1,:5],expected,atol=.00004)
    assert pair[0,1,3]>pair[0,1,0]


def test_collapsed_or_empty_bearing():
    np.testing.assert_array_equal(s.fraction(np.array([0.,.1]),np.array([0.,0.])),[1.,0.])
    x=s.union(3,np.empty(0,int),np.empty(0),np.empty(0))
    np.testing.assert_equal(x,np.zeros(3))


def test_random_union_against_fine_azimuth_grid():
    rng=np.random.default_rng(6412)
    count=rng.integers(1,12,size=60)
    labels=np.repeat(np.arange(len(count)),count)
    phase=rng.uniform(-1.,1.,size=len(labels))
    prob=rng.uniform(.001,.45,size=len(labels))
    exact=s.union(len(count),labels,phase,prob)
    for i,n in enumerate(count):
        use=labels==i
        grid=(np.arange(16384)+.5)/16384.
        d=abs((grid[:,None]-phase[use]+.5)%1.-.5)
        direct=(d<.5*prob[use]).any(axis=1).mean()
        assert abs(exact[i]-direct)<=n/16384.


def test_empty_inner_ring_has_no_significance():
    from actx import cylinder_bearing_stats as st
    rng=np.random.default_rng(721)
    n=18
    values=rng.random((n,1,2,len(s.FIELDS)))
    values[:,0,0,6]=0.
    num=rng.normal(size=(n,1,1,4,2,len(s.FIELDS)))*values[:,:,None,None]
    z=dict(block=np.arange(n)+12000,means=values,size=np.full((n,1,2),41),
           power=np.ones((n,1,1,4)),score=num)
    data=list(st.summary(z,0,0,1))
    inner=next(row for row in data if row['width']==6 and row['role']=='measured' and row['field']=='inner')
    assert inner['nonempty']==inner['value']==0
    assert np.isnan(inner['p']) and np.isnan(inner['se'])
