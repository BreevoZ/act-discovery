import numpy as np
import pandas as pd
from astropy.coordinates import angular_separation
from actx.catalog import r500_arcmin
from actx.exclusion import find,half_width,QMAX,VMAX
from actx.seam_audit import crossings,disjoint


def test_catalog_search_by_brute_force():
    rng=np.random.default_rng(172681)
    z=np.r_[rng.uniform(.01,.12,120),rng.uniform(.6,.8,80),rng.uniform(1.,1.75,100)]
    w=pd.DataFrame(dict(ra=rng.uniform(-.3,.3,len(z))%360,dec=rng.uniform(-.05,.05,len(z)),
                        z=z,r500=np.round(rng.uniform(.4,1.5,len(z)),1)))
    p=find(w,batch=61)
    i,j=np.triu_indices(len(w),k=1)
    sep=np.rad2deg(angular_separation(*np.deg2rad([w.ra[i],w.dec[i],w.ra[j],w.dec[j]])))*60
    z0=.5*(z[i]+z[j])
    q=sep/r500_arcmin(z0,1000*np.maximum(w.r500.values[i],w.r500.values[j]))
    v=abs(z[i]-z[j])/half_width(z0)
    select=(q<=QMAX)&(v<=VMAX)
    assert set(map(tuple,np.sort(p[['i','j']].values,axis=1)))==set(zip(i[select],j[select]))
    np.testing.assert_allclose(np.sort(p.q),np.sort(q[select]),atol=1.e-10)


def test_circular_crossings():
    lo=np.array([-1.02,359.95,.03,4.])
    hi=np.array([.02,360.03,1.1,4.])
    u,m=crossings(lo,hi,0)
    np.testing.assert_array_equal(u,[0,0,1,2])
    np.testing.assert_array_equal(m,[359,0,0,1])
    u,m=crossings(lo,hi,.5)
    np.testing.assert_array_equal(u,[0,2])
    np.testing.assert_array_equal(m,[359,0])
    i,j=np.array([1,2,1,3,5]),np.array([2,4,5,2,6])
    take=disjoint(i,j)
    assert len(np.unique(np.r_[i[take],j[take]]))==2*take.sum()
