import numpy as np
import pandas as pd
from actx.aperture_pairs import E,find,VMAX,DMAX,XMAX,LIGHT
from actx.exclusion import arcmin_mpc
from actx.geometry import vector
from actx.radius_test import limits,bin_counts,MID,FAR


def test_catalog_search():
    rng=np.random.default_rng(456766)
    n=230
    w=pd.DataFrame(dict(ra=rng.normal(0,.24,n)%360,dec=rng.normal(57.,.16,n),z=rng.uniform(.10,.73,n),
                        spec=rng.integers(0,2,n)))
    pairs=find(w,workers=1,batch=19)
    i,j=np.indices((n,n)).reshape(2,-1)
    z=w.z.values
    spec=w.spec.values
    v=LIGHT*np.log1p(z)
    valid=w.z.between(.12,.7).values
    ok=valid[i]&valid[j]&(spec[i]==1)&((spec[j]==0)|(i<j))&(abs(v[i]-v[j])<VMAX)
    i,j=i[ok],j[ok]
    sep=abs(vector(w.ra.values[i],w.dec.values[i],w.ra.values[j],w.dec.values[j]))
    distance=sep/arcmin_mpc((z[i]+z[j])*.5)
    aperture=arcmin_mpc(z)*E(z)**(-1./3.)
    take=((spec[j]==1)&(distance<DMAX))|(sep/np.maximum(aperture[i],aperture[j])<XMAX)
    assert len(pairs['i'])==take.sum()
    assert set(zip(pairs['i'],pairs['j']))==set(zip(i[take],j[take]))


def test_histogram_and_deletion():
    x=np.array([.952,1.032,.982,1.031,.952])
    v=np.array([5100.,-10780.,-24001.,35700.,11001.])
    b=np.array([1,2,2,4,1])
    r,h=bin_counts(x,v,b,.1*x,1.,12,MID,FAR)
    np.testing.assert_equal(h[:,:,:,0].sum(axis=2),[[2,2],[1,2],[1,1],[2,1]])
    np.testing.assert_allclose(h[0,:,:,1].sum(),.1*x[:-1].sum())


def test_aperture_recovery():
    r=np.arange(24)*.01+.885
    h=np.empty((3,2,len(r),2))
    for j in range(2):
        height=1+j+.15*(r<1)
        y=height+(r-1)*np.where(r<1,.3,-.26)
        h[:,j,:,0]=y*r
        h[:,j,:,1]=y*r*(.18+j)
    v=limits(r,h,1.)
    np.testing.assert_allclose(v[0,:,0],[1.15,2.15,1.,2.])
    np.testing.assert_allclose(v[0,:,1]/v[0,:,0],[.18,1.18,.18,1.18])
