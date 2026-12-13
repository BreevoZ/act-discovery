import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from actx import cluster_partition as q


def test_component_calculus_and_invariance():
    rng=np.random.default_rng(601)
    m=720
    b=np.repeat(np.arange(12),60)
    n=rng.integers(2,9,size=m)
    u=rng.normal(size=(m,6))
    u[:,-1]+=u[:,1]-.32*u[:,3]+.45*u[:,-2]
    j=(u[:,0]+u[:,-1])>.5
    tags={'hit':j,'miss':~j}
    e=q.contributions(b,n,u,tags)
    L=(b*10+n)
    design=np.eye(10*b.max()+10)[L]
    v=np.column_stack([design[:,np.any(design,axis=0)],u[:,:4]])
    h=u[:,4:]-v@np.linalg.lstsq(v,u[:,4:],rcond=None)[0]
    r,t=h.T
    expected=[r[j]@t[j]/(r@r),r[j]@u[j,-1]/(r@r),r[j]@r[j]/(r@r),j.mean()]
    np.testing.assert_allclose(e['hit'].value,expected,atol=2.e-12)
    np.testing.assert_allclose((e['hit'].value+e['miss'].value)[0],r@t/(r@r))
    # Any component in the control basis is removed in every partition.
    a=u.copy()
    a[:,-1]+=v@rng.normal(size=v.shape[1])
    e2=q.contributions(b,n,a,tags)
    np.testing.assert_allclose(e['hit'].value[0],e2['hit'].value[0],atol=2.e-12)
    assert abs(e['hit'].value[1]-e2['hit'].value[1])>1.e-4
    def compute(delta):
        weight=1.+delta*(b==4)
        mat=v.T@(weight[:,None]*v)
        beta=np.linalg.solve(mat,v.T@(weight[:,None]*u[:,4:]))
        z=u[:,4:]-v@beta
        r,t=z.T
        den=weight@r**2
        return np.array([weight[j]@(r[j]*t[j])/den,weight[j]@(r[j]*u[j,-1])/den,
                         weight[j]@(r[j]**2)/den,weight[j].sum()/weight.sum()])
    num=(compute(1.e-5)-compute(-1.e-5))/2.e-5
    np.testing.assert_allclose(e['hit'].score[4],num,atol=4.e-9)
    k=b!=4
    g=q.contributions(b[k],n[k],u[k],{'hit':j[k]})
    np.testing.assert_allclose(g['hit'].value,e['hit'].deleted[4],atol=1.e-11)


def test_any_cluster_and_separation():
    a=pd.DataFrame(dict(ra=[.01,240.,12.,29.,347.],dec=[20.,-52.,0.,77.,-12.]))
    ra=[359.98,.12,240.7,346.76]
    dec=[20.,20.,-52.,-12.]
    xy=q.c.points(ra,dec)
    cat=q.Catalogs(xy,np.array([.20,.48,.55,.78]),np.array([12.,5.,7.,7.]),xy[-1:])
    m=cat.masks(a,.43,.70)
    dist=SkyCoord(a.ra,a.dec,unit='deg')[:,None].separation(SkyCoord(ra,dec,unit='deg')[None,:]).arcmin
    np.testing.assert_allclose(m['distance'],dist.min(axis=1),atol=2.e-9)
    np.testing.assert_equal(m['linked'],np.min(dist[:,1:3],axis=1)<=20.)
    np.testing.assert_equal(m['xray'],dist[:,-1]<=20.)
    np.testing.assert_equal(m['high'],dist[:,0]<=20.)
    assert m['linked'][0] and dist[0].argmin()==0


def test_round_trip_and_refit():
    rng=np.random.default_rng(109)
    m=810
    b=np.repeat(np.arange(9),90)
    n=rng.integers(2,6,size=m)
    x=rng.normal(size=(m,len(q.c.NAMES)))
    y=rng.normal(size=(m,len(q.COLUMNS)))
    r=rng.uniform(0.,90.,m)
    d=dict(distance=r,linked=(r<20.)&(x[:,0]>0.),high=r<4.,
           west=y[:,0]>0.,xray=y[:,1]<-.8)
    e=q.estimate_all(b,n,x,y,x[:,-1]>.15,d)
    u,p=q.decode(q.encode(e))
    assert u['outside20'][1]==(r>20.).sum()
    assert len(p)==12
    np.testing.assert_allclose(u['all'][0].value,e[0]['all'][0].value)
