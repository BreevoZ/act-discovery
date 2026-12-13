"""Consistency of Z8 angular kernels, paired sampling and compressed statistics."""
import numpy as np
import pandas as pd
from actx import cmass_grid as c


def test_area_grid_and_background():
    v=c.grid(60000)
    lat=np.sin(np.deg2rad(v.dec))
    assert abs(np.mean(lat))<1.e-11
    assert np.max(abs(v.dec))<75
    np.testing.assert_allclose(np.diff(np.sort(lat)),1./30000.,atol=2.e-14)
    a=np.diff(np.sin(np.deg2rad(c.EDGES/60.)/2.)**2)
    b=a[None,:,None]*np.array([[2.,1.],[1.,1.],[5.,3.]])[:,None,:]
    np.testing.assert_allclose(c.feature(b),0.,atol=1.e-15)


def test_optical_wrap_and_controls():
    a=pd.DataFrame(dict(ra=[359.99,.01,23.3,24.1],dec=[-65.,-65.,5.,5.]))
    ref=c.rings.Counts(a.ra.values,a.dec.values,np.arange(1.,5.),c.EDGES)
    n=len(c.rl.r.g.OFFSET)
    valid=np.ones((4,n),bool)
    valid[0,1:5]=False
    valid[2,-2:]=False
    w=c.rl.r.weights(valid)
    v,u,r=c.optical(a,w,ref)
    count=ref.count(a.ra.values,a.dec.values)
    np.testing.assert_allclose(v+u,c.feature(count))
    np.testing.assert_array_equal(r,count[:,:,1].sum(axis=1))
    assert r[0]==2 and v[0,0]+u[0,0]==3.
    for i,d in a.iterrows():
        x=d.ra+c.rl.r.g.OFFSET[valid[i]]/(60.*np.cos(np.deg2rad(d.dec)))
        f=c.feature(ref.count(x,np.full(len(x),d.dec)))
        np.testing.assert_allclose(u[i],f[1:].mean(axis=0),atol=1e-13)


def test_map_pair_and_compression(monkeypatch):
    v=c.grid(2000).iloc[:901].copy().reset_index(drop=True)
    v.block=np.repeat([12003,12004,12005],[300,302,299])
    v=v.assign(C=np.where(v.ra>180.,3.,1.),weight=2.,ntile=2,north=True,z=1.42,
                 tracer=1,fraction=.83)
    n=len(c.rl.r.g.OFFSET)
    w=c.rl.r.weights(np.ones((len(v),n),bool))
    loc=np.arange(len(v)*n*2).reshape(-1,2)*1.e-7
    monkeypatch.setattr(c.rl.maps,'field',lambda sky,code,band,x:x[:,0])
    k,t=c.lensing('act',{'act':None},loc,w)
    np.testing.assert_allclose((k+t)[:,0],loc[::n,0])
    np.testing.assert_allclose(k[:,0],np.full(len(v),-n*1.e-7),atol=1e-16)
    x=np.random.default_rng(88).normal(size=(len(v),len(c.fields('act'))))
    summaries=c.reduce(v,x,np.ones(len(v)),'grid')
    assert len(summaries)==2
    np.testing.assert_allclose(summaries[0]['scatter'],np.cov(x[:300].T)*299,atol=1.e-11)
    z=c.reduce(v,x,np.ones(len(v)),'elg_high')
    h=v.C.values[:300]
    np.testing.assert_allclose(z[0]['sums'][2],(h/h.mean()-1.)@x[:300],atol=2.e-13)
