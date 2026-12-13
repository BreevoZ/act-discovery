"""Z6 checks of the two coordinate branches and stratum conservation."""
import numpy as np
import pandas as pd
from actx import random_lensing as rl


def test_footprint_branches(monkeypatch):
    d=pd.DataFrame(dict(ra=[359.,12.,78.,20.],dec=[35.,-1.,-41.,25.],block=[19059,14002,8011,19002],
                        C=1.,weight=1.,upper=0,tile=1,ntile=1,north=True,tracer=0,z=.6,fraction=.1))
    monkeypatch.setattr(rl.maps,'valid',lambda sky,w:np.ones(len(w),bool))
    monkeypatch.setattr(rl.pr,'mask',lambda w:np.ones(len(w),bool))
    monkeypatch.setattr(rl.pr,'buffer',lambda ra,dec:np.full(len(ra),3.))
    for foot,ix in [('act',[0,1,2,3]),('external',[0,2])]:
        a,w,where=rl.sightlines(d,foot,{'act':{}})
        np.testing.assert_array_equal(a.index,ix)
        np.testing.assert_allclose(w.sum(axis=1),0.,atol=1e-14)
        loc=rl.maps.L.loc if foot=='act' else rl.pr.galactic
        np.testing.assert_allclose(where[::11],loc(a.ra.values,a.dec.values),atol=1e-12)
        k,v=rl.bundle(a,w,{'y':np.ones(len(a))})
        np.testing.assert_array_equal(v[:,2,1],0.)
        assert v[:,0,0].sum()==len(ix)


def test_complete_batches(monkeypatch):
    a=pd.DataFrame(dict(block=np.repeat([0,1,2,3,4],[20,50,5,16,10])))
    monkeypatch.setattr(rl,'MAX_CENTERS',30)
    groups=list(rl.batches(a))
    np.testing.assert_equal(np.concatenate([g.index.values for g in groups]),a.index.values)
    np.testing.assert_equal(np.concatenate([np.unique(g.block.values) for g in groups]),np.arange(5))


def test_group_sums():
    rng=np.random.default_rng(872)
    n=1024
    d=pd.DataFrame(dict(ntile=rng.integers(1,5,n),upper=0,block=13058,C=rng.integers(1,6,n),
                weight=rng.lognormal(size=n),tracer=1,north=True,z=rng.uniform(.5,1,n),fraction=.85))
    d['upper']=np.int8(d.z>=.8)
    d['tile']=np.minimum(3,d.ntile)
    w=(rng.random(n)>.12).astype(float)[:,None]
    y=rng.normal(size=n)
    keys,c=rl.bundle(d,w,{'f':y})
    for i,(b,t,k) in enumerate(keys):
        a=d[(d.block==b)&(d.tile==t)&(d.upper==k)&(w[:,0]>0)]
        m=a.groupby([a.ntile,np.floor(10*a.z)]).C.transform('mean').values
        weights=[np.ones(len(a)),a.weight.values,a.C.values/m-1.]
        for j,x in enumerate(weights):
            np.testing.assert_allclose(c[i,j,1],x@y[a.index],atol=1e-12)
            np.testing.assert_allclose(c[i,j,0],a.weight.sum() if j==1 else len(a))
