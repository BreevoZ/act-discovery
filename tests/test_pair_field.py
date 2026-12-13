import numpy as np
import pandas as pd
import pytest
from actx import pair_field as p


def artificial(seed):
    rng=np.random.default_rng(seed)
    n=380
    tab=pd.DataFrame(dict(list_id=rng.integers(3,size=n),z=rng.uniform(.45,1.02,size=n),
       q=rng.uniform(.03,2.,size=n),kind=rng.integers(1,5,size=n)))
    optical=rng.normal(size=(n,3,5,2,3))
    optical[...,1,:]=np.abs(optical[...,1,:])
    optical[:73,0,:2,:,:]=0.
    obs=rng.normal(size=(n,)+p.OBS)
    masked=obs.copy()
    masked[:,:,:-2]*=.8
    strict=rng.random(n)<.2
    clear=rng.random(n)<.87
    return tab,optical,obs,masked,strict,clear


def test_record():
    tab,optical,obs,masked,strict,clear=artificial(154)
    x=p.blank(104)
    x['initial']=np.bincount(tab.list_id)
    for idx in [slice(None,137),slice(137,None)]:
        p.record(x,tab.iloc[idx],optical[idx],obs[idx],masked[idx],strict[idx],clear[idx])
    z=p.stack([x])
    p.validate(z,np.array([104]))
    assert z['empty'][0,0,:,2].sum()==73
    for j,take in enumerate([np.ones(len(tab),bool),strict,clear,clear,tab.z.values<.75,tab.kind.values>=3]):
        for h in range(3):
            use=(tab.list_id.values==h)&take
            y=masked if j==3 else obs
            assert x['n'][j,h]==use.sum()
            v=np.einsum('i,ijkl,imno->jklmno',tab.q.values[use],p.compress(optical[use]),y[use])
            np.testing.assert_allclose(x['cross'][j,h],v,atol=3.e-12)
            if not j:
                a=np.einsum('i,ijkal,imno->jkalmno',tab.q.values[use],optical[use],y[use])
                np.testing.assert_allclose(x['full_cross'][h],a,atol=3.e-12)
    z['cross'][0,0,1,0,1,2,0,4,1]+=10.
    with pytest.raises(AssertionError):
        p.validate(z,np.array([104]))


def test_no_neighbors():
    tab,optical,obs,masked,strict,clear=artificial(519)
    x=p.blank(13)
    x['initial']=np.bincount(tab.list_id)
    p.record(x,tab,np.zeros_like(optical),obs,masked,strict,clear)
    z=p.stack([x])
    p.validate(z,np.array([13]))
    assert not x['cross'].any()
    assert x['n'][0].sum()==len(tab)
    assert (x['empty']==x['n'][...,None]).all()
    assert x['obs'].any()


def test_audit_interface():
    from types import SimpleNamespace
    from scipy.spatial import cKDTree
    row=pd.DataFrame(dict(id=[-18],ra=[.02],dec=[.2],q=[.13],chi=[1600.],z=[.61]))
    xy=p.c.points([.13,.26,359.9],[.19,.21,.1])
    cat=SimpleNamespace(xy=xy,z=np.array([.61,.75,.61]))
    label=p.r.catalog(row,cKDTree(xy),cat.z)[0]
    assert label.sum()>0.
    p.audit_catalog(row,cat,label)
    with pytest.raises(AssertionError):
        p.audit_catalog(row,cat,label+1.)
