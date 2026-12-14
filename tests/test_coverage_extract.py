import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from actx import coverage_extract as e

g,p=e.g,e.p


def test_empty_and_nonempty_catalog_bands():
    n=7
    rng=np.random.default_rng(217)
    a=pd.DataFrame(dict(ra=rng.uniform(-.05,.05,n)%360.,dec=rng.uniform(-.1,.1,n),
                        z=rng.uniform(.55,.72,n),chi=rng.uniform(1400.,1660.,n),
                        id=np.arange(n),q=np.ones(n)))
    ra,dec=rng.uniform(-.6,.6,(2,60))
    tree=cKDTree(e.c.points(ra,dec))
    z=rng.uniform(.5,.8,len(ra))
    det=[(tree,z,ra>.1,np.zeros(len(ra),bool)),(tree,z,ra<.1,dec<.3)]
    obs=np.concatenate([e.labels(a,t) for t in det],axis=1)
    assert np.any(obs)
    for j in range(n):
        assert e.verify_labels(a.iloc[[j]],det,obs[j])<1.e-12


def test_moments_z31():
    rng=np.random.default_rng(4322)
    ans=[]
    summaries=[]
    for block in range(4):
        n=63+block
        tab=pd.DataFrame(dict(list_id=rng.integers(3,size=n),kind=rng.integers(1,5,n),
                              z=rng.uniform(.45,.85,n),q=rng.uniform(.1,1.,n)))
        a=p.blank(block)
        optical=rng.normal(size=(n,3,5,2,3))
        y=rng.normal(size=(n,*p.OBS))
        strict=rng.random(n)<.33
        p.record(a,tab,optical,y,y,strict,np.ones(n,bool))
        a['initial']=a['n'][0]
        ans.append(a)
        flags=np.ones((n,8),bool)
        flags[:,7]=strict
        sky=np.zeros((n,len(e.FIELDS),3))
        for j,name in enumerate(p.FIELDS):
            key='union' if name=='usable' else name
            sky[:,e.FIELDS.index(key)]=y[:,1,j]*(-1. if name=='usable' else 1.)
        net=np.einsum('np,npwi->nwi',e.m.CROSS[tab.list_id.values],p.compress(optical))
        v=e.moments(tab,flags,sky,net,np.zeros_like(net),[np.ones(n,bool),rng.random(n)<.6])
        summaries.append(dict(block=block,**v))
    z=p.stack(summaries)
    assert e.validate(z,p.stack(ans)).max()<1.e-12
