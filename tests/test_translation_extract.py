import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from actx import translation_extract as ex

t,e=ex.t,ex.e


def test_tags():
    rng=np.random.default_rng(991)
    n=11
    tab=pd.DataFrame(dict(ra=rng.uniform(-.18,.18,n)%360.,dec=rng.uniform(-.05,.05,n),
                          z=rng.uniform(.61,.72,n),chi=rng.uniform(1650.,1790.,n),
                          id=np.arange(n),q=np.ones(n)))
    det=[]
    for ix in (0,3):
        a=rng.uniform(-.38,.38,(2,66))
        tree=cKDTree(ex.c.points(*a))
        z=rng.uniform(.51,.78,66)
        tags=rng.integers(0,2,(len(z),len(t.TAGS))).astype(bool)
        tags[:,0]=True
        det.append(t.Detections(tree,z,tags,z>.63,ix))
    v=t.labels(tab,det)
    assert np.any(v[:,1]) and np.any(v[:,3])
    for j in range(len(tab)):
        np.testing.assert_allclose(v[j],t.direct(tab.iloc[[j]],det),atol=1.e-12)


def test_moment_equivalence():
    n=100
    rng=np.random.default_rng(126)
    tab=pd.DataFrame(dict(q=rng.uniform(.5,1.5,n),list_id=rng.integers(3,size=n),
                     kind=rng.integers(1,5,n),z=rng.uniform(.55,.85,n)))
    nmask=t.SHIFTS+1
    main=rng.random((n,nmask))<.81
    strict=main&(rng.random((n,nmask))<.41)
    main[:,0]|=main[:,1]
    strict[:,0]|=strict[:,1]
    opt=rng.normal(size=(n,2,3))
    counts=rng.normal(size=opt.shape)
    sky=rng.normal(size=(n,len(t.FIELDS),len(t.TAGS),3))
    cross=np.einsum('nwi,nfvi->nwfv',opt@e.al.TRACE,sky)
    areas=[np.ones(n,bool),rng.random(n)<.5]
    v=ex.p.stack([ex.moments(tab,area,main,strict,sky,opt,counts,cross) for area in areas])
    old_y=np.zeros((n,len(e.FIELDS),3))
    for name,near in ex.CHECK.items():
        old_y[:,e.FIELDS.index(name)]=sky[:,t.FIELDS.index(name),0]
        old_y[:,e.FIELDS.index(near)]=sky[:,t.FIELDS.index(name),1]
    flags=np.repeat(main[:,:1],8,axis=1)
    flags[:,7]=strict[:,0]
    previous=e.moments(tab,flags,old_y,opt,counts,areas)
    prior=ex.p.stack([dict(block=3,**previous)])
    new=ex.p.stack([dict(block=3,**v,n_input=np.full(3,n),n_common=np.full(3,n),
            central=np.full((7,3),n))])
    assert ex.validate(new,prior)<1.e-12
    for j in range(1,8):
        flags[:,0],flags[:,7]=main[:,j],strict[:,j]
        orig=e.g.balance(tab,flags,areas[1])
        w=ex.weight(tab,areas[1],main,strict)
        np.testing.assert_allclose(w[:,j,:],orig[:,ex.OLD],atol=1.e-13)
