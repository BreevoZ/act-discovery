"""Z17. Joint aperture and velocity-scale moments on the original Z1 and Z2 samples."""
from pathlib import Path
import numpy as np
import pandas as pd
from . import velocity_data as vd,velocity_aperture as va,velocity_proxy as vp
from . import blackbody as bb,cycle
from .compact import signature
from .pair_reference import cached
from .fetch import DATA

BASE=vd.FOLDER/'compact'/'velocity_shape'
OUT=vd.OUT
TAGS=tuple(vd.PIVOT)
PROXIES=['mean','primary','s6','s12','s24','s48','s96']
MAPS=['B']+va.COLUMNS
RADII=va.RADII
PARTS=['all','strict']


def key(tag):
    if tag not in TAGS:
        raise ValueError('sample')
    return signature(tag,Path(__file__),*[Path(m.__file__) for m in (vd,va,vp,bb,cycle)],
                     *[Path(m.__file__).with_suffix('.cpp') for m in (va,cycle)],
                     DATA/'checksums.json',DATA/'range_checksums.json',
                     vd.path(tag),bb.path(tag),va.path(tag),vp.path(tag),
                     MAPS,PROXIES,RADII,PARTS)


def build(tag):
    table=vd.sample(tag)
    b=bb.read(tag,table)
    t=va.read(tag,table)
    pr=vp.load(tag,table)
    if not (np.isfinite(b).all() and np.isfinite(t).all() and np.isfinite(pr['score']).all()):
        raise ValueError('nonfinite mark')
    names=vp.COLUMNS
    score=np.column_stack([np.ones(len(table)),pr['score'][:,[names.index(i) for i in PROXIES[1:]]]])
    block=pr['block']
    n=np.zeros((len(PARTS),len(block)),np.int64)
    sums=np.zeros((len(PARTS),len(block),len(PROXIES),len(MAPS),len(RADII)))
    mean=np.zeros(n.shape+(len(PROXIES),))
    gram=np.zeros(mean.shape+(len(PROXIES),))
    by=table.groupby('block').indices
    strict=table.strict.to_numpy(bool)
    for i,k in enumerate(block):
        ids=by[k]
        for j,ix in enumerate((ids,ids[strict[ids]])):
            q=score[ix]
            n[j,i]=len(ix)
            if not len(ix):
                continue
            sky=np.concatenate((b[ix,None,:],t[ix].transpose(0,2,1)),axis=1)
            sums[j,i]=(q.T@sky.reshape(len(q),-1)).reshape(sums.shape[2:])
            mean[j,i]=q.sum(axis=0)
            gram[j,i]=q.T@q
    np.testing.assert_array_equal(n[0],pr['n'])
    np.testing.assert_allclose(mean[0,:,1:]/n[0,:,None],0.,atol=1.e-8)
    np.testing.assert_allclose(gram[0].diagonal(axis1=1,axis2=2)/n[0,:,None],1.,atol=2.e-10)
    if n.min()<=0:
        raise ValueError('empty cell')
    return dict(block=block,n=n,sums=sums,mean=mean,gram=gram)


def verify(tag,z):
    """Every original profile is paired with a prior independent reduction."""
    n=z['n'][0]
    x=z['sums'][0]
    v=x.sum(axis=0)/n.sum()
    scores=(x-n[:,None,None,None]*v)/n.sum()
    se=np.sqrt(np.sum(scores*scores,axis=0)*len(n)/(len(n)-1))
    rows=[]
    for name in ['velocity_aperture','blackbody_aperture']:
        old=pd.read_csv(OUT/f'{name}.csv')
        for a in old[old.survey==tag].itertuples():
            if name=='velocity_aperture':
                proxy,field=a.proxy,a.map
            else:
                proxy,field=('mean' if a.mode=='mean' else 'primary'),a.field
            if field not in MAPS or proxy not in PROXIES:
                continue
            k=PROXIES.index(proxy),MAPS.index(field),list(RADII).index(a.radius)
            if a.n!=n.sum() or a.groups!=len(n):
                raise ValueError('different support')
            rows.append([v[k],se[k],a.value,a.se])
    check=np.array(rows)
    expected=(len(PROXIES)-1)*(len(MAPS)-1)*len(RADII)+2*len(MAPS)*len(RADII)
    if len(check)!=expected:
        raise ValueError('missing prior checks')
    np.testing.assert_allclose(check[:,:2],check[:,2:],rtol=2.e-10,atol=2.e-12)
    return len(rows),float(np.max(abs(check[:,:2]-check[:,2:])))


def load(tag):
    z=cached(BASE/f'{tag}.npz',key(tag),lambda:build(tag))
    rows,error=verify(tag,z)
    print(tag,'old comparisons',rows,'max abs change',error,'N',z['n'].sum(axis=1),flush=True)
    return z


if __name__=='__main__':
    for tag in TAGS:
        load(tag)
