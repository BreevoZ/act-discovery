"""Z4c. DESI weight definitions and lossless reductions at fixed geography."""
from itertools import combinations
import numpy as np
import pandas as pd
from astropy.io import fits
from .fetch import raw
from . import dipole_regions as r

FACTORS=['C','I','Z','R']
SUBSETS=[''.join(s) or 'unit' for n in range(5) for s in combinations(FACTORS,n)]
FULL=''.join(FACTORS)
CONDITIONS=['region','tiled','exact','narrow']


def enrich(d):
    """Join by original row position, with exact validation of the coordinates and weights."""
    a=d.copy()
    cols=['ntile','fraction','C','I','Z']
    vals=np.ones((len(a),len(cols)))
    for t,tag in enumerate(r.TAGS[:2]):
        for j,cap in enumerate(['ngc','sgc']):
            keep=(a.tracer.values==t)&(a.north.values==(j==0))
            ids=a.id.values[keep]-j*10**9
            with fits.open(raw(tag+'_'+cap),memmap=True) as f:
                x=f[1].data
                if not (np.all(ids>=0) and np.all(ids<len(x))):
                    raise ValueError('invalid row indices')
                for col in ['ra','dec','z','weight']:
                    np.testing.assert_array_equal(a[col].values[keep],x[col.upper()][ids])
                for i,key in enumerate(['NTILE','FRAC_TLOBS_TILES','WEIGHT_COMP','WEIGHT_SYS','WEIGHT_ZFAIL']):
                    vals[keep,i]=x[key][ids]
    if not np.all(np.isfinite(vals)&(vals>0)) or np.any(vals[:,1]>1.):
        raise ValueError('invalid weight column')
    a[cols]=vals
    a['ntile']=a.ntile.astype(int)
    a['R']=a.weight/(a.C*a.I*a.Z)
    return a


def multiplier(d,key):
    """C divided by its mean within a partition fixed inside each sky cell."""
    if key=='region':
        h=np.zeros(len(d),int)
    else:
        if key not in CONDITIONS:
            raise ValueError('unknown condition')
        bins=[d.ntile.values,d.north.values,np.floor(d.z.values*(20 if key=='narrow' else 10))]
        if key!='tiled':
            bins.append(d.fraction.values)
        h=pd.DataFrame(dict(enumerate(bins))).groupby(list(range(len(bins))),sort=False).ngroup().values
    size=np.bincount(h)
    c=d.C.values
    local=np.bincount(h,c)/size
    v=c/local[h]
    np.testing.assert_allclose(np.bincount(h,v),size,rtol=1.e-11)
    spread=np.bincount(h,(c-local[h])**2)
    return v,len(size),int(size[spread>1.e-12].sum())


def weights(d):
    base=np.ones(len(d))
    factors={k:d[k].values for k in FACTORS}
    for label in SUBSETS:
        x=base
        if label!='unit':
            for k in label:
                x=x*factors[k]
        if label==FULL:
            np.testing.assert_allclose(x,d.weight.values,rtol=2.e-14)
        yield label,x,0,0
    for key in CONDITIONS:
        yield key,*multiplier(d,key)


def reduce(a,w,values,parts=('all','ngc','sgc','low_z','high_z')):
    """One sky cell. Preserve per-factor sums and exposures for joint inference."""
    if a.block.nunique()!=1:
        raise ValueError('geography mix')
    y=np.column_stack(list(values.values()))
    if not np.isfinite(y).all():
        raise ValueError('nonfinite marked observable')
    for i,tag in enumerate(r.TAGS[:2]):
        use=(a.tracer.values==i)&(w[:,0]>0.)
        if use.sum()<r.MIN:
            continue
        memo={}
        for ver,s in r.split(a,tag):
            if ver not in parts:
                continue
            ix=np.flatnonzero(use&s)
            n=len(ix)
            if n<r.MIN:
                continue
            token=ix.tobytes()
            if token not in memo:
                d=a.iloc[ix]
                data=y[ix]
                m=[]
                for name,v,nb,nvar in weights(d):
                    count=v.sum()
                    m.append(dict(survey=tag,block=int(d.block.iloc[0]),n=n,scheme=name,
                            exposure=count,eff=count**2/(v@v),strata=nb,variable=nvar,
                            **dict(zip(values,(v@data)/count))))
                memo[token]=m
            for row in memo[token]:
                yield dict(part=ver,**row)
