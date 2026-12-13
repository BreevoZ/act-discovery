"""Z5b. Projected redshift slices of independent tracers around weighted DESI samples."""
from time import monotonic
from pathlib import Path
import numpy as np
import pandas as pd
from . import velocity_data as vd, conditional_data as cd
from . import dipole_marks as dm, selection_rings as sr, local_response as lr
from .compact import write_npz,signature

FOLDER=vd.FOLDER/'compact'/'redshift'
TRACERS={'cmass':('cmass',.43,.70),'eboss':('dr16lrg',.80,1.),
         'wh_low':('wh',.43,.70),'wh_high':('wh',.80,1.),
         'desi_low':('lrg',.43,.70),'desi_high':('lrg',.80,1.),
         'desi_late':('elg',1.2,1.6)}
COLUMNS=['tracer','zbin','block','north','deep']


def sample():
    frames=[]
    for t,tag in enumerate(['lrg','elg']):
        x=vd.catalog(tag)
        x['tracer']=t
        x['block']=vd.cells(x)
        x['zbin']=np.floor(10*x.z.values).astype(int)
        # Lower edges in the two primary high-redshift samples are exclusive.
        le=.9 if t==0 else 1.2
        x.loc[x.z==le,'zbin']-=1
        frames.append(x[x.groupby('block').id.transform('size')>=300])
    a=pd.concat(frames,ignore_index=True)
    del frames
    return dm.enrich(a.sort_values(COLUMNS,ignore_index=True,kind='stable'))


def reference(key):
    tag,lo,hi=TRACERS[key]
    if tag=='wh':
        d=cd.wh_table()
        d=d.loc[d.spec==1,['ra','dec','z']].copy()
        d['w']=1.
    else:
        d=cd.spectra(tag)
    return d[(d.z>lo)&(d.z<hi)].reset_index(drop=True)


def grouping(a):
    labels=a[COLUMNS].to_numpy(dtype=np.int64)
    ids=np.r_[0,1+np.flatnonzero(np.any(labels[1:]!=labels[:-1],axis=1))]
    groups=labels[ids]
    if len(np.unique(groups,axis=0))!=len(ids):
        raise ValueError('not ordered by group')
    # Cap and depth are contained in exact strata. Check the mark sums explicitly.
    w,_,var,_=lr.strata(a.assign(z=(a.zbin+.5)/10.))
    delta=w-1.
    balance=np.add.reduceat(delta,ids)
    if np.max(abs(balance))>1.e-7:
        raise ValueError('subsets cross primary stratum boundary')
    ww=np.column_stack([np.ones(len(a)),a.weight.values,delta])
    return dict(labels=groups,exposure=np.add.reduceat(ww,ids,axis=0),
                variable=np.add.reduceat(var.astype(np.int64),ids)),ww,ids


def integrate(a,ref,weights,ids):
    sky=sr.Counts(ref.ra.values,ref.dec.values,ref.w.values)
    out=np.empty((len(ids),3,len(sr.EDGES)-1,2))
    ra=a.ra.to_numpy()
    dec=a.dec.to_numpy()
    for start in range(0,len(ids),256):
        stop=min(start+256,len(ids))
        ix=slice(ids[start],ids[stop] if stop<len(ids) else len(a))
        count=sky.count(ra[ix],dec[ix])
        for k in range(3):
            out[start:stop,k]=np.add.reduceat(count*weights[ix,k,None,None],ids[start:stop]-ids[start],axis=0)
    return out


def run(keys=tuple(TRACERS)):
    start=monotonic()
    a=sample()
    meta,w,ids=grouping(a)
    spec=signature(*(Path(mod.__file__) for mod in [vd,dm,cd,lr,sr]),
            Path(__file__),Path(sr.__file__).with_suffix('.cpp'),Path('data/checksums.json'),
            sr.EDGES,w,ids,meta['labels'],*[a[k].values for k in ['ra','dec','z','id']])
    print('centers',len(a),'cells x splits',len(ids),round(monotonic()-start,2),flush=True)
    for key in keys:
        h=signature(spec,key,TRACERS[key])
        dest=FOLDER/(key+'.npz')
        if not dest.exists():
            b=reference(key)
            v=integrate(a,b,w,ids)
            if not np.isfinite(v).all() or v[:,:2].min()<0:
                raise ValueError('invalid projected sums')
            print('pairs',key,len(b),int(v[:,0,:,1].sum()),round(monotonic()-start,1),flush=True)
            write_npz(dest,key=h,edges=sr.EDGES,objects=len(b),sums=v,**meta)
            del v,b
        with np.load(dest,allow_pickle=False) as f:
            if h!=str(f['key']):
                raise ValueError('stale count checkpoint')
            for k,val in meta.items():
                np.testing.assert_array_equal(f[k],val)
            np.testing.assert_array_equal(f['edges'],sr.EDGES)
            if f['sums'].shape!=(len(ids),3,len(sr.EDGES)-1,2):
                raise ValueError('bad count shape')
        print(key,dest.stat().st_size,round(monotonic()-start,2),flush=True)


if __name__=='__main__':
    run()
