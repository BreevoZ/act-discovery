"""Z24f. Refit the angular estimator only at the original ACT center positions."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from . import even_mask as m,even_bound_sky as sky
from . import even_strict as old
from .pair_reference import cached
from .compact import signature

BASE=m.BASE
OUT=m.OUT
d=m.off.d
WORKERS=4
SEGMENT=24
REPS=128
SEED=720364
FIELDS=sky.ap.FIELDS
RADII=sky.ap.RADII
NOBS=len(FIELDS)*len(RADII)
META=['n','sites','pairs','exposure','energy','transport','angular','tail','even','steps','residual']
COLUMNS=[d.INFO.index(n) for n in META]
ID={name:i for i,name in enumerate(META)}


def thin(groups,labels,key,rep):
    """Resample qualifying labels without replacement within strata and signs."""
    if (groups.shape!=labels.shape or labels.dtype!=np.bool_ or rep<0 or groups.ndim!=1):
        raise ValueError('randomization inputs')
    rng=np.random.default_rng([SEED,int(key),int(rep)])
    rank=np.lexsort((rng.random(len(labels)),groups))
    initial=np.argsort(groups,kind='stable')
    out=np.zeros_like(labels)
    out[rank]=labels[initial]
    return out


def fit(tab,q,T,take,penalty):
    if not take.any():
        return np.zeros(len(META)+NOBS)
    rows,w=d.fit(tab.iloc[take],q[take],[penalty])
    score=w[:,0]@T[take]
    exposed=rows[0,d.INFO.index('exposure')]
    if exposed<=1.e-9:
        if abs(score).max()>1.e-6:
            raise ArithmeticError('vanishing power')
        score*=0.
        rows[0,d.INFO.index('exposure')]=0.
    return np.r_[rows[0,COLUMNS],score]


def input_data():
    # Masks have their own input signatures, independently checked by the builder.
    tab,q,flags,_=m.collect()
    locked=pd.read_csv(OUT/'even_bound_design.csv')
    j=d.b.choose(locked.effective.to_numpy(),locked.bound.to_numpy())
    if np.flatnonzero(locked.chosen).tolist()!=[j] or d.b.GRID[j]!=locked.penalty.iloc[j]:
        raise ValueError('locked weights')
    blocks=np.array(sorted(tab.groupby('block').indices))
    key=signature(Path(__file__),Path(m.__file__),Path(sky.ap.__file__),d.key(),sky.ap.d.d.key('lrg'),
          d.b.GRID[j],blocks,flags,META,FIELDS,RADII,REPS,SEED)
    return tab,q,flags,blocks,d.b.GRID[j],key


def measurements(mode,limit=None):
    if mode not in ['rotation','thin']:
        raise ValueError(mode)
    start=monotonic()
    tab,q,flags,blocks,penalty,key=input_data()
    total=len(m.ANGLE) if mode=='rotation' else REPS
    if limit is not None:
        if limit<1 or limit>total:
            raise ValueError('prefix')
        total=limit
    by=tab.groupby('block').indices
    temp=None
    pieces=[]
    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        for j in range(total):
            small=[]
            # By thinning replicate or rotation, with independent checkpoints within a sweep.
            for first in range(0,len(blocks),SEGMENT):
                batch=blocks[first:first+SEGMENT]
                dest=BASE/mode/f'{j:03d}_{first:03d}.npz'
                def build():
                    nonlocal temp
                    if temp is None:
                        temp=sky.ap.sky_values(tab)
                    def area(k):
                        ii=by[k]
                        if mode=='rotation':
                            a=tab.iloc[ii]
                            return np.stack([fit(a,q[ii],temp[ii],flags[ii,j,column],penalty)
                                             for column in range(2)])
                        ii=ii[flags[ii,0,0]]
                        a=tab.iloc[ii]
                        group=2*d.b.strata(a)+(q[ii]>0)
                        keep=thin(group,flags[ii,0,1],k,j)
                        return fit(a,q[ii],temp[ii],keep,penalty)
                    return dict(block=batch,summary=np.stack(list(pool.map(area,batch))))
                z=cached(dest,signature(key,mode,j,batch),build)
                np.testing.assert_array_equal(z['block'],batch)
                small.append(z['summary'])
            a=np.concatenate(small)
            if not np.isfinite(a).all():
                raise ValueError('nonfinite result')
            expected=flags[:,j].sum(axis=0) if mode=='rotation' else flags[:,0,1].sum()
            np.testing.assert_array_equal(a[...,0].sum(axis=0),expected)
            pieces.append(a)
            if temp is not None:
                print(mode,j+1,'of',total,'elapsed',round(monotonic()-start,1),flush=True)
    z=np.stack(pieces,axis=1)
    if mode=='thin':
        np.testing.assert_array_equal(z[...,0],np.broadcast_to(z[:,0:1,0],z[...,0].shape))
    else:
        reference(z[:,0],blocks,penalty)
    return blocks,z[...,:len(META)],z[...,len(META):]


def reference(a,blocks,penalty):
    # Independent full-precision center plate, with the four shared fields in Z24b order.
    prior=old.extra(blocks,penalty)
    for j,col in enumerate([0,1]):
        np.testing.assert_allclose(a[:,j,:len(META)],prior['info'][:,col][:,COLUMNS],atol=1.e-7,rtol=1.e-8)
        y=a[:,j,len(META):].reshape(len(a),len(FIELDS),2)
        z=y[:,[0,3,1,2]].transpose(0,2,1)
        np.testing.assert_allclose(z.sum(axis=0),prior['total'][:,col,0].sum(axis=0),atol=.004,rtol=1.e-6)
        if abs(z-prior['total'][:,col,0]).max()>5.e-4:
            raise ArithmeticError('float plate comparison')


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['rotation','thin'])
    p.add_argument('--limit',type=int)
    opt=p.parse_args()
    measurements(opt.mode,opt.limit)
