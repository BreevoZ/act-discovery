"""Z25. Compact regional moments for the signed-label power decomposition."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
from . import velocity_square as o,velocity_shape_data as v
from .compact import signature
from .pair_reference import cached

BASE=o.BASE
OUT=o.OUT
CASES=['main','strict','trim','fine','crowding','weighted']
COLUMNS=['total','diagonal','cross','center']
FIELDS=['B','T','cib4','y4','triple','B_minus_T']
RADII=v.RADII
DIM=len(FIELDS)*len(RADII)


def design(a,q,mass,case):
    """Indicator for zero sign stands alone. Keep extra local mass terms area specific."""
    if case not in CASES or len(a)!=len(q) or not len(a):
        raise ValueError('projection support')
    z=o.pv.design(a)
    key=3*(100*np.floor(a.z.to_numpy()*10.).astype(int)+a.kind.to_numpy())+np.sign(q).astype(int)
    def indicator(values):
        levels,inv=np.unique(values,return_inverse=True)
        return np.eye(len(levels))[inv.ravel(),1:]
    z=np.column_stack([z,indicator(key),q])
    if case=='fine':
        z=np.column_stack([z,indicator(np.floor(a.chi.to_numpy()/25.))])
    if case=='crowding':
        z=np.column_stack([z,mass,mass**2])
    return z


def factors(q,d,a):
    x,p=o.product(q,a,d)
    return np.column_stack([q*q,d,x,p])


def residual(design,mark,weights):
    if (len(design)!=len(weights) or len(mark)!=len(weights) or
        not np.isfinite(weights).all() or np.any(weights<=0.)):
        raise ValueError('weights')
    scale=np.sqrt(weights)[:,None]
    z=design*scale
    values=mark*scale
    z/=np.maximum(np.linalg.norm(z,axis=0),1.e-12)
    theta,_,rank,_=np.linalg.lstsq(z,values,rcond=1.e-10)
    u=values-z@theta
    if abs(z.T@u).max()>1.e-8*max(1.,np.linalg.norm(u)):
        raise ArithmeticError('nuisance projection')
    np.testing.assert_allclose(u[:,0],u[:,1:].sum(axis=1),atol=2.e-9,rtol=1.e-10)
    return u*scale,u.T@u,rank


def plate(tag,tab):
    b=v.bb.read(tag,tab)
    fields=v.va.read(tag,tab)
    if (v.va.COLUMNS!=['tsznull','cib4','y4','triple'] or b.shape!=(len(tab),len(RADII))
        or fields.shape!=(len(tab),len(RADII),4)):
        raise ValueError('map labeling')
    h=np.concatenate([b[:,:,None],fields],axis=2).astype(float)
    h=np.concatenate([h,h[:,:,0:1]-h[:,:,1:2]],axis=2)
    if not np.isfinite(h).all():
        raise ValueError('missing plate')
    return np.ascontiguousarray(h.transpose(0,2,1).reshape(len(tab),DIM))


def region(tab,q,mark,mass,t):
    if np.max(tab.kind)>=100 or np.min(tab.kind)<0 or np.unique(tab.block).size!=1:
        raise ValueError('strata')
    rows=[]
    for case in CASES:
        use=np.ones(len(q),bool)
        if case=='strict':
            use=tab.strict.to_numpy(bool)
        if case=='trim':
            use=abs(q)<3.
        if not use.any():
            raise ValueError('empty selection')
        a=tab.iloc[use]
        z=design(a,q[use],mass[use],case)
        weight=a.weight.to_numpy() if case=='weighted' else np.ones(len(a))
        influence,gram,rank=residual(z,mark[use],weight)
        score=influence.T@t[use]
        np.testing.assert_allclose(score[0],score[1:].sum(axis=0),atol=2.e-7,rtol=1.e-9)
        # Input perturbations act through net weights including the survey weights.
        white=influence.T@influence
        rows.append(dict(rank=rank,n=len(a),gram=gram,score=score,white=white,
                         fourth=(influence**4).sum(axis=0)))
    return {name:np.stack([r[name] for r in rows]) for name in rows[0]}


def collect(tag):
    start=monotonic()
    tab,q,data,blocks,_,_=o.collect(tag)
    mark=factors(q,data['diagonal'],data['self'])
    stamp=signature(Path(__file__),o.key(tag),v.key(tag),mark,data['mass'],CASES,COLUMNS,FIELDS,RADII)
    by=tab.groupby('block').indices
    parts=[]
    t=None
    with ThreadPoolExecutor(max_workers=o.WORKERS) as pool:
        for first in range(0,len(blocks),o.CHUNK):
            batch=blocks[first:first+o.CHUNK]
            def build():
                nonlocal t
                if t is None:
                    t=plate(tag,tab)
                def single(k):
                    i=by[k]
                    return region(tab.iloc[i],q[i],mark[i],data['mass'][i],t[i])
                rows=list(pool.map(single,batch))
                print(tag,first+len(batch),'of',len(blocks),round(monotonic()-start,1),flush=True)
                return dict(block=batch,**{key:np.stack([r[key] for r in rows]) for key in rows[0]})
            p=cached(BASE/tag/f'sky_{first:04d}.npz',signature(stamp,batch),build)
            np.testing.assert_array_equal(p['block'],batch)
            parts.append(p)
    z={k:np.concatenate([p[k] for p in parts]) for k in parts[0]}
    np.testing.assert_array_equal(z['block'],blocks)
    if (not all(np.isfinite(t).all() for t in z.values()) or z['n'][:,0].sum()!=len(tab)
        or z['n'][:,1].sum()!=tab.strict.sum() or z['n'][:,2].sum()!=(abs(q)<3.).sum()):
        raise ArithmeticError('sky support')
    return z


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('tag',choices=o.SAMPLES)
    collect(p.parse_args().tag)
