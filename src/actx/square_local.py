"""Z25e. Direct optical weight measurements with nonlinear environmental controls."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
from . import square_cluster as c
from .compact import signature
from .pair_reference import cached

a=c.a
m=c.m
BASE=m.BASE/'direct'
CASES=['main','outside20','strict','trim']
Q=np.array([.05,.20,.40,.60,.80,.95])
FEATURES=['D','X','d','x','S','A','gap_D','gap_X']
# Lowercase d and x indicate K before either of the two graph projections.
SPECS={
 'proj_D':('D',['X']),'proj_X':('X',['D']),
 'bare_D':('d',['x']),'bare_X':('x',['d']),
 'direct_D':('d',['x','S']),'direct_X':('x',['d','S']),
 'smooth_D':('d',['S','x','~A']),'smooth_X':('x',['S','~A','~d']),
 'curve_D':('D',['S','X','~A']),'curve_X':('X',['S','~A','~D']),
 'four_D':('d',['x','S','D','X']),'four_X':('x',['d','S','D','X']),
 'four_P':('D',['d','x','S','X']),'four_Q':('X',['d','x','S','D']),
 'gaps_D':('d',['x','S','gap_D','gap_X']),'gaps_X':('x',['d','S','gap_D','gap_X']),
 'diff_D':('gap_D',['d','x','S','gap_X']),'diff_X':('gap_X',['d','x','S','gap_D'])}
NAMES=list(SPECS)


def values(q,data):
    D=data['diagonal']
    d=data['power']
    X,_=m.o.product(q,data['self'],D)
    S=data['local']
    x=S*S-d
    return np.column_stack([D,X,d,x,S,data['mass'],D-d,X-x])


def spline(x):
    k=np.unique(np.quantile(x,Q))
    return np.maximum(x[:,None]-k,0.)


def residual_design(tab,q,opt):
    z=m.design(tab,q,None,'main')
    p=np.column_stack([opt]+[spline(opt[:,FEATURES.index(key)]) for key in ['D','d','A']])
    z/=np.maximum(np.linalg.norm(z,axis=0),1.e-12)
    coef,_,rank,_=np.linalg.lstsq(z,p,rcond=1.e-10)
    p-=z@coef
    if abs(z.T@p).max()>1.e-8*max(1.,np.linalg.norm(p)):
        raise ArithmeticError('base nuisance rank')
    index={key:[j] for j,key in enumerate(FEATURES)}
    pos=len(FEATURES)
    for key in ['D','d','A']:
        n=len(np.unique(np.quantile(opt[:,FEATURES.index(key)],Q)))
        index['~'+key]=index[key]+list(range(pos,pos+n))
        pos+=n
    if pos!=p.shape[1]:
        raise ArithmeticError('spline knots')
    return p,index,rank


def orthogonal(r,index,verify=False):
    values=[]
    quality=[]
    for target,controls in SPECS.values():
        i=index[target][0]
        cols=sum([index[k] for k in controls],[])
        x=r[:,i]
        z=r[:,cols]
        scale=np.linalg.norm(z,axis=0)
        ok=scale>1.e-11
        z=z[:,ok]/scale[ok]
        theta,_,rank,sing=np.linalg.lstsq(z,x,rcond=1.e-10)
        u=x-z@theta
        if (np.max(abs(z.T@u),initial=0.)>1.e-8*max(1.,np.linalg.norm(u)) or
            not np.isfinite(u).all()):
            raise ArithmeticError('unstable partial projection')
        if verify:
            full=np.column_stack([z,x])
            if rank!=full.shape[1]-1 or u@u<=1.e-10:
                raise ArithmeticError('validation needs full additional rank')
        condition=sing[0]/sing[rank-1] if rank else 1.
        quality.append([rank,len(cols),condition,u@u,max(x@x,1.e-15)])
        values.append(u)
    return np.column_stack(values),np.array(quality)


def regional(tab,q,features,t,clear,verify=False):
    rows=[]
    for name,take in zip(CASES,[np.ones(len(q),bool),clear,tab.strict.values,abs(q)<3.]):
        if take.sum()<5:
            raise ValueError('too few galaxies')
        p,index,nuis=residual_design(tab.iloc[take],q[take],features[take])
        basis,r=np.linalg.qr(p,mode='reduced')
        w,diag=orthogonal(r,index)
        gram=w.T@w
        score=w.T@(basis.T@t[take])
        if verify:
            full,_=orthogonal(p,index)
            np.testing.assert_allclose(basis@w,full,atol=2.e-9,rtol=1.e-9)
            np.testing.assert_allclose(full.T@t[take],score,atol=1.e-7,rtol=1.e-8)
        if (np.min(np.diag(gram))<=1.e-10 or diag[:,2].max()>1.e8 or
                not np.isfinite(score).all()):
            raise ArithmeticError(('weak joint response',tab.block.iloc[0],name))
        rows.append(dict(rank=nuis,n=take.sum(),base=p[:,:len(FEATURES)].T@p[:,:len(FEATURES)],quality=diag,gram=gram,score=score))
    return {key:np.stack([v[key] for v in rows]) for key in rows[0]}


def collect(tag):
    start=monotonic()
    ref=c.collect(tag)
    tab,q,data,block,_,_=m.o.collect(tag)
    p=values(q,data)
    with np.load(m.o.vp.path(tag)) as f:
        rms=f['rms'][:,0].copy()
        np.testing.assert_array_equal(f['block'],block)
    # c.collect verified this cache, including the content digest and catalog inputs.
    with np.load(c.BASE/tag/'membership.npz') as h:
        mask=h['masks'][:,c.CASES.index('outside20')]
    np.testing.assert_array_equal(ref['block'],block)
    if not np.isfinite(p).all() or mask.sum()!=ref['n'][:,c.CASES.index('outside20'),0].sum():
        raise ValueError('selection integrity')
    stamp=signature(Path(__file__),Path(m.__file__),Path(c.__file__),m.o.key(tag),m.v.key(tag),
            mask,block,rms,p,Q,FEATURES,SPECS,CASES)
    by=tab.groupby('block').indices
    parts=[]
    sky=None
    with ThreadPoolExecutor(max_workers=3) as pool:
        for first in range(0,len(block),12):
            batch=block[first:first+12]
            def build():
                nonlocal sky
                if sky is None:
                    sky=m.plate(tag,tab)
                def one(k):
                    i=by[k]
                    return regional(tab.iloc[i],q[i],p[i],sky[i],mask[i],verify=k==batch[0])
                rows=list(pool.map(one,batch))
                print(tag,first+len(batch),len(block),round(monotonic()-start,1),flush=True)
                return dict(block=batch,**{k:np.stack([r[k] for r in rows]) for k in rows[0]})
            parts.append(cached(BASE/tag/f'scores_{first:04d}.npz',signature(stamp,batch),build))
    z={k:np.concatenate([p[k] for p in parts]) for k in parts[0]}
    z['rms']=rms
    np.testing.assert_array_equal(z['block'],block)
    for j in range(3):
        k=c.CASES.index(CASES[j])
        np.testing.assert_array_equal(ref['n'][:,k,0],z['n'][:,j])
        np.testing.assert_allclose(ref['d'][:,k],np.diagonal(z['gram'][:,j,:2,:2],axis1=1,axis2=2),
                                   rtol=1.e-10,atol=1.e-8)
        np.testing.assert_allclose(ref['num'][:,k],z['score'][:,j,:2][:,:,c.INDICES],rtol=1.e-9,atol=1.e-7)
    for i in range(2):
        gram=z['gram'][:,:,12+i,12+i]
        np.testing.assert_allclose(gram,z['gram'][:,:,16+i,16+i],rtol=1.e-9,atol=1.e-8)
        np.testing.assert_allclose(z['score'][:,:,12+i],z['score'][:,:,16+i],rtol=1.e-8,atol=1.e-7)
    deltas=z['quality'][...,1]-z['quality'][...,0]
    print(tag,'alias count',np.count_nonzero(deltas),'condition',z['quality'][...,2].max(),flush=True)
    return z


if __name__=='__main__':
    for code in m.o.SAMPLES:
        collect(code)
