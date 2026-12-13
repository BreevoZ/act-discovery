"""Z24f. Direct constrained refits in cells with sparse eligibility.

Preserve validated large cells from c9a13e0. The same selection and algorithms
run from raw plate summaries when those interrupted batches are absent.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
import pandas as pd
from . import even_mask_data as d
from .compact import signature,write_csv
from .pair_reference import cached

b=d.d.b
SMALL=384
LIMIT=256
BASE=d.BASE/'stable'


def dense(e,z,q,order,penalty):
    """Solve in the null space of the edge controls without squaring their condition number."""
    row=len(e.i)
    if not 0<row<=LIMIT or len(q)!=order.n or len(q)>2*SMALL:
        raise ValueError('dense dimensions')
    a=np.eye(len(q))[e.i]-np.eye(len(q))[e.j]
    v=(z-z.mean(axis=0))/np.maximum(z.std(axis=0),1.e-4)
    u,s,_=np.linalg.svd(a@v,full_matrices=True)
    rank=int((s>max(s.max(initial=0.)*1.e-12,1.e-12)).sum())
    null=u[:,rank:]
    c=order.cumulative(a.T)
    cost=np.diag(1./e.h)+a@a.T+penalty*c.T@(order.delta[:,None]*c)
    t=a@q
    f=np.zeros(row)
    if len(null.T):
        f=null@np.linalg.solve(null.T@cost@null,null.T@t)
    r=a.T@f
    ortho=abs(z.T@r).max(initial=0.)
    residual=np.linalg.norm(null.T@(cost@f-t))/max(1.,np.linalg.norm(t))
    power=r@q
    if (ortho>2.e-8*max(1.,np.linalg.norm(r)) or residual>2.e-8
        or abs(power-f@cost@f)>1.e-8*max(1.,power)
        or not np.isfinite([power,ortho,residual]).all() or power< -1.e-9):
        raise ArithmeticError('direct angular constraints')
    return f,r,residual,ortho,rank


def small(a,q,T,penalty,e):
    row=np.zeros(len(d.META)+d.NOBS)
    row[:3]=len(a),(e.degree>0).sum(),len(e.i)
    if not len(e.i):
        return row,0.
    order=b.Order(abs(q),b.strata(a))
    z,_=b.graph.nuisance(a,q)
    f,r,res,err,_=dense(e,z,q,order,penalty)
    exposure=r@q
    if exposure>1.e-9:
        transport,_=order.measure(r)
        m=abs(q)
        row[3:len(d.META)]=[exposure,r@r,transport,abs(f)@e.theta,
                             r@(q*(m>=3.)),r@np.minimum(m*m,9.),0.,res]
        row[len(d.META):]=r@T
    elif abs(r@T).max()>1.e-6:
        raise ArithmeticError('vanishing power')
    return row,err


def edges(a):
    lo,hi,gap,_=b.graph.BANDS['primary']
    return b.graph.subset(b.graph.candidates(d.d.k.coords(a),hi),len(a),lo,hi,gap)


def fit(a,q,T,take,penalty,previous):
    size=take.sum()
    if 0<size<=SMALL:
        sub=a.iloc[take]
        e=edges(sub)
        if len(e.i)<=LIMIT:
            x,err=small(sub,q[take],T[take],penalty,e)
            return np.r_[x,1.,err]
    if previous is not None:
        if previous[0]!=size:
            raise ValueError('previous population')
        return np.r_[previous,0.,0.]
    return np.r_[d.fit(a,q,T,take,penalty),0.,0.]


def reference(a,blocks,penalty):
    prior=d.old.extra(blocks,penalty)
    for k in range(2):
        n=len(d.META)-2  # Iteration counts and numerical residuals depend on the solver.
        np.testing.assert_allclose(a[:,k,:n],prior['info'][:,k][:,d.COLUMNS[:n]],atol=1.e-7,rtol=1.e-8)
        y=a[:,k,len(d.META):].reshape(len(a),len(d.FIELDS),2)
        z=y[:,[0,3,1,2]].transpose(0,2,1)
        v=prior['total'][:,k,0]
        np.testing.assert_allclose(z.sum(axis=0),v.sum(axis=0),atol=.004,rtol=1.e-6)
        if abs(z-v).max()>5.e-4:
            raise ArithmeticError('float plate comparison')

def measurements(mode,limit=None):
    start=monotonic()
    tab,q,flags,blocks,penalty,key=d.input_data()
    if mode not in ('rotation','thin'):
        raise ValueError('experiment')
    total=len(d.m.ANGLE) if mode=='rotation' else d.REPS
    if limit is not None and not 1<=limit<=total:
        raise ValueError('prefix')
    version=signature(Path(__file__),key,SMALL,LIMIT,mode)
    by=tab.groupby('block').indices
    temp=None
    pieces=[]
    with ThreadPoolExecutor(max_workers=d.WORKERS) as pool:
        for j in range(limit or total):
            sections=[]
            for first in range(0,len(blocks),d.SEGMENT):
                batch=blocks[first:first+d.SEGMENT]
                tag=f'{j:03d}_{first:03d}.npz'
                dest=BASE/mode/tag
                def build():
                    nonlocal temp
                    if temp is None:
                        temp=d.sky.ap.sky_values(tab)
                    # This branch only reuses the exact same sparse solver and signature.
                    path=d.BASE/mode/tag
                    previous=None
                    if path.exists():
                        old=cached(path,signature(key,mode,j,batch),None)
                        np.testing.assert_array_equal(batch,old['block'])
                        previous=old['summary']
                    def area(i):
                        k=batch[i]
                        ii=by[k]
                        prev=None if previous is None else previous[i]
                        if mode=='rotation':
                            a,v,t=tab.iloc[ii],q[ii],temp[ii]
                            return np.stack([fit(a,v,t,flags[ii,j,c],penalty,
                                           None if prev is None else prev[c]) for c in range(2)])
                        ii=ii[flags[ii,0,0]]
                        a=tab.iloc[ii]
                        group=2*b.strata(a)+(q[ii]>0)
                        keep=d.thin(group,flags[ii,0,1],k,j)
                        return fit(a,q[ii],temp[ii],keep,penalty,prev)
                    return dict(block=batch,summary=np.stack(list(pool.map(area,range(len(batch))))))
                z=cached(dest,signature(version,j,batch),build)
                np.testing.assert_array_equal(z['block'],batch)
                sections.append(z['summary'])
            a=np.concatenate(sections)
            if not np.isfinite(a).all() or a.shape[-1]!=len(d.META)+d.NOBS+2:
                raise ValueError('stable summary')
            count=flags[:,j].sum(axis=0) if mode=='rotation' else flags[:,0,1].sum()
            np.testing.assert_array_equal(a[...,0].sum(axis=0),count)
            pieces.append(a)
            if temp is not None:
                print(mode,j+1,'of',total,'elapsed',round(monotonic()-start,1),flush=True)
    z=np.stack(pieces,axis=1)
    if mode=='rotation':
        reference(z[:,0,:,:-2],blocks,penalty)
    else:
        np.testing.assert_array_equal(z[...,0],np.broadcast_to(z[:,0:1,0],z[...,0].shape))
    return blocks,z[...,:len(d.META)],z[...,len(d.META):-2],z[...,-2:]


def run(mode,limit=None):
    _,x,_,solver=measurements(mode,limit)
    shape=x.shape
    flat=lambda z:z.reshape(shape[0],shape[1],-1)
    rows=[]
    for i,label in enumerate(['ordinary','strict'] if mode=='rotation' else ['thin']):
        for j in range(shape[1]):
            direct=flat(solver[...,0])[:,j,i]>0
            err=flat(solver[...,1])[:,j,i]
            den=flat(x[...,d.ID['exposure']])[:,j,i]
            res=flat(x[...,d.ID['residual']])[:,j,i]
            rows.append(dict(mask=label,index=j,n=len(den),direct=direct.sum(),
                        direct_exposure=den[direct].sum()/den.sum(),max_direct_error=err.max(),
                        max_residual=res.max()))
    if limit is None:
        write_csv(d.OUT/f'even_mask_solver_{mode}.csv',pd.DataFrame(rows))


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['rotation','thin'])
    p.add_argument('--limit',type=int)
    opt=p.parse_args()
    run(opt.mode,opt.limit)
