"""Masked compact angular count moments and distinct-photon polynomial estimators."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import combinations
import argparse
import numpy as np
from .aperture import basis,H,NR
from .psf_response import quadrature
from .photons import centers,measurement,CONFIG,read
from .fetch import DERIVED
from .measure import read_sample

MODES=np.arange(1,5)
VARIANTS=['baseline','no_mask','larger_mask','opt','detect']


def q(r):
    t=np.minimum(r/H,1)
    return t[:,None]**MODES*(1-t[:,None]**2)**4


@lru_cache(maxsize=1)
def targets():
    edges=np.linspace(0.,H,NR+1)
    result=[]
    for lo,hi in zip(edges,edges[1:]):
        r,w=quadrature(lo,hi,16)
        theta=np.arange(16)*np.pi/8
        z=(r[:,None]*np.exp(1j*theta)).ravel()
        b=basis(abs(z),np.angle(z),lo,hi)
        k=2*q(abs(z))*np.exp(1j*np.angle(z)[:,None]*MODES)
        result.append(b.T@(k*np.repeat(r*w*np.pi/8,16)[:,None]))
    return edges,result


def angular(z,area):
    """The same leakage projection used by the shear operator, simultaneously for four spins."""
    edges,aim=targets()
    r=abs(z)
    phi=np.angle(z)
    bins=np.searchsorted(edges,r,side='right')-1
    k=2*q(r)*np.exp(1j*phi[:,None]*MODES)
    for j,(low,high) in enumerate(zip(edges,edges[1:])):
        ix=np.flatnonzero(bins==j)
        b=basis(r[ix],phi[ix],low,high)
        bt=b.T*area[ix]
        k[ix]+=b@np.linalg.solve(bt@b,aim[j]-bt@k[ix])
    return k


def distinct(n,*terms):
    """Factorial product over mutually distinct photons, for degrees one through four."""
    num=len(terms)
    single=[n@v for v in terms]
    if num==1:
        return single[0]
    total=np.prod(single)
    for i,j in combinations(range(num),2):
        other=[single[k] for k in range(num) if k not in (i,j)]
        total-=(n@(terms[i]*terms[j]))*np.prod(other)
    if num==2:
        return total
    if num==3:
        return total+2*(n@(terms[0]*terms[1]*terms[2]))
    if num!=4:
        raise ValueError('Only through fourth order')
    for j in (1,2,3):
        i,k=[m for m in (1,2,3) if m!=j]
        total+=(n@(terms[0]*terms[j]))*(n@(terms[i]*terms[k]))
    for j in range(4):
        i,k,m=[u for u in range(4) if u!=j]
        total+=2*single[j]*(n@(terms[i]*terms[k]*terms[m]))
    return total-6*(n@(terms[0]*terms[1]*terms[2]*terms[3]))


def worker(item):
    i,b,conf=item
    meta,(idx,k,z,area,n,e,vis)=measurement(i,b,return_pixels=True,**conf)
    mat=angular(z.ravel()[idx],area.ravel()[idx])
    np.testing.assert_allclose(mat[:,1],k[:,0]+1j*k[:,1],rtol=1.e-8,atol=1.e-10)
    hit=n.ravel()[idx]>0
    ids=idx[hit]
    ph=mat[hit]*(b.EXP/e.flat[ids].astype(float)/b.CTS500)[:,None]
    counts=n.flat[ids].astype(float)
    moment=counts@ph
    power=abs(moment)**2-counts@abs(ph)**2
    low=[]
    for m in [3,4]:
        x,y,u=ph[:,m-3],ph[:,1],ph[:,m-1]
        low.append([distinct(counts,x,y),distinct(counts,x,y,u.conj()),
                    distinct(counts,x,y,x.conj(),y.conj())])
    return moment,power,np.array(low)


def process(a,label,workers,resume=False):
    meta=read(a,label)
    ok=meta.reason=='ok'
    conf=CONFIG[label].copy()
    b=centers(a,conf.pop('center','xfit')).loc[ok]
    args=[(i,r,conf) for i,r in b.iterrows()]
    results=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for j in range(0,len(args),200):
            file=DERIVED/f'higher_{label}_{j:04d}.npz'
            if resume and file.is_file():
                split=np.load(file)
                assert np.array_equal(split['detuid'],b.DETUID.values[j:j+200])
                batch=list(zip(split['X'],split['A'],split['L']))
            else:
                batch=list(pool.map(worker,args[j:j+200],chunksize=4))
                XX,AA,LL=map(np.asarray,zip(*batch))
                np.savez(file,detuid=np.asarray(b.DETUID.values[j:j+200],dtype=str),X=XX,A=AA,L=LL)
            results.extend(batch)
            print(label,len(results),'of',len(b),flush=True)
    X,A,L=map(np.asarray,zip(*results))
    np.testing.assert_allclose(X[:,1],(meta.m0.values+1j*meta.m1.values)[ok],atol=1e-11)
    np.savez(DERIVED/f'higher_{label}.npz',detuid=np.asarray(b.DETUID,dtype=str),ix=b.index,X=X,A=A,L=L)
    print('Higher angular moments',label,len(X),flush=True)


if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('--workers',type=int,default=5)
    args.add_argument('--resume',action='store_true',help='Reuse parts from this same configuration')
    args.add_argument('variants',nargs='+',choices=VARIANTS)
    cfg=args.parse_args()
    a=read_sample()
    for key in cfg.variants:
        process(a,key,cfg.workers,cfg.resume)
