"""Z27a. Analytic response of an annular count to the conditional shape score."""
import ctypes as ct
from functools import lru_cache
from math import comb
from fractions import Fraction as F
import numpy as np
import pandas as pd
from . import slice_validate as sv
from .compact import write_csv

ss=sv.st
SEED=702704
DECILES=np.arange(11)/10.


@lru_cache(maxsize=1)
def native():
    fn=ss.compile_local('slice_response').slice_response
    fn.argtypes=[ct.c_int]*3+[ss.I64]+[ss.F64]*4
    fn.restype=ct.c_int
    return fn


def tail(n,s,threshold,workers=3):
    """E[N_{x>=q}] and E[U N_{x>=q}] given n, s, over a common grid of q."""
    n,s=np.broadcast_arrays(n,np.asarray(s,float))
    q=np.ascontiguousarray(threshold,float)
    if (q.ndim!=1 or len(q)==0 or not np.isfinite(q).all() or q.min()<0. or q.max()>1.
       or (n<3).any() or n.size*q.size>2**27):
        raise ValueError('tail domain')
    sigma=np.ascontiguousarray(np.sqrt(ss.moments(n,s,workers)[...,1]))
    out=np.empty(n.shape+(len(q),2))
    rc=native()(n.size,len(q),workers,np.ascontiguousarray(n,np.int64),
                np.ascontiguousarray(s),sigma,q,out)
    if rc or not np.isfinite(out).all():
        raise ArithmeticError(('slice response',rc))
    return out


def bins(n,s,edges=DECILES,workers=3):
    edges=np.asarray(edges,float)
    if edges.ndim!=1 or len(edges)<2 or edges[0]!=0. or edges[-1]!=1. or (np.diff(edges)<=0.).any():
        raise ValueError('bounded ordered edges')
    result=-np.diff(tail(n,s,edges,workers),axis=-2)
    np.testing.assert_allclose(result[...,0].sum(axis=-1),n,atol=2.e-10)
    np.testing.assert_allclose(result[...,1].sum(axis=-1),0.,atol=2.e-10)
    if result[...,0].min()< -1.e-10:
        raise ArithmeticError('negative count')
    return result


def rational(n,s,q):
    """Independent translated-simplex calculation for x_1 >= q."""
    s,q=F(s),F(q)
    if not (n>=3 and 0<s<n and 0<=q<=1):
        raise ValueError('exact domain')
    mean,var=sv.rational(n,s)
    total=sum((-1)**j*comb(n,j)*(s-j)**(n-1) for j in range(int(s)+1))
    number=disp=F(0)
    for e in (0,1):
        a=F(1) if e else q
        for j in range(int(s)+1):
            z=s-j-a
            if z<=0:
                break
            mass=(-1)**(j+e)*comb(n-1,j)*z**(n-1)
            square=a*a+j+2*z*(a+j)/n+2*z*z/(n+1)
            number+=mass
            disp+=mass*(square-s*s/n-mean)
    return float(n*number/total),float(n*disp/total)/np.sqrt(float(var))


def exact():
    rolls=[]
    for n in [3,4,5,8,16,32,60,128,256,512]:
        positions=np.unique([.125,.875,1.,1.+2**-14,n/4,n/2-.125,n/2,.75*n,n-.25])
        thresholds=np.arange(9)/8.
        if n<=16:
            thresholds=np.unique(np.r_[thresholds,DECILES])
        y=tail(n,positions,thresholds)
        for i,s in enumerate(positions):
            for j,q in enumerate(thresholds):
                ref=rational(n,float(s),float(q))
                err=abs(y[i,j]-ref)
                np.testing.assert_allclose(y[i,j],ref,atol=2.e-8,rtol=2.e-10)
                rolls.append(dict(n=n,total=s,q=q,number=y[i,j,0],response=y[i,j,1],
                          ref_n=ref[0],ref_response=ref[1],error_n=err[0],error_response=err[1]))
    return pd.DataFrame(rolls)


def monte(trials=131072):
    rows=[]
    for i,n in enumerate([3,4,8,12,24]):
        for j,s in enumerate([n*.5-.625,n*.5,n*.5+.625]):
            rng=np.random.default_rng([SEED,i,j])
            ref=bins(n,s)
            mu,var=ss.moments(n,s)
            pieces=[]
            for first in range(0,trials,4096):
                size=min(4096,trials-first)
                x=sv.reject(rng,size,n,s)
                count=np.zeros((size,10))
                np.add.at(count,(np.arange(size)[:,None],(x*10).astype(int)),1.)
                score=((x*x).sum(axis=1)-s*s/n-mu)/np.sqrt(var)
                pieces.append(np.stack([count,score[:,None]*(count-ref[:,0])],axis=2))
            total=np.concatenate(pieces)
            mean=total.mean(axis=0)
            mc=total.std(axis=0,ddof=1)/np.sqrt(trials)
            for k in range(10):
                for l,field in enumerate(['number','response']):
                    delta=mean[k,l]-ref[k,l]
                    test=mc[k,l]>1.e-13
                    if not test and abs(delta)>1.e-10:
                        raise ArithmeticError('fixed variable')
                    rows.append(dict(n=n,total=s,draws=trials,lo=k/10.,hi=(k+1)/10.,
                        field=field,exact=ref[k,l],measured=mean[k,l],mc=mc[k,l],
                        t=delta/mc[k,l] if test else np.nan))
    return pd.DataFrame(rows)


def run():
    t=exact()
    print('rational',len(t),t[['error_n','error_response']].max().to_dict(),flush=True)
    q=monte()
    print('simulation',len(q),q.t.notna().sum(),q.t.abs().max(),flush=True)
    write_csv(sv.OUT/'slice_response_exact.csv',t)
    write_csv(sv.OUT/'slice_response_monte.csv',q)


if __name__=='__main__':
    run()
