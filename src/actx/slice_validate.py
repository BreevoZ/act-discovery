"""Z26a. Exact rational checks and independent finite-sample null ensembles."""
from fractions import Fraction as F
from math import comb
from itertools import permutations
import numpy as np
import pandas as pd
from . import slice_shape as st
from .conditional_data import OUT
from .compact import write_csv

SEED=6026809
TRIALS=65536


def rational(n,total):
    """Inclusion-exclusion of translated simplices using exact Dirichlet moments."""
    s=F(total)
    if not 0<s<n or n<2:
        raise ValueError('slice support')
    weight=one=two=F(0)
    a=F(2,n+1)
    b=F(4*(n+5),(n+1)*(n+2)*(n+3))
    for j in range(int(s)+1):
        x=s-j
        w=(-1)**j*comb(n,j)*x**(n-1)
        p=F(j,n)
        q=F(j*(j+1),n*(n+1))
        m=x*x*a+2*x*p
        t=x**4*b+4*x**3*p*a+4*x*x*q
        weight+=w
        one+=w*(m+j)
        two+=w*(t+2*j*m+j*j)
    if weight<=0:
        raise ArithmeticError('empty polytope')
    return one/weight-s*s/n,two/weight-(one/weight)**2


def compare():
    rows=[]
    for n in [2,3,4,5,7,9,12,16,20,32,64,100,128,256,512]:
        s=np.unique([1./64,.875,1.,1.+2**-16,n/8,n/4,n/2-1./128,n/2,.75*n,n-.875])
        y=st.moments(n,s)
        ref=np.array([rational(n,F(float(x))) for x in s],dtype=float)
        error=abs(y-ref)/ref
        np.testing.assert_allclose(y,ref,rtol=1.e-8,atol=0.)
        for x,r,a,b in zip(s,ref,y,error):
            rows.append(dict(n=n,total=x,exact_mean=r[0],exact_variance=r[1],computed_mean=a[0],
                             computed_variance=a[1],relative_mean=b[0],relative_variance=b[1]))
    return pd.DataFrame(rows)


def exact_permutation():
    rng=np.random.default_rng(SEED)
    rows=[]
    for n in range(2,9):
        x=rng.uniform(.02,.98,size=(n,2))
        v=np.array(list(permutations(range(n))))
        u=np.broadcast_to(x,(len(v),n,2)).copy()
        u[:,:,1]=x[v,1]
        s=st.from_positions(u)
        y=s[:,2]
        np.testing.assert_allclose([y.mean(),y.var()],[0.,1.],atol=1.e-12)
        np.testing.assert_allclose(np.ptp(s[:,:2],axis=0),
                                   0.,atol=2.e-12)
        rows.append(dict(n=n,permutations=len(v),mean=y.mean(),second=y@y/len(y),
                        third=np.mean(y**3),fourth=np.mean(y**4),
                        greater=(y>1.96).mean(),two_sided=(abs(y)>1.96).mean()))
    return pd.DataFrame(rows)


def tilt(rng,k,n,mode):
    if mode=='uniform':
        return rng.random((k,n,2))
    if mode=='tilted':
        slope=np.array([-5.,2.5])
    elif mode=='mixed':
        slope=rng.uniform(-9.,9.,size=(k,1,2))
    else:
        raise ValueError('an exponential tilt or a mixture is required')
    uniform=rng.random((k,n,2))
    return np.divide(np.log1p(uniform*np.expm1(slope)),slope,out=uniform.copy(),where=slope!=0.)


def reject(rng,k,n,s):
    """Uniform draw on a central slice. The last position is determined by the other n-1."""
    if not 0.<s<n or abs(s-n/2.)>1.:
        raise ValueError('central slices only')
    out=[]
    have=0
    while have<k:
        x=rng.random((min(131072,2*(k-have)+64),n-1))
        last=s-x.sum(axis=1)
        good=(last>0.)&(last<1.)
        if good.any():
            take=np.column_stack([x[good],last[good]])[:k-have]
            out.append(take)
            have+=len(take)
    return np.concatenate(out)


def describe(n,mode,values):
    mu=values.mean(axis=0)
    sg=values.std(axis=0,ddof=1)
    c=np.corrcoef(values.T)
    for i,name in enumerate('UVJ'):
        y=values[:,i]
        z=(y-mu[i])/sg[i]
        yield dict(n=n,mode=mode,term=name,draws=len(y),mean=mu[i],sd=sg[i],mc=sg[i]/np.sqrt(len(y)),
                   t=mu[i]/sg[i]*np.sqrt(len(y)),variance_mc=np.std(y*y,ddof=1)/np.sqrt(len(y)),
                   skew=np.mean(z**3),fourth=np.mean(z**4),nominal=(abs(y)>1.96).mean(),
                   uv=c[0,1],uj=c[0,2],vj=c[1,2])


def simulate(trials=TRIALS):
    records=[]
    for j,mode in enumerate(['uniform','tilted','mixed','fixed']):
        for n in [3,5,10,24,60]:
            rng=np.random.default_rng([SEED,j,n])
            parts=[]
            for first in range(0,trials,4096):
                k=min(4096,trials-first)
                if mode=='fixed':
                    x=np.stack((reject(rng,k,n,n/2.+.25),reject(rng,k,n,n/2.-.5)),axis=-1)
                else:
                    x=tilt(rng,k,n,mode)
                parts.append(st.from_positions(x))
            records.extend(describe(n,mode,np.concatenate(parts)))
    return pd.DataFrame(records)


def run():
    for key,calc in [('rational',compare),('permutation',exact_permutation),('null',simulate)]:
        t=calc()
        if not np.isfinite(t.select_dtypes('number').values).all():
            raise ArithmeticError('invalid validation')
        print(key,len(t),flush=True)
        print(t.select_dtypes('number').abs().max().to_string(),flush=True)
        write_csv(OUT/f'slice_{key}.csv',t)


if __name__=='__main__':
    run()
