"""Z18. Remove sign-specific means and matched even trends of a signed proxy."""
from dataclasses import dataclass
import numpy as np


def bins(values):
    index=np.unique(values,return_inverse=True)[1]
    return index.ravel()


def avg(a,b):
    return np.divide(a,b,out=np.zeros_like(a,dtype=float),where=b>0)


@dataclass
class Weights:
    raw:np.ndarray
    within:np.ndarray
    matched:np.ndarray
    contrast:np.ndarray
    exposure:float
    support:float
    xsum:float
    matched_n:int
    used_n:int
    strata:int
    overlaps:int


def match(q,h,width=.2):
    """Unnormalized per-galaxy weights. Use one region at a time and exclude zero q."""
    if not (len(q) and q.ndim==1 and h.shape==q.shape and width>0. and np.all(q!=0.)
            and np.isfinite(q).all() and np.isfinite(h).all()):
        raise ValueError('invalid velocity data')
    h=bins(h)
    pos=(q>0.).astype(int)
    sign=2*pos-1
    magnitude=np.floor(abs(q)/width).astype(np.int64)
    step=magnitude.max()+1
    key=h*step+magnitude
    keys,k=np.unique(key,return_inverse=True)
    k=k.ravel()
    j=2*k+pos
    count=np.bincount(j,minlength=2*len(keys)).reshape(-1,2)
    means=avg(np.bincount(j,weights=q,minlength=count.size).reshape(-1,2),count)
    H=4.*count[:,0]*count[:,1]/count.sum(axis=1)
    X=.5*(means[:,1]-means[:,0])
    g=keys//step
    hits=np.bincount(g,weights=H)
    hg=np.bincount(g,weights=H*X)
    U=X-avg(hg,hits)[g]
    # Suppress roundoff-only weights in strata with a single eligible bin.
    usable=np.bincount(g,weights=(H>0.))>1
    U[~usable[g]]=0.
    contrast=sign*H[k]/(2.*count[k,pos])
    w=contrast*U[k]
    denominator=H@(U*U)
    by=2*h+pos
    within=q-avg(np.bincount(by,weights=q),np.bincount(by))[by]
    tol=1.e-10*max(1.,denominator)
    if (np.max(abs(np.bincount(by,weights=w)))>tol or
            np.max(abs(np.bincount(k,weights=w)))>tol or
            abs(q@w-denominator)>tol or abs(w@w-denominator)>tol or
            abs(q@contrast-hg.sum())>tol):
        raise ArithmeticError('loss of matching')
    return Weights(q,within,w,contrast,denominator,H.sum(),hg.sum(),int((H[k]>0.).sum()),
                   int(np.count_nonzero(w)),int(usable.sum()),int((H>0).sum()))


def sharp(x,h,w,witness=False):
    """Support function for additive group intercepts and unit-Lipschitz trends.

    Return a value in the units of x times the unnormalized linear weights.
    Optional witness has within-group slopes in {-1,0,1} and attains this value.
    """
    if not (x.ndim==1 and len(x) and x.shape==h.shape==w.shape and np.isfinite(x).all()
            and np.isfinite(w).all() and np.isfinite(h).all()):
        raise ValueError('invalid bound inputs')
    order=np.lexsort((x,h))
    x1=x[order]
    g=h[order]
    first=np.r_[True,g[1:]!=g[:-1]]
    start=np.maximum.accumulate(np.where(first,np.arange(len(x)),0))
    accum=np.r_[0.,np.cumsum(w[order])]
    mass=accum[1:]-accum[start]
    last=np.r_[first[1:],True]
    if abs(mass[last]).max()>1.e-10*max(1.,abs(w).sum()):
        raise ValueError('unbounded group offsets')
    dx=np.where(last,0.,np.diff(x1,append=0.))
    value=abs(mass)@dx
    if not witness:
        return value
    f=np.r_[0.,np.cumsum(-np.sign(mass)*dx)[:-1]]
    result=np.empty_like(f)
    result[order]=f-f[start]
    return value,result
