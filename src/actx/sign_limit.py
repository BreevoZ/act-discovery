"""Z24e. Conditional sign probability bounds, exact small groups and monotone discretization."""
from bisect import bisect_right
import ctypes as ct
from functools import lru_cache
from math import comb
import numpy as np
from .sky_basis import compile_local,F64

GAMMA=np.array([1.,1.01,1.02,1.05,1.10,1.20,1.5,2.])
EXACT=26
BITS=18
PAD=2.e-12


@lru_cache(maxsize=1)
def compiled():
    f=compile_local('sign_limit').sign_cdf
    i=ct.c_int
    f.argtypes=[i,np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS'),i,F64,i,F64]
    f.restype=i
    return f


def check(x,p):
    x=np.ascontiguousarray(x,dtype=float)
    p=np.ascontiguousarray(p,dtype=float)
    if (x.ndim!=1 or not x.size or not np.isfinite(x).all() or p.ndim!=1 or not p.size or
            not np.isfinite(p).all() or (p<.5).any() or (p>=1.).any()):
        raise ValueError('data or sign probabilities')
    return x,p


def subsets(x):
    by=[[0]]
    for w in x:
        by.append([])
        for j in range(len(by)-1,0,-1):
            by[j].extend(v+w for v in by[j-1])
    return [sorted(u) for u in by]


def integer_counts(x):
    """Meet in the middle by subset cardinality, with exact binary floating input."""
    pairs=[float(v).as_integer_ratio() for v in x]
    base=max(b for _,b in pairs)
    w=[a*(base//b) for a,b in pairs]
    threshold=-sum(v for v in w if v<0)
    m=list(map(abs,w))
    mid=len(m)//2
    left=subsets(m[:mid])
    right=subsets(m[mid:])
    count=np.zeros(len(m)+1,dtype=np.int64)
    for i,a in enumerate(left):
        for j,b in enumerate(right):
            count[i+j]+=sum(bisect_right(b,threshold-v) for v in a)
    if any(q>comb(len(m),k) for k,q in enumerate(count)):
        raise ArithmeticError('cardinality')
    return count


def exact(x,p):
    x,p=check(x,p)
    if len(x)>EXACT:
        raise ValueError('large subset enumeration')
    a=integer_counts(x)
    k=np.arange(len(x)+1)
    return ((1.-p[:,None])**k*p[:,None]**(len(x)-k))@a


def convolve(w,p,threads=3):
    if w.ndim!=1 or len(w)==0 or w.dtype!=np.int64 or not 1<=threads<=4:
        raise ValueError('integer grid')
    _,pi=check(w,p)
    out=np.empty_like(pi)
    status=compiled()(len(w),np.ascontiguousarray(w),len(pi),pi,threads,out)
    if status or not np.isfinite(out).all() or out.min()<0. or out.max()>1.+PAD:
        raise ArithmeticError(('convolution',status))
    return out


def bracket(x,p,bits=BITS):
    """Return [lower, upper], using a power of two to avoid scaling error."""
    x,p=check(x,p)
    if not 6<=bits<=22:
        raise ValueError('resolution')
    total=abs(x).sum()
    if not np.isfinite(total):
        raise ValueError('weight overflow')
    if total==0.:
        return np.ones((2,len(p)))
    exponent=int(np.frexp(total)[1])
    scaled=np.ldexp(x,bits-exponent)
    if not np.array_equal(x,np.ldexp(scaled,exponent-bits)):
        raise ArithmeticError('unsafe binary scaling')
    lo=convolve(np.ceil(scaled).astype(np.int64),p)
    hi=convolve(np.floor(scaled).astype(np.int64),p)
    if (lo>hi+PAD).any():
        raise ArithmeticError('reversed bracket')
    return np.array([np.maximum(lo-PAD,0.),np.minimum(hi+PAD,1.)])


def limit(x,gamma=GAMMA,bits=BITS):
    p=np.asarray(gamma)/(1.+np.asarray(gamma))
    x,p=check(x,p)
    if len(x)<=EXACT:
        u=exact(x,p)
        result=np.stack([u,u]).clip(0.,1.)
    else:
        result=bracket(x,p,bits)
    if (np.diff(result[:,np.argsort(p)],axis=1)<-PAD).any():
        raise ArithmeticError('probability monotonicity')
    return result
