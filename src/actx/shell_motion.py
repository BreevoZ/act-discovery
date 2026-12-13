"""Z19. Nested compensated annular scores for independent tracers."""
import ctypes as ct
from functools import lru_cache
import numpy as np
from .sky_basis import compile_local,F64,xyz

EDGE=np.array([5.,12.,24.,42.,70.])
MID=.5*(EDGE[:-1]+EDGE[1:])
WEIGHT=100.*MID[None,:]/(MID[:,None]**2+MID[None,:]**2)**1.5
I64=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')


@lru_cache(maxsize=1)
def native():
    f=compile_local('shell_motion').shell_motion
    f.argtypes=[ct.c_int]*4+[F64,F64,I64,F64,F64,F64,F64]
    f.restype=ct.c_int
    return f


def coords(d):
    return np.ascontiguousarray(np.column_stack((xyz(d.ra.values,d.dec.values),d.chi.values)),float)


def evaluate(t,s,label,workers=4):
    n,m=len(t),len(s)
    if (t.shape!=(n,4) or s.shape!=(m,4) or label.shape!=(m,) or not n or not m
            or not np.isfinite(label).all() or workers not in range(1,9)):
        raise ValueError('shell inputs')
    for a in [t,s]:
        if (not np.isfinite(a).all() or (a[:,3]<=0.).any()
                or abs((a[:,:3]**2).sum(axis=1)-1.).max()>1.e-9):
            raise ValueError('angular geometry')
    order=np.argsort(label,kind='stable')
    g=label[order]
    start=np.r_[0,np.flatnonzero(g[1:]!=g[:-1])+1,m].astype(np.int64)
    out=np.zeros((n,2,4,4))
    cov=np.zeros((n,4,4,4))
    usage=np.zeros((n,4,4))
    rc=native()(n,m,len(start)-1,workers,np.ascontiguousarray(t,float),
                np.ascontiguousarray(s[order],float),start,EDGE,out,cov,usage)
    if rc or not (np.isfinite(out).all() and np.isfinite(cov).all()):
        raise ArithmeticError(('shell reduction',rc))
    if ((usage[:,0,:]<usage[:,1,:]).any() or (usage[:,2,:]>usage[:,0,:]).any()
            or (usage[:,0,:]>usage[:,3,:]).any()):
        raise ArithmeticError('shell counts')
    return out,cov,usage


def variance(cov,weight=WEIGHT):
    """Raw proxy noise by annulus under catalog-conditional permutations."""
    v=np.einsum('nakl,ak,al->na',cov,weight,weight)
    if v.min()<-1.e-10:
        raise ArithmeticError('negative covariance')
    return np.maximum(v,0.)


def reference(t,s,label):
    """Direct vectors for a single target. Used only in checks."""
    r=t[3]*np.linalg.norm(t[:3]-s[:,:3],axis=1)
    delta=t[3]-s[:,3]
    x=abs(delta)[:,None]
    even=((x>=EDGE[:-1])&(x<EDGE[1:])).astype(float)
    odd=even*np.sign(delta[:,None])
    u=np.zeros_like(odd)
    for g in np.unique(label):
        for a,(lo,hi) in enumerate(zip(EDGE[:-1],EDGE[1:])):
            k=(label==g)&(r>=lo)
            if k.any():
                b=(r[k]<hi).astype(float)
                u[k,a]=b-b.mean()
    return u,odd,even
