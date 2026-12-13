"""Z26. Conditional distance dispersion at fixed count and total separation."""
from functools import lru_cache
import ctypes as ct
import numpy as np
from .sky_basis import compile_local,F64

LIMIT=512
I64=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')


@lru_cache(maxsize=1)
def native():
    fn=compile_local('slice_shape').slice_shape
    fn.argtypes=[ct.c_int,ct.c_int,I64,F64,F64]
    fn.restype=ct.c_int
    return fn


def moments(n,total,workers=3):
    """Mean and variance of the sum of squared deviations about the observed mean."""
    n,x=np.broadcast_arrays(n,np.asarray(total,float))
    if (n.size==0 or n.size>2**30 or not np.issubdtype(n.dtype,np.integer) or
        np.any(n<2) or np.any(n>LIMIT) or workers not in range(1,9) or
        not np.isfinite(x).all() or np.any((x<=0.)|(x>=n))):
        raise ValueError('bounded sum')
    z=np.empty(n.shape+(2,),dtype=float)
    rc=native()(n.size,workers,np.ascontiguousarray(n,np.int64),np.ascontiguousarray(x),z)
    if rc:
        raise ArithmeticError(('conditional moment',rc))
    return z


def scores(n,sums,centered,workers=3):
    """Columns U, V and J. The last column uses the observed marginal lists."""
    n=np.asarray(n)
    if (sums.shape!=n.shape+(2,) or centered.shape!=n.shape+(3,) or
       not np.isfinite(centered).all() or np.any(centered[...,:2]<=0.)):
        raise ValueError('nondegenerate margins')
    m=moments(n[...,None],sums,workers)
    t=centered[...,:2]
    if np.any(t>sums*(1.-sums/n[...,None])+1.e-10):
        raise ValueError('invalid bounded dispersion')
    r=centered[...,2]/np.sqrt(t[...,0]*t[...,1])
    if np.any(abs(r)>1.+1.e-9):
        raise ValueError('pairing')
    y=np.empty_like(centered,dtype=float)
    y[...,:2]=(t-m[...,0])/np.sqrt(m[...,1])
    y[...,2]=np.sqrt(n-1.)*r
    if not np.isfinite(y).all():
        raise ArithmeticError('nonfinite shape score')
    return y


def from_positions(uv,workers=3):
    uv=np.asarray(uv,float)
    if (uv.ndim<2 or uv.shape[-1]!=2 or not np.isfinite(uv).all() or
        uv.min()<0. or uv.max()>1.):
        raise ValueError('expected two bounded position variables')
    n=np.full(uv.shape[:-2],uv.shape[-2],int)
    x=uv-uv.mean(axis=-2,keepdims=True)
    t=(x*x).sum(axis=-2)
    c=(x[...,0]*x[...,1]).sum(axis=-1)
    return scores(n,uv.sum(axis=-2),np.concatenate([t,c[...,None]],axis=-1),workers)
