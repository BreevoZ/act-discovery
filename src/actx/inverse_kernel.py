"""Z36. Inverse-probability corrections to the two repeated projections and their means."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path
import numpy as np
from . import thin_draw as d
from .compact import signature

c,k,p,a,sh=d.c,d.k,d.p,d.a,d.sh
D=d.D
P=d.P
HEADER=Path(k.__file__).with_suffix('.cpp')


def stamp():
    return signature(Path(__file__),Path(__file__).with_suffix('.cpp'),HEADER,c.stamp(),d.FEATURES)


@lru_cache(maxsize=1)
def native():
    if D!=16 or P!=44 or sh.SHAPE!=(4,2,11):
        raise ValueError('design dimensions')
    f=a.p.grid.compile_local('inverse_kernel',extra={'thin.hpp':HEADER.read_text()})
    f.inverse_cross.argtypes=[ct.c_int]*2+[ct.c_double]+[k.F64]*5
    f.inverse_repeat.argtypes=[ct.c_int]*4+[ct.c_double]*3+[k.F64]*7+[k.U8]+[k.F64]*2
    f.inverse_cross.restype=f.inverse_repeat.restype=ct.c_int
    return f


def checked(rows,anchors,sign):
    m,n=len(rows),len(anchors)
    if n>120000 or m>80000 or np.any(abs(sign)!=1.):
        raise ValueError('positions or masks')
    return k.checked(rows,(m,9)),k.checked(anchors,(n,11)),k.checked(sign,(m,D))


def cross(rows,anchors,sign):
    """Per-source derivative of the other endpoint's mark, summed over both roles."""
    v,w,s=checked(rows,anchors,sign)
    out=np.zeros((len(v),2,D))
    code=native().inverse_cross(len(w),len(v),c.HOLE,v,w,k.BASIS,s,out)
    if code or not np.isfinite(out).all():
        raise ArithmeticError(('two real endpoints',code))
    return out


def repeat(patch,rows,anchors,sign,coef):
    """The correction is half the repeated term evaluated on the selected half alone."""
    v,w,s=checked(rows,anchors,sign)
    ny,nx=patch.flag.shape
    if not np.isin(patch.flag,[0,1,2]).all():
        raise ValueError('flag')
    raw=np.zeros((2,P))
    out=np.zeros((2,P,2,D))
    code=native().inverse_repeat(len(w),len(v),ny,nx,k.cell.STEP,patch.dec0,c.HOLE,v,k.EDGE,w,
              k.checked(k.cell.boundaries(w[:,5]),(len(w),16)),k.checked(coef,(len(w),2,16,2)),
              k.BASIS,s,np.ascontiguousarray(patch.flag,np.uint8),raw,out)
    if code or not np.isfinite(out).all() or not np.isfinite(raw).all():
        raise ArithmeticError(('repeated source',code))
    return raw,out


def masks(sign):
    """Last two axes are parity and draw. Return both realized corrections in order −,+."""
    return np.stack([sign[...,0,:]-sign[...,1,:],sign[...,0,:]+sign[...,1,:]],axis=-2)


def sources(t0,t1,sign):
    """Coefficient on J for each source j, equal to (1±s_j)(t0_j ± t1_j)."""
    mean=t0[:,:,None]
    s=sign[:,None,:]
    return np.stack([mean+s*t1,t1+s*mean],axis=-2)
