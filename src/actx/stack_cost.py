"""Control loss of fixed linear predictors under training mean constraints."""
from dataclasses import dataclass
import numpy as np
from .ilc_prediction import right


def tr(x):
    return np.swapaxes(x,-1,-2)


@dataclass
class Correction:
    slope: np.ndarray
    geometry: np.ndarray
    cost: np.ndarray


def least_squares(moment,ninput):
    """Fit the no-intercept control baseline from second moments of [inputs, targets]."""
    if ninput<=0 or ninput>=moment.shape[-1] or moment.shape[-1]!=moment.shape[-2]:
        raise ValueError('moment dimensions')
    if not np.isfinite(moment).all():
        raise ValueError('nonfinite moment')
    base=moment[...,:ninput,:ninput]
    np.linalg.cholesky(base)
    return right(moment[...,ninput:,:ninput],base)


def adjust(c,m,r,columns=None):
    """Least E||delta x||² subject to M delta' = R, independently per output.

    The rows of M are selected-object input means. R has one column per
    output. The input covariance C need not be centered. Optionally limit
    the columns of the *increment*, leaving all other slopes unchanged.
    """
    d=m.shape[-1]
    if c.shape[-2:]!=(d,d) or r.shape[-2]!=m.shape[-2] or r.shape[-2]<1:
        raise ValueError('dimensions')
    if not all(np.isfinite(x).all() for x in (c,m,r)):
        raise ValueError('nonfinite moment')
    select=np.arange(d) if columns is None else np.asarray(columns)
    if (select.ndim!=1 or not np.issubdtype(select.dtype,np.integer)
        or len(np.unique(select))!=len(select) or len(select)<m.shape[-2]
        or (select<0).any() or (select>=d).any()):
        raise ValueError('adjustable coordinates')
    u=m[...,select]
    z=c[...,select,:][...,select]
    np.linalg.cholesky(z)
    dual=right(u,z)
    g=dual@tr(u)
    g=.5*(g+tr(g))
    ev=np.linalg.eigvalsh(g)
    if np.any(ev[...,0]<=1.e-12*ev[...,-1]):
        raise ValueError('insufficient response rank')
    a=right(tr(r),g)
    out=np.zeros(a.shape[:-1]+(d,))
    out[...,select]=a@dual
    return Correction(out,g,np.sum(a*tr(r),axis=-1))


def loss(slope,moment):
    """Squared errors from uncentered moments of [inputs, targets]."""
    y=slope.shape[-2]
    c=np.broadcast_to(np.eye(y),slope.shape[:-1]+(y,))
    d=np.concatenate([-slope,c],axis=-1)
    return np.sum((d@moment)*d,axis=-1)
