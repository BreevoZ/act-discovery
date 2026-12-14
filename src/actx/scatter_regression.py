"""Weighted slopes with arbitrary categorical intercepts and grouped sky deletions."""
from dataclasses import dataclass
import numpy as np


@dataclass
class Fit:
    value: np.ndarray
    loo: np.ndarray
    se: np.ndarray
    keys: np.ndarray
    weight: float
    center: float
    spread: float
    leverage: np.ndarray
    intercepts: np.ndarray


def grouped(values,index,n):
    v=np.zeros((n,)+values.shape[1:],float)
    np.add.at(v,index,values)
    return v


def ols(x,y,w,strata,parent):
    """Common within-stratum slopes. Recompute every intercept in each deletion."""
    x,y,w=map(lambda t:np.asarray(t,dtype=float),(x,y,w))
    if y.ndim==1:
        y=y[:,None]
    if (y.ndim!=2 or x.shape!=w.shape or len(x)!=len(y) or x.ndim!=1 or
        len(parent)!=len(x) or len(strata)!=len(x) or (w<=0.).any() or
        not all(np.isfinite(t).all() for t in [x,y,w])):
        raise ValueError('regression inputs')
    keys,j=np.unique(parent,return_inverse=True)
    labels,i=np.unique(strata,return_inverse=True)
    p,s=len(keys),len(labels)
    if p<3:
        raise ValueError('deletions')
    # A fixed global center reduces cancellation. Stratum centers are re-estimated below.
    center=w@x/w.sum()
    x=x-center
    base=np.column_stack([np.ones(len(x)),x,y])
    moments=np.concatenate([base[:,None,:],base[:,None,:]*x[:,None,None]],axis=1)
    t=grouped(w[:,None,None]*moments,j*s+i,p*s).reshape(p,s,2,-1)
    full=t.sum(axis=0,keepdims=True)
    pool=np.concatenate([full,full-t])
    weight=pool[:,:,0,:1]
    avg=np.divide(pool[:,:,0],weight,where=weight>0.,out=np.zeros_like(pool[:,:,0]))
    residual=pool[:,:,1,:]-pool[:,:,1,:1]*avg
    scatter=residual.sum(axis=1)
    scale=scatter[:,1]
    if scale.min()<=np.finfo(float).eps*max(w.sum(),scale.max())*32.:
        raise ValueError('insufficient within-stratum variation')
    b=scatter[:,2:]/scale[:,None]
    u=w*(x-avg[0,i,1])**2
    h=grouped(u,j,p)/scale[0]
    np.testing.assert_allclose(h.sum(),1.,atol=1.e-10)
    ref=avg[0,:,2:]-b[0]*(avg[0,:,1:2]+center)
    return Fit(b[0],b[1:],b[1:].std(axis=0)*np.sqrt(p-1.),keys,w.sum(),
               center,np.sqrt(scale[0]/w.sum()),h,ref)

