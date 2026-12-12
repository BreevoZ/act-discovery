"""Z1. Compute divergence-free antisymmetric filters on two restricted complete graphs."""
import ctypes as ct
from functools import lru_cache
import numpy as np
from .edge_accumulate import compile_local,F64,rejected
from .proximity import radial_indices
from .geometry import ARCMIN

SCALE=np.array([6.,12.,24.,48.,96.])
COMBINE=np.array([0.,1.,.25,.0625,0.])
GAP=5.
ANGLE=3.
NAMES=['s6','s12','s24','s48','s96','all_angles','all_radial','all_both','unprojected']


@lru_cache(maxsize=1)
def native():
    lib=compile_local('cycle')
    i,d=ct.c_int,ct.c_double
    lib.radial_sum.argtypes=[i,F64,d,F64]
    lib.radial_sum.restype=i
    lib.cycle_sum.argtypes=[i,F64,F64,d,d,d,F64,F64]
    lib.cycle_sum.restype=i
    return lib


def solve(flux,missing,limit=100):
    """Complete Laplacian minus missing edges. Return the zero-mean potential for each column."""
    n=len(flux)
    size=max(1.,abs(flux).max())
    if abs(flux.sum(axis=0)).max()>1.e-8*size:
        raise ValueError('Invalid divergence')
    b=flux-flux.mean(axis=0)
    a=b/n
    for it in range(1,limit+1):
        delta=b+missing(a)-n*a
        err=abs(delta).max()/size
        if err<=5.e-13:
            return a,it,err
        a+=delta/n
        a-=a.mean(axis=0)
    raise ValueError(f'Cycle solver did not converge ({err})')


def potentials(x,chi,gap=GAP,angle=ANGLE):
    n=len(x)
    flux=np.zeros((n,2,len(SCALE)))
    code=native().radial_sum(n,chi,gap,flux)
    if code:
        raise ValueError(f'Invalid redshift order ({code})')
    all_radial=flux[:,0]/n
    if gap>0:
        order,lo,hi=radial_indices(chi,chi,np.array([gap]))
        def missing(a):
            u=np.vstack((np.zeros(a.shape[1]),np.cumsum(a[order],axis=0)))
            return (hi-lo)*a-(u[hi[:,0]]-u[lo[:,0]])
        limited,steps,err=solve(flux[:,1],missing)
    else:
        limited,steps,err=all_radial,0,0.
    bad=rejected(x,None,angle)
    bad.data[1::2]=-1.
    i,j=bad.indices.reshape(-1,2).T
    r=(chi[i]-chi[j])[:,None]
    v=r/SCALE
    G=v*np.exp(-.5*v**2)*(np.abs(v)<=5.)
    # Because L is divergence free, the restricted divergence is minus the rejected one.
    B=np.c_[G-bad@all_radial,(G-bad@limited)*(np.abs(r)>=gap)]
    beta,count,residual=solve(-(bad.T@B),lambda h:bad.T@(bad@h))
    values=np.ascontiguousarray(np.c_[all_radial,limited,beta],float)
    return values,np.array([steps,err,count,residual,len(i)])


def evaluate(x,chi,pivot,gap=GAP,angle=ANGLE):
    n=len(chi)
    if not (x.shape==(n,3) and chi.shape==(n,) and n>3 and np.isfinite(chi).all()
            and np.isfinite(x).all() and 0.<=gap<500. and 0.<=angle<10800. and pivot>0.):
        raise ValueError('Invalid velocity input')
    order=np.argsort(chi,kind='stable')
    t=np.ascontiguousarray(chi[order],float)
    pos=np.ascontiguousarray(x[order],float)
    values,stats=potentials(pos,t,gap,angle)
    out=np.zeros((n,len(NAMES)))
    chord=(2.*np.sin(angle*ARCMIN*.5))**2
    code=native().cycle_sum(n,pos,t,gap,chord,pivot,values,out)
    err=abs(out.sum(axis=0)).max()/max(1.,abs(out).max())
    if code or not np.isfinite(out).all() or err>1.e-8:
        raise ValueError(f'Signed coefficients not centered ({code}, {err})')
    return out[np.argsort(order)],np.r_[stats,err]

