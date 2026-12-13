"""Z20. Conditional direction balancing and a distinct-source variance contrast."""
from functools import lru_cache
import ctypes as ct
import numpy as np
from . import shell_motion as sm

EDGE=np.sort(np.r_[sm.EDGE,sm.MID])
FIELDS=['odd','even','balanced','external','self','variance','distinct','positive',
        'negative','common','one_side','pairs','eligible','abs_removed']


@lru_cache(maxsize=1)
def native():
    f=sm.compile_local('shell_balance').shell_balance
    f.argtypes=[ct.c_int]*4+[sm.F64,sm.F64,sm.I64]+[sm.F64]*3
    f.restype=ct.c_int
    return f


def moments(t,s,label,workers=4):
    if (not len(t) or not len(s) or t.shape!=(len(t),4) or s.shape!=(len(s),4)
            or label.shape!=(len(s),) or workers not in range(1,7) or not np.isfinite(label).all()):
        raise ValueError('counts')
    for x in (t,s):
        if (not np.isfinite(x).all() or (x[:,3]<=0.).any() or
                abs(np.sum(x[:,:3]**2,axis=1)-1.).max()>1.e-9):
            raise ValueError('spherical inputs')
    keys,n=np.unique(label,return_counts=True)
    order=np.argsort(label,kind='stable')
    start=np.r_[0,n.cumsum()].astype(np.int64)
    if len(n)>128 or len(t)*len(n)>10**6:
        raise ValueError('split targets into smaller chunks')
    out=np.zeros((len(t),len(n),8,2,3))
    rc=native()(len(t),len(s),len(n),workers,np.ascontiguousarray(t,float),
                np.ascontiguousarray(s[order],float),start,EDGE,sm.WEIGHT,out)
    if rc or not np.isfinite(out).all():
        raise ArithmeticError(('angular moments',rc))
    return keys,out


def coarse(counts):
    n,h,k,a,b=counts.shape
    if (k,a,b)!=(8,2,3):
        raise ValueError('radial edges')
    return counts.reshape(n,h,4,2,2,3).sum(axis=3)


def divide(x,n):
    return np.divide(x,n,out=np.zeros_like(x,dtype=float),where=n>0.)


def summary(t,mu_ext):
    """Input shape targets × classes × radial bins × two sides × three statistics."""
    if t.ndim!=5 or t.shape[-2:]!=(2,3) or mu_ext.shape!=t.shape[:-2]:
        raise ValueError('moment shapes')
    if not (np.isfinite(t).all() and np.isfinite(mu_ext).all() and (abs(mu_ext)<=1.).all()):
        raise ValueError('invalid moments')
    m,L,Q=t[...,0],t[...,1],t[...,2]
    if ((m<0).any() or (np.floor(m)!=m).any() or (Q<0.).any()
            or np.any(L*L>Q*m+1.e-9*(1.+Q*m))):
        raise ValueError('inconsistent sums and squares')
    plus,minus=m[...,0],m[...,1]
    n=plus+minus
    mult=plus*minus
    mu=divide(plus-minus,n)
    H=divide(2.*mult,n)
    D=H*((plus>=2)&(minus>=2))
    A=divide(L,m)
    def sumh(x):
        return x.sum(axis=(1,2))
    even=L.sum(axis=-1)
    odd=L[...,0]-L[...,1]
    corrected=sumh(odd-mu*even)
    np.testing.assert_allclose(corrected,sumh(H*(A[...,0]-A[...,1])),atol=1.e-10)
    # Sign variance for drawing the observed sign counts without replacement.
    sq=Q.sum(axis=-1)-divide(even*even,n)
    var=sumh(divide(4.*mult,n*(n-1))*np.maximum(0.,sq))
    # Squared coherent amplitudes with the diagonal within each sign stratum removed.
    raw_side=sumh(D[...,None]*A)**2
    pair=divide(L**2-Q,m*(m-1.))
    fact=raw_side-sumh((D**2)[...,None]*(A**2-pair))
    data=[sumh(odd),sumh(even),corrected,sumh(odd-mu_ext*even),
          sumh(Q[...,0]-Q[...,1]),var,fact[:,0]-fact[:,1],
          raw_side[:,0],raw_side[:,1],sumh(H),sumh((n>0)&(mult==0)),
          sumh(n),sumh(D),sumh(abs(mu*even))]
    ans=np.column_stack(data)
    if not np.isfinite(ans).all() or ans.shape!=(len(t),len(FIELDS)):
        raise ArithmeticError('nonfinite')
    return ans


def radial_counts(sorted_chi,z,edges):
    """Positive x uses (chi-hi,chi-lo]. Negative uses [chi+lo,chi+hi)."""
    pos=np.searchsorted(sorted_chi,z[:,None]-edges,side='right')
    neg=np.searchsorted(sorted_chi,z[:,None]+edges,side='left')
    return np.stack([-np.diff(pos,axis=1),np.diff(neg,axis=1)],axis=-1)


def external(z,lookup,local,labels,keys,edges=sm.EDGE):
    counts=np.empty((len(z),len(keys),len(edges)-1,2),int)
    for i,key in enumerate(keys):
        full=radial_counts(lookup[key],z,edges)
        base=radial_counts(np.sort(local[labels==key]),z,edges)
        counts[:,i]=full-base
    if counts.min()<0:
        raise ArithmeticError('invalid leave-out selection')
    n=counts.sum(axis=-1)
    return divide(counts[...,0]-counts[...,1],n),n
