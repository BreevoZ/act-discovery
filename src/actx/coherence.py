"""Z11. Conditional line-of-sight statistics at field positions."""
from functools import lru_cache
import ctypes as ct
import numpy as np
from .selection_rings import points
from .sky_basis import F64,compile_local
from .geometry import ARCMIN

C=299792.458
EDGES=np.array([0.,2.5,5.,7.5,10.,15.,24.,36.])
COUNT=[f'n{i}' for i in range(7)]
WEIGHT=[f'w{i}' for i in range(7)]
ANGLE=['tight','middle','wide']
Z=[f'z{i}' for i in range(5)]+['zsum']
SCORE=['near','short','shoulder','far','remote','wide_near']
ALL=COUNT+WEIGHT+ANGLE+Z+SCORE
RINGS=[v for v in COUNT if v!='n3']+WEIGHT
LEVELS={'count':[],'rings':RINGS,'angle':RINGS+ANGLE,'full':RINGS+ANGLE+Z}
NAMES=LEVELS['full']+SCORE


@lru_cache(maxsize=1)
def native():
    f=compile_local('coherence').field_pairs
    f.argtypes=[ct.c_int]*4+[ct.c_double,F64,F64,
            np.ctypeslib.ndpointer(dtype=np.int64,ndim=1,flags='C_CONTIGUOUS'),F64,F64,F64,ct.c_int]
    f.restype=ct.c_int
    return f


class Sample:
    def __init__(self,t,limits=(.43,.70)):
        low,high=limits
        self.zb=np.linspace(low,high,7)
        self.edge=(2*np.sin(.5*EDGES*ARCMIN))**2
        self.step=np.sqrt(self.edge[-1])*(1.+1.e-10)
        self.side=int(2./self.step)+1
        p=points(t.ra.values,t.dec.values)
        w,z=t.w.to_numpy(float),t.z.to_numpy(float)
        if (not low<high or low<=-1 or not np.isfinite(w+z).all() or
            (z<low).any() or (z>=high).any() or (w<=0).any()):
            raise ValueError('spectral limits or weight')
        g=np.floor((1.+p)/self.step).astype(np.int64)
        if g.min()<0 or g.max()>=self.side:
            raise ValueError('grid cells')
        k=(g[:,0]*self.side+g[:,1])*self.side+g[:,2]
        self.index=np.zeros(self.side**3+1,np.int64)
        self.index[1:]=np.cumsum(np.bincount(k,minlength=self.side**3))
        self.data=np.ascontiguousarray(np.c_[p,w,z,C*np.log1p(z)][np.argsort(k,kind='stable')])

    def count(self,d,workers=5):
        p=points(d.ra.values,d.dec.values)
        out=np.zeros((len(p),len(ALL)),float)
        status=native()(len(p),len(self.data),self.side,workers,self.step,p,self.data,
                        self.index,self.edge,self.zb,out,len(ALL))
        if status or not np.isfinite(out).all():
            raise ValueError('association kernel failure')
        return out


def observations(t):
    n=t[:,:4].sum(axis=1)
    if not np.array_equal(n,n.astype(int)):
        raise ValueError('invalid projected count')
    return n.astype(int),t[:,[ALL.index(k) for k in NAMES]]


def original(t):
    """Central features for checks of unconditioned Z8 moments."""
    from .cmass_grid import feature
    rings=[]
    for j in [7,0]:
        a=t[:,j:j+7]
        rings.append(np.c_[a[:,0]+a[:,1],a[:,2]+a[:,3],a[:,4:]])
    return feature(np.stack(rings,axis=-1))


def absorb(n,d):
    """Remove count strata locally. A singleton contributes exactly zero."""
    vals,h,freq=np.unique(n,return_inverse=True,return_counts=True)
    h=h.ravel()
    a=np.zeros((len(vals),d.shape[1]))
    np.add.at(a,h,d)
    return d-(a/freq[:,None])[h],freq


def moments(block,n,x,y,keep):
    """All cells and count intercepts are local. Keep exact N<=12 checks separately."""
    if (np.any(np.diff(block)<0) or not np.isfinite(x).all() or
        not np.isfinite(y[keep]).all() or x.shape!=(len(block),len(NAMES))):
        raise ValueError('invalid table or sorting')
    edges=np.r_[0,1+np.flatnonzero(np.diff(block)),len(block)]
    out=[]
    for l,r in zip(edges[:-1],edges[1:]):
        selected=(n[l:r]>=2)&keep[l:r]
        a=n[l:r][selected]
        if not len(a):
            continue
        t=np.column_stack([x[l:r][selected],y[l:r][selected]])
        m,freq=absorb(a,t)
        if np.sum(freq-1)==0:
            continue
        j=a<=12
        main=m.T@m
        small=m[j].T@m[j]
        s=t[:,len(LEVELS['full'])]
        out.append(dict(block=block[l],n=len(a),groups=len(freq),active=np.sum(freq[freq>1]),
                        companions=s.sum(),gals=a.sum(),pairs=(s@a)/2.,peak=a.max(),
                        small_n=j.sum(),scatter=main,small=small))
    if not out:
        raise ValueError('empty coverage')
    return {k:np.array([v[k] for v in out]) for k in out[0]}
