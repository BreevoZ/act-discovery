"""Z10. Exact grouped self-contribution and conditional half-splits of the reference."""
from functools import lru_cache
import ctypes as ct
import numpy as np
from . import selection_rings as sr, cmass_grid as cg
from .sky_basis import F64,compile_local

SEED=891720
DRAWS=32
AREA=np.diff(np.sin(.5*cg.EDGES*cg.ARCMIN)**2)
RINGS=np.vstack([np.eye(4),-AREA[:4]/AREA[-1]])


@lru_cache(maxsize=1)
def fn():
    f=compile_local('thin_reference').grouped_pairs
    integer=np.ctypeslib.ndpointer(dtype=np.int64,ndim=1,flags='C_CONTIGUOUS')
    signs=np.ctypeslib.ndpointer(dtype=np.int8,ndim=2,flags='C_CONTIGUOUS')
    f.argtypes=[ct.c_int]*6+[ct.c_double,F64,F64,signs,integer,integer,F64,F64,F64]
    f.restype=ct.c_int
    return f


class MarkedReference:
    def __init__(self,r,signs=None):
        if signs is None:
            signs=2*np.random.default_rng(SEED).integers(2,size=(len(r),DRAWS),dtype=np.int8)-1
        if len(r)>2000000 or signs.ndim!=2 or not 1<=signs.shape[1]<=64 or len(signs)!=len(r):
            raise ValueError('split size')
        if not np.isin(signs,[-1,1]).all():
            raise ValueError('split labels')
        a=sr.points(r.ra.values,r.dec.values)
        self.sq=(2.*np.sin(.5*cg.EDGES*cg.ARCMIN))**2
        self.step=max(.01,np.sqrt(self.sq[-1])*(1+1.e-10))
        self.side=int(2./self.step)+1
        k=np.floor((1.+a)/self.step).astype(np.int64)
        if k.min()<0 or k.max()>=self.side or not np.isfinite(r.w.values).all():
            raise ValueError('invalid reference')
        ix=(k[:,0]*self.side+k[:,1])*self.side+k[:,2]
        self.offset=np.zeros(self.side**3+1,np.int64)
        self.offset[1:]=np.bincount(ix,minlength=self.side**3).cumsum()
        order=np.argsort(ix,kind='stable')
        self.signs=np.ascontiguousarray(signs[order],np.int8)
        self.pool=np.ascontiguousarray(np.column_stack([a,r.w.values])[order],float)

    def accumulate(self,d,first,workers=5):
        t=sr.points(d.ra.values,d.dec.values)
        start=np.ascontiguousarray(first,np.int64)
        if start.ndim!=1 or len(start)<2 or start[0]!=0 or start[-1]!=len(t) or np.any(np.diff(start)<1):
            raise ValueError('group boundaries')
        k=self.signs.shape[1]
        counts=np.zeros((len(d),5,k+1))
        mom=np.zeros((len(start)-1,6,5))
        if fn()(len(t),len(self.pool),len(mom),self.side,workers,k,self.step,
                t,self.pool,self.signs,self.offset,start,self.sq,counts,mom):
            raise ValueError('invalid angular count')
        # Apply the spherical-area compensation after counting to minimize rounding.
        x=counts[:,:4,:]-counts[:,4:,:]*(AREA[:-1]/AREA[-1])[None,:,None]
        cov=RINGS.T@mom[:,:5,:]@RINGS
        naive=RINGS.T@(mom[:,5,:,None]*RINGS)
        return x,cov,naive
