"""Exact counts with one disjoint output row per sky direction."""
import ctypes as ct
from functools import lru_cache
import numpy as np
from .sky_basis import compile_local,F64
from .geometry import ARCMIN
from .robustness import xyz

EDGES=np.array([0,1,3,5,7,10,15,24,30,36],float)


@lru_cache(maxsize=1)
def native():
    f=compile_local('selection_rings').annular_count
    f.argtypes=[ct.c_int]*5+[ct.c_double,F64,F64,
                  np.ctypeslib.ndpointer(dtype=np.int64,ndim=1,flags='C_CONTIGUOUS'),F64,F64]
    f.restype=ct.c_int
    return f


def points(ra,dec):
    a=xyz(np.asarray(ra),np.asarray(dec))
    if (not len(a) or len(a)>2**30 or not np.isfinite(a).all() or
        not np.allclose(np.linalg.norm(a,axis=1),1.,rtol=1.e-12,atol=1.e-12)):
        raise ValueError('invalid positions')
    return np.ascontiguousarray(a,float)


class Counts:
    def __init__(self,ra,dec,w,edges=EDGES):
        self.edges=np.asarray(edges,dtype=float)
        if (self.edges.ndim!=1 or len(self.edges)<2 or self.edges[0]<0 or
            not np.all(np.diff(self.edges)>0.) or self.edges[-1]>1000):
            raise ValueError('invalid shell edges')
        self.sq=np.ascontiguousarray((2*np.sin(.5*ARCMIN*self.edges))**2)
        self.step=max(.01,np.sqrt(self.sq[-1])*(1+1.e-10))
        self.side=int(2/self.step)+1
        a=points(ra,dec)
        weight=np.asarray(w,dtype=float)
        if not np.isfinite(weight).all() or weight.shape!=(len(a),):
            raise ValueError('invalid tracer weights')
        q=np.floor((1+a)/self.step).astype(np.int64)
        if q.min()<0 or q.max()>=self.side:
            raise ValueError('grid coordinate')
        k=(q[:,0]*self.side+q[:,1])*self.side+q[:,2]
        self.offset=np.zeros(self.side**3+1,np.int64)
        self.offset[1:]=np.bincount(k,minlength=self.side**3).cumsum()
        self.data=np.ascontiguousarray(np.column_stack([a,weight])[np.argsort(k,kind='stable')])

    def count(self,ra,dec,workers=5):
        x=points(ra,dec)
        n=len(self.edges)-1
        out=np.zeros((len(x),n,2))
        if native()(len(x),len(self.data),n,self.side,workers,self.step,
                    x,self.data,self.offset,self.sq,out):
            raise ValueError('invalid count inputs or grid')
        return out
