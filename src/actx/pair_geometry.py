"""Z16. Spherical geometry, centered kernels and four-clique sums per cell."""
import ctypes as ct
from functools import lru_cache
from dataclasses import dataclass
import numpy as np
from scipy.spatial import cKDTree
from .geometry import ARCMIN
from .sky_basis import F64,compile_local
from .disjoint import WINDOWS

FINE=26
DEFAULT=13
STATS=['W','U','V','grid_U','grid_V','grid_WY','exact_W','exact_U','exact_V','exact_WY']
I32=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')


@lru_cache(maxsize=1)
def native():
    i=ct.c_int32
    fn=compile_local('pair_geometry').project_quartets
    fn.argtypes=[i]*5+[I32]*3+[F64]*2+[I32]+[F64]*7
    fn.restype=i
    return fn


def grid_matrix(w,n):
    lo,hi,step=w
    if not (0.<lo<hi and 0.<step<=lo and 1<=n<=5000):
        raise ValueError('bad grid')
    z=(np.arange(n)[:,None]-np.arange(n)[None,:])*step
    r=abs(z)
    return np.sign(z)*np.where((r==lo)|(r==hi),.5,(r>lo)&(r<hi))


def histogram(ix,y,n):
    return np.stack([np.bincount(ix,minlength=n),np.bincount(ix,weights=y,minlength=n)])


@dataclass
class Marks:
    ix:np.ndarray
    val:np.ndarray
    center:np.ndarray
    windows:np.ndarray

    @classmethod
    def make(cls,v,y,origin,step=125.,phase=0.,joint=None):
        ix=np.floor((v-origin)/step+phase).astype(np.int32)
        if ix.min()<0 or ix.max()>=5000 or step<=0. or not np.isfinite(v+y).all():
            raise ValueError('velocity bins')
        win=np.array([(*bounds,step) for bounds in WINDOWS.values()])
        if joint is None:
            joint=histogram(ix,y,ix.max()+1)/len(ix)
        n=joint.shape[-1]
        if joint.shape!=(2,n) or n<=ix.max() or not np.isfinite(joint).all():
            raise ValueError('marginal')
        z=np.stack([joint@grid_matrix(w,n).T for w in win])
        return cls(ix,np.ascontiguousarray(np.c_[v,y],float),np.ascontiguousarray(z),win)

    def select(self,idx):
        return Marks(np.ascontiguousarray(self.ix[idx]),np.ascontiguousarray(self.val[idx]),
                     self.center,self.windows)


@dataclass
class Edges:
    n:int
    nb:int
    left:np.ndarray
    right:np.ndarray
    group:np.ndarray
    r2:np.ndarray

    @classmethod
    def make(cls,x,nb=FINE):
        n=len(x)
        if (x.shape!=(n,3) or n>1000000 or not 1<=nb<=64 or
            not np.isfinite(x).all() or np.any(abs(np.linalg.norm(x,axis=1)-1.)>2.e-12)):
            raise ValueError('positions')
        limits=2.*np.sin(.5*np.linspace(1.5,8.,nb+1)*ARCMIN)
        pairs=cKDTree(x).query_pairs(limits[-1]+1.e-13,output_type='ndarray')
        left,right=pairs.T
        r=x[left]-x[right]
        r2=np.einsum('ij,ij->i',r,r)
        group=np.searchsorted(limits**2,r2,side='right')-1
        ok=(group>=0)&(group<nb)
        use=np.where(ok)[0][np.lexsort((right[ok],left[ok]))]
        return cls(n,nb,*(a[use].astype(np.int32) for a in (left,right,group)),
                   np.ascontiguousarray(r2[use]/ARCMIN**2,float))

    def pairs(self,weight):
        w=weight[self.left]*weight[self.right]
        return np.array([np.bincount(self.group,weights=t,minlength=self.nb) for t in w.T])

    def accumulate(self,weight=None,marks=None):
        n,nb=self.n,self.nb
        if weight is None:
            weight=np.ones((n,1))
        weight=np.ascontiguousarray(weight,float)
        if (not 0<=n<=1000000 or not 1<=nb<=64 or weight.ndim!=2 or len(weight)!=n or
            np.any(weight<0.) or not np.isfinite(weight).all()):
            raise ValueError('weights')
        nw=weight.shape[1]
        if not 1<=nw<=6 or (marks is not None and not np.all(weight==1.)):
            raise ValueError('data must have unit weights')
        if marks is None:
            marks=Marks(np.zeros(n,np.int32),np.zeros((n,2)),np.zeros((0,2,1)),np.zeros((0,3)))
        h=len(marks.windows)
        nv=marks.center.shape[-1]
        if (marks.ix.shape!=(n,) or marks.val.shape!=(n,2) or marks.center.shape!=(h,2,nv)
            or marks.windows.shape!=(h,3) or h>4 or not 1<=nv<=5000 or
            not all(np.isfinite(x).all() for x in (marks.val,marks.center,marks.windows))):
            raise ValueError('mark inputs')
        m=len(self.left)
        if (m>=2**31 or self.left.shape!=(m,) or self.left.dtype!=np.int32 or
            self.right.shape!=(m,) or self.r2.shape!=(m,) or self.group.shape!=(m,) or
            not np.isfinite(self.r2).all() or (m and
            (self.left[0]<0 or self.left[-1]>=n or np.any(np.diff(self.left)<0)))):
            raise ValueError('edge inputs')
        off=np.r_[0,np.bincount(self.left,minlength=n).cumsum()].astype(np.int32)
        angular=np.zeros((nw,nb,nb))
        out=np.zeros((h,len(STATS)))
        grad=np.zeros((h,3,nv))
        count=np.zeros(nw+2)
        code=native()(n,nb,nw,h,nv,off,self.right,self.group,self.r2,weight,
                      marks.ix,marks.val,marks.center,marks.windows,angular,out,grad,count)
        if code or not all(np.isfinite(t).all() for t in (count,out,grad,angular)):
            raise ValueError('invalid cliques or inputs '+str(code))
        if (abs(angular-angular.swapaxes(1,2)).max()>1.e-8 or
            np.any(abs(angular.sum(axis=(1,2)))>1.e-8+count[2:]*1.e-10)):
            raise ValueError('angular symmetry')
        return dict(pairs=self.pairs(weight),angular=angular,total=out,grad=grad,count=count)


def coarsen(t,n):
    size=t.shape[-1]
    if not 0<n<=size or size%n or t.shape[-2]!=size:
        raise ValueError('angular bins')
    return t.reshape(t.shape[:-2]+(n,size//n,n,size//n)).sum(axis=(-3,-1))
