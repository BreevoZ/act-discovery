"""Z31. Spherical and spectroscopic survey index with bounded per-cell accumulation."""
import ctypes as ct
from functools import lru_cache
import numpy as np
from .radius_alignment import RADII
from .geometry import ARCMIN
from .selection_rings import points
from .sky_basis import F64,compile_local

WINDOWS=[(0.,12.),(12.,24.),(24.,48.),(48.,72.),(84.,108.)]
KERNELS=['quadratic','count']
LISTS=['D','A','B']
DISTANCE=108.
INNER=3.
WIDTH=24.
SCALE=2
CHUNK=250000
I32=np.ctypeslib.ndpointer(dtype=np.int32,ndim=1,flags='C_CONTIGUOUS')


@lru_cache(maxsize=1)
def native():
    np.testing.assert_array_equal(RADII,[8.,12.,16.])
    f=compile_local('pair_grid').pair_grid
    f.argtypes=[ct.c_int]*5+[ct.c_double]*3+[F64,F64,I32,F64]
    f.restype=ct.c_int
    return f


def values(ra,dec,chi):
    x,y,r=[np.asarray(v,dtype=float) for v in (ra,dec,chi)]
    if (not len(x) or x.ndim!=1 or x.shape!=y.shape or x.shape!=r.shape or
         not np.isfinite(x+y+r).all() or (abs(y)>90.).any() or r.min()<=100. or r.max()>8000.):
        raise ValueError('spherical inputs')
    x=x%360.
    return np.where(x>=360.,0.,x),y,r


def weights(u):
    return np.stack([np.sqrt(5.)*(6.*u**2-6.*u+1.),np.ones_like(u)],axis=-1)


class Grid:
    """Order memory by Dec, radius and RA. No persistent neighbor lists."""
    def __init__(self,parts,scale=SCALE,step=WIDTH):
        n=sum(map(len,parts))
        if (n==0 or n>2**30 or not isinstance(scale,int) or not 1<=scale<=8 or
             not 4.<=step<=128. or any(len(f)==0 for f in parts)):
            raise ValueError('grid size')
        lo=min(f.chi.min() for f in parts)
        hi=max(f.chi.max() for f in parts)
        if not (lo>100 and hi<=8000.):
            raise ValueError('coordinate bounds')
        self.step=step
        self.base=np.floor(lo/step)*step
        self.layers=1+int(np.floor((hi-self.base)/step))
        self.scale=scale
        nx,ny=360*scale,180*scale
        size=nx*ny*self.layers
        if size>125000000:
            raise ValueError('cell index reservation')
        raw=np.empty((n,6))
        index=np.empty(n,np.int32)
        start=0
        for f in parts:
            for offset in range(0,len(f),CHUNK):
                tab=f.iloc[offset:offset+CHUNK]
                idx=slice(start,start+len(tab))
                ra,dec,chi=values(tab.ra.values,tab.dec.values,tab.chi.values)
                x=np.floor(ra*scale).astype(np.int32)
                y=np.minimum(np.floor((90.+dec)*scale).astype(np.int32),ny-1)
                z=np.floor((chi-self.base)/step).astype(np.int32)
                if (x.max()>=nx or y.min()<0 or z.min()<0 or z.max()>=self.layers):
                    raise ArithmeticError('cell bounds')
                index[idx]=(y*self.layers+z)*nx+x
                raw[idx,:3]=points(ra,dec)
                raw[idx,3]=chi
                raw[idx,4]=tab.q.values
                raw[idx,5]=tab.list_id.values
                if (not np.isfinite(raw[idx]).all() or raw[idx,4].min()<=0. or
                    not np.isin(raw[idx,5],[0.,1.,2.]).all()):
                    raise ValueError('survey weights')
                start+=len(tab)
        self.ptr=np.zeros(size+1,dtype=np.int32)
        np.cumsum(np.bincount(index,minlength=size),out=self.ptr[1:])
        if start!=n or self.ptr[-1]!=n:
            raise ValueError('incomplete cells')
        self.rows=raw[np.argsort(index,kind='stable')]

    def measure(self,ra,dec,chi,threads=1):
        x,y,r=values(ra,dec,chi)
        if threads not in range(1,9) or len(r)>200000:
            raise ValueError('batch bounds')
        a=np.ascontiguousarray(np.column_stack([points(x,y),r,x,y]),dtype=np.float64)
        out=np.zeros((len(r),3,5,2,3))
        inner=(2.*np.sin(.5*INNER*ARCMIN))**2
        rc=native()(len(r),len(self.rows),self.scale,self.layers,threads,self.base,self.step,
                    inner,a,self.rows,self.ptr,out)
        if rc or not np.isfinite(out).all() or (out[...,1,:]<0.).any():
            raise ArithmeticError(('pair grid',rc))
        if (np.abs(out[...,0,:])>np.sqrt(5.)*out[...,1,:]+1.e-8).any():
            raise ArithmeticError('kernel range')
        return out

    def brute(self,ra,dec,chi):
        """All reference rows, using an independent exact angle check."""
        vec=points([ra],[dec])[0]
        a=2.*chi*np.sin(.5*INNER*ARCMIN)
        bound=RADII[-1]/chi+1.e-9
        out=np.zeros((3,5,2,3))
        for start in range(0,len(self.rows),CHUNK):
            block=self.rows[start:start+CHUNK]
            use=np.ones(len(block),bool)
            for k in range(3):
                use&=abs(block[:,k]-vec[k])<=bound
            v=block[use]
            if not len(v):
                continue
            angle=np.arctan2(np.linalg.norm(np.cross(vec,v[:,:3]),axis=1),v[:,:3]@vec)
            distance=2.*chi*np.sin(angle*.5)
            delta=abs(v[:,3]-chi)
            for j,r in enumerate(RADII):
                annulus=(distance>=a)&(distance<r)
                for k,(low,high) in enumerate(WINDOWS):
                    take=annulus&(delta>=low)&(delta<high)
                    if take.any():
                        u=(distance[take]**2-a**2)/(r*r-a*a)
                        factor=v[take,4]*12./np.sqrt(r*r-a*a)
                        np.add.at(out[:,k,:,j],v[take,5].astype(int),factor[:,None]*weights(u))
        return out
