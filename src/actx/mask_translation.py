"""Z39. Translate the ACT source exclusions by exact integer pixels in right ascension."""
import ctypes as ct
from functools import lru_cache
import numpy as np
from . import coverage_gate as gate
from .sky_basis import F64,compile_local

c=gate.c
OFFSETS=np.array([0,-2,2,-4,4,-6,6])
PIXELS=-120*OFFSETS
WIDE=9.5
CENTRAL=3.7
DIM=2+len(OFFSETS)


@lru_cache(maxsize=1)
def native():
    assert DIM==9 and PIXELS[0]==0
    f=compile_local('mask_translation').mask_translation
    u8=np.ctypeslib.ndpointer(dtype=np.uint8,ndim=3,flags='C_CONTIGUOUS')
    f.argtypes=[ct.c_int]*3+[ct.c_double]*4+[F64,F64,u8,F64]
    f.restype=ct.c_int
    return f


def raw_patch(masks,origin,shape):
    """Build all shifted mask flags on a single science patch, including RA wrap."""
    ny,nx=shape
    y,x=origin
    if not (1<=ny<=2048 and 1<=nx<=2048 and len(masks)==3):
        raise ValueError('patch')
    raw=np.empty((ny+1,nx,DIM),np.uint8)
    raw[...,1]=1
    for j,delta in enumerate(PIXELS):
        def cut(k):
            return c.cut(masks[k],y,y+ny+1,x+delta,x+delta+nx)
        footprint=cut(0)>.99
        if j==0:
            raw[...,0]=footprint
        raw[...,1]&=footprint
        raw[...,2+j]=(cut(1)==128)&(cut(2)==128)
    return raw


def evaluate(pos,chi,dec0,raw):
    pos=np.ascontiguousarray(pos,dtype=float)
    n=len(pos)
    if (not 1<=n<=200000 or pos.shape!=(n,2) or np.shape(chi)!=(n,) or
        raw.ndim!=3 or raw.shape[2]!=DIM or not np.isfinite(pos).all()):
        raise ValueError('measurements')
    ny,nx,k=raw.shape
    edges=c.boundaries(chi)
    result=np.empty((n,2*DIM-1))
    rc=native()(n,ny-1,nx,c.STEP,dec0,WIDE*c.ARCMIN,CENTRAL*c.ARCMIN,
                pos,edges,raw,result)
    if rc or not np.isfinite(result).all() or result.min() < -1.e-11 or result.max()>1.+1.e-11:
        raise ArithmeticError(('mask translation',rc))
    whole=result[:,1]>0
    np.testing.assert_allclose(result[whole,DIM],result[whole,DIM+1],atol=1.e-13)
    if np.any(whole & (result[:,0]==0)):
        raise ArithmeticError('non-nested footprint')
    return result


def patch(h,masks,ra,dec,chi):
    if not (h['NAXIS1']==43200 and np.isclose(h['CDELT2'],1/120.,atol=1.e-15,rtol=1.e-12)
            and c.clearance(h,dec,chi).all()):
        raise ValueError('belt')
    x,y=c.car_xy(h,ra,dec)
    x=x+np.rint((x[0]-x)/h['NAXIS1'])*h['NAXIS1']
    r=c.maximum(chi)/c.STEP
    if (r<2*WIDE+1.).any():
        raise ValueError('aperture too small')
    w=r/np.cos(abs(np.deg2rad(dec))+r*c.STEP)
    x0=int(np.floor(min(x-w)))-1
    x1=int(np.ceil(max(x+w)))+2
    y0=max(0,int(np.floor(min(y-r)))-1)
    y1=min(h['NAXIS2'],int(np.ceil(max(y+r)))+2)
    raw=raw_patch(masks,(y0,x0),(y1-y0,x1-x0))
    return np.c_[x-x0,y-y0],(y0-h['CRPIX2']+1.)*c.STEP,raw


def direct(pos,chi,dec0,raw):
    """Independent native and bracketed pixels with great-circle distances."""
    x,y=pos
    dec=dec0+y*c.STEP
    edge=2.*np.arcsin(np.sqrt(c.boundaries(np.array([chi]))[0]))
    pad=int(np.ceil(edge[-1]/(np.cos(abs(dec)+edge[-1])*c.STEP)))+2
    yy=np.arange(max(0,int(y)-pad),min(len(raw)-1,int(y)+pad+1))
    xx=np.arange(max(0,int(x)-pad),min(raw.shape[1],int(x)+pad+1))
    block=raw[yy[:,None],xx]
    def angle(off):
        phi=dec0+(yy[:,None]-off)*c.STEP
        ra=(xx-x)*c.STEP
        a=np.cos(phi)*np.sin(ra)
        b=np.sin(phi)*np.cos(dec)-np.sin(dec)*np.cos(phi)*np.cos(ra)
        z=np.sin(dec)*np.sin(phi)+np.cos(dec)*np.cos(phi)*np.cos(ra)
        return np.arctan2(np.hypot(a,b),z),np.cos(phi)
    native_angle,_=angle(.5)
    f=block[...,0][native_angle<=WIDE*c.ARCMIN].min()
    center=block[...,2:][native_angle<=CENTRAL*c.ARCMIN].min(axis=0)
    dist,cs=angle(0.)
    good=block&raw[yy[:,None]+1,xx]
    every=good[...,1][dist<edge[-1]].min()
    fields=np.concatenate([good[...,:1]&good[...,2:3],good[...,2:]],axis=-1)
    values=[]
    for j in range(1,len(edge)):
        lower=0 if j%5==1 else j-1
        take=(dist>=edge[lower])&(dist<edge[j])
        weight=(np.broadcast_to(cs,take.shape))[take]
        values.append((weight@fields[take])/weight.sum())
    return np.r_[f,every,center,np.min(values,axis=0)]
