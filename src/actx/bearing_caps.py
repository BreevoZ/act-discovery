"""Z40. Fraction of each spherical circle close to any excluded science pixel."""
import ctypes as ct
from functools import lru_cache
import numpy as np
from . import mask_translation as mt
from .sky_basis import compile_local,F64

STEP=mt.c.STEP
TAG=5.*mt.c.ARCMIN
PAD=26
SHIFTS=len(mt.OFFSETS)
BITS=(1<<np.arange(SHIFTS)).astype(np.uint8)


@lru_cache(maxsize=1)
def native():
    assert SHIFTS==7
    f=compile_local('bearing_caps').bearing_caps
    u8=np.ctypeslib.ndpointer(dtype=np.uint8,ndim=2,flags='C_CONTIGUOUS')
    f.argtypes=[ct.c_int]*3+[ct.c_double]*3+[u8,F64,F64]
    f.restype=ct.c_int
    return f


def integrate(mask,dec0,circles,tag=TAG):
    q=np.ascontiguousarray(circles,dtype=float)
    if not (mask.ndim==2 and mask.dtype==np.uint8 and q.ndim==2 and q.shape[1]==4):
        raise ValueError('invalid patch')
    n=len(q)
    out=np.empty((n,2,SHIFTS))
    if n:
        rc=native()(n,*mask.shape,STEP,dec0,tag,np.ascontiguousarray(mask),q,out)
        if rc or not np.isfinite(out).all() or out.min()<0. or out.max()>1.:
            raise ArithmeticError(('circle geometry',rc))
    return out[:,0],out[:,1].astype(bool)


def patch(h,masks,tab):
    pos,dec0,raw=mt.patch(h,masks,tab.ra.values,tab.dec.values,tab.chi.values)
    test=mt.evaluate(pos,tab.chi.values,dec0,raw)
    # Extra 5 arcmin for the cluster proximity mask. Use only pixels in the
    # science belt and pad remaining rows with zeros at the belt boundary.
    ny,nx=raw.shape[0]-1,raw.shape[1]
    ra=tab.ra.values[0]
    x,_=mt.c.car_xy(h,ra,tab.dec.values[0])
    x0=int(np.rint(x-pos[0,0]))
    y0=int(np.rint(dec0/STEP+h['CRPIX2']-1.))
    full=np.zeros((ny+2*PAD,nx+2*PAD),np.uint8)
    y1,y2=max(y0-PAD,0),min(y0+ny+PAD,h['NAXIS2'])
    part=full[y1-y0+PAD:y2-y0+PAD]
    for j,dx in enumerate(mt.PIXELS):
        _,s,i=mt.gate.failures(masks,y1,y2,x0+dx-PAD,x0+dx+nx+PAD)
        part|=(s|i)*BITS[j]
        agree=(full[PAD:-PAD,PAD:-PAD]&BITS[j])==0
        np.testing.assert_array_equal(agree,(raw[:-1,:,2+j]&raw[1:,:,2+j])!=0)
    return pos+PAD,dec0-PAD*STEP,full,test


def intervals(centers,dec0,circle,tag=TAG):
    """Slow reference. All failed centers, all cap arcs, no edge logic or bins."""
    x,y,r,phi=circle
    if len(centers)==0:
        return 0.,False
    d=dec0+y*STEP
    a=dec0+centers[:,0]*STEP
    dx=(centers[:,1]-x)*STEP
    u=np.cos(a)*np.sin(dx)
    v=np.sin(a)*np.cos(d)-np.cos(a)*np.sin(d)*np.cos(dx)
    w=np.sin(a)*np.sin(d)+np.cos(a)*np.cos(d)*np.cos(dx)
    dist=np.arctan2(np.hypot(u,v),w)
    if (dist+r<=tag).any():
        return 1.,True
    keep=(abs(dist-r)<=tag)&(dist>0.)
    t=dist[keep]
    w0=np.arctan2(v[keep],u[keep])
    k=(np.sin(tag/2.)**2-np.sin((t-r)/2.)**2)/(np.sin(t)*np.sin(r))
    delta=2.*np.arcsin(np.sqrt(k.clip(0.,1.)))
    lo,hi=w0-delta,w0+delta
    right=0.
    total=0.
    for a,b in sorted(zip(np.r_[lo,lo+2*np.pi,lo-2*np.pi],np.r_[hi,hi+2*np.pi,hi-2*np.pi])):
        a=max(a,right)
        b=min(b,2*np.pi)
        if b>a:
            total+=b-a
            right=b
    # Direct haversine test at the requested bearing.
    dist2=np.sin((dist-r)/2.)**2+np.sin(r)*np.sin(dist)*np.sin((np.arctan2(v,u)-phi)*.5)**2
    return total/(2*np.pi),bool((dist2<=np.sin(tag*.5)**2).any())


def reference(mask,dec0,circle,tag=TAG):
    x,y,r,phi=circle
    half=int(np.ceil((r+tag)/STEP/np.cos(abs(dec0+y*STEP)+r+tag)))+3
    xl,yl=max(0,int(x)-half),max(0,int(y)-half)
    section=mask[yl:int(y)+half+1,xl:int(x)+half+1]
    return np.array([intervals(np.argwhere(section&bit)+[yl,xl],dec0,circle,tag)
                    for bit in BITS]).T
