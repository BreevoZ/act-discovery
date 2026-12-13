"""Z28. Memory-bounded multiscale spherical annuli, source masks and catalog disks."""
import ctypes as ct
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from .geometry import ARCMIN,car_xy
from .sky_basis import compile_local,F64
from .radius_alignment import RADII,BINS

FIELDS=['B','y4','T','cib4','triple']
UNIT=np.array([1.,1.e6,1.,1.e6,1.e6])
STEP=.5*ARCMIN
HOLE=np.sin(1.5*ARCMIN)**2
DEG=np.pi/180.


@lru_cache(maxsize=1)
def native():
    fn=compile_local('radius_cells').radius_cells
    u8=np.ctypeslib.ndpointer(dtype=np.uint8,ndim=2,flags='C_CONTIGUOUS')
    fn.argtypes=[ct.c_int]*4+[ct.c_double]*2+[F64,F64,u8,F64,F64]
    fn.restype=ct.c_int
    return fn


def boundaries(chi):
    """Sine squared of half angle. One shared hole, five outer edges per scale."""
    chi=np.asarray(chi,float)
    if chi.ndim!=1 or (chi<=100.).any() or not np.isfinite(chi).all():
        raise ValueError('distance')
    r=(.5*RADII/chi[:,None])**2
    if (r<=HOLE).any():
        raise ValueError('hole exceeds selection')
    val=HOLE+(r-HOLE)[:,:,None]*BINS[None,None,1:]
    return np.column_stack([np.full(len(chi),HOLE),val.reshape(len(chi),15)])


def maximum(chi):
    return 2.*np.arcsin(np.sqrt(boundaries(chi)[:,-1]))


def clearance(h,dec,chi):
    n=h['NAXIS2']
    y=h['CRPIX2']-1.+np.asarray(dec)/h['CDELT2']
    return np.minimum(y,n-1.-y)*STEP>maximum(chi)+ARCMIN


def cluster_xy(h,vec):
    ra=np.rad2deg(np.arctan2(vec[:,1],vec[:,0]))
    dec=np.rad2deg(np.arctan2(vec[:,2],np.hypot(vec[:,0],vec[:,1])))
    return car_xy(h,ra,dec)


def disks(h,xy,y0,y1,x0,x1,radius=5.):
    """Pixel centers within a catalog disk. x coordinates may straddle zero."""
    result=np.zeros((y1-y0,x1-x0),bool)
    nx=h['NAXIS1']
    ra,dec=xy
    x=ra+np.rint((.5*(x0+x1)-ra)/nx)*nx
    rad=radius*ARCMIN
    if not 0.<radius<=30.:
        raise ValueError('disk radius')
    lower=(y0-h['CRPIX2']+1.)*STEP
    upper=(y1-h['CRPIX2']+1.)*STEP
    dr=rad/STEP
    half=dr/np.cos(max(abs(lower),abs(upper))+rad)
    sel=(x>=x0-half)&(x<x1+half)&(dec>=y0-dr)&(dec<y1+dr)
    for cx,cy in zip(x[sel],dec[sel]):
        ylo=max(int(np.floor(cy-dr)),y0)
        yhi=min(int(np.ceil(cy+dr))+1,y1)
        xlo=max(int(np.floor(cx-half)),x0)
        xhi=min(int(np.ceil(cx+half))+1,x1)
        yy=np.arange(ylo,yhi)[:,None]
        xx=np.arange(xlo,xhi)
        cc=np.cos((cy+1.-h['CRPIX2'])*STEP)
        cd=np.cos((yy+1.-h['CRPIX2'])*STEP)
        v=np.sin((yy-cy)*.5*STEP)**2+cc*cd*np.sin((xx-cx)*.5*STEP)**2
        result[ylo-y0:yhi-y0,xlo-x0:xhi-x0]|=v<=np.sin(.5*rad)**2
    return result


def cut(im,y0,y1,x0,x1):
    if not (0<=y0<y1<=im.shape[0] and 0<x1-x0<=im.shape[1]):
        raise ValueError('patch bounds')
    a=x0%im.shape[1]
    b=a+x1-x0
    if b<=im.shape[1]:
        return im[y0:y1,a:b]
    return np.concatenate([im[y0:y1,a:],im[y0:y1,:b-im.shape[1]]],axis=1)


@dataclass
class Patch:
    pos: np.ndarray
    chi: np.ndarray
    dec0: float
    flag: np.ndarray
    values: np.ndarray
    origin: tuple=(0,0)

    def measure(self,sub=1,indices=None):
        use=slice(None) if indices is None else indices
        xy=np.ascontiguousarray(self.pos[use],float)
        edge=boundaries(self.chi[use])
        n=len(xy)
        ny,nx=self.flag.shape
        if (xy.shape!=(n,2) or edge.shape!=(n,16) or self.values.shape!=(ny,nx,5)
            or not isinstance(sub,int) or not 1<=sub<=16 or not 1<=n<=200000
            or not np.isfinite(xy).all()):
            raise ValueError('photometry inputs')
        out=np.empty((n,16,13))
        rc=native()(n,ny,nx,sub,STEP,self.dec0,xy,edge,self.flag,self.values,out)
        if rc or not np.isfinite(out).all():
            raise ArithmeticError(('pixel measurement',rc))
        return out

    def brute(self,i,sub=1):
        """Direct pixels, independent angular separation via dot and cross products."""
        x,y=self.pos[i]
        d=self.dec0+y*STEP
        edge=boundaries(self.chi[i:i+1])[0]
        r=2.*np.arcsin(np.sqrt(edge[-1]))
        pad=int(np.ceil(r/STEP/np.cos(abs(d)+r)))+2
        ny,nx=self.flag.shape
        def axis(v,size):
            k=np.arange(max(0,int(v)-pad),min(size,int(v)+pad+2))
            return np.repeat(k,sub)+(np.tile(np.arange(sub),len(k))+.5)/sub-.5
        xx=axis(x,nx)
        yy=axis(y,ny)
        p=np.floor(yy+.5).astype(int)[:,None]
        q=np.floor(xx+.5).astype(int)
        ra=(x-xx)*STEP
        dec=self.dec0+yy[:,None]*STEP
        co,si=np.cos(dec),np.sin(dec)
        a=co*np.sin(ra)
        b=np.cos(d)*si-np.sin(d)*co*np.cos(ra)
        c=np.sin(d)*si+np.cos(d)*co*np.cos(ra)
        angle=np.arctan2(np.hypot(a,b),c)
        use=self.flag[p,q]
        field=np.where((use>0)[...,None],self.values[p,q],0.)
        values=np.concatenate([np.ones(angle.shape+(1,)),(use>0)[...,None],(use==2)[...,None],
                              field,field*(use==2)[...,None]],axis=-1)*co[...,None]*(STEP/sub)**2
        return np.stack([values[angle<v].sum(axis=0) for v in 2.*np.arcsin(np.sqrt(edge))])


def prepare(inputs,ra,dec,chi,catxy):
    h,sky,unit,masks=inputs
    ny,nx=h['NAXIS2'],h['NAXIS1']
    if (len(sky)!=5 or len(masks)!=3 or
        not np.allclose(np.array([-h['CDELT1'],h['CDELT2']])*DEG,STEP,atol=1.e-16,rtol=1.e-12)
        or not np.array_equal(unit,UNIT) or not clearance(h,dec,chi).all()):
        raise ValueError('CAR geometry and coverage')
    x,y=car_xy(h,np.asarray(ra),np.asarray(dec))
    x=x+np.rint((x[0]-x)/nx)*nx
    r=maximum(chi)/STEP
    wide=r/np.cos(abs(np.deg2rad(dec))+r*STEP)
    x0=int(np.floor(np.min(x-wide)))-1
    x1=int(np.ceil(np.max(x+wide)))+2
    y0=max(0,int(np.floor(np.min(y-r)))-1)
    y1=min(ny,int(np.ceil(np.max(y+r)))+2)
    if not (0<y1-y0<=2048 and 0<x1-x0<=2048):
        raise ValueError('area exceeds patch size')
    valid=cut(masks[0],y0,y1+1,x0,x1)>.99
    for mask in masks[1:]:
        valid&=cut(mask,y0,y1+1,x0,x1)==128
    good=valid[:-1]&valid[1:]
    label=good.astype(np.uint8)
    label+=good&disks(h,catxy,y0,y1,x0,x1)
    values=np.empty(label.shape+(5,))
    for j,(m,u) in enumerate(zip(sky,unit)):
        values[:,:,j]=cut(m,y0,y1,x0,x1)
        values[:,:,j]*=u
    return Patch(np.c_[x-x0,y-y0],np.asarray(chi,float),
                 (y0-h['CRPIX2']+1.)*STEP,label,values,(y0,x0))


def rings(disks):
    if disks.ndim!=3 or disks.shape[1:]!=(16,13):
        raise ValueError('16 disk integrals')
    n=len(disks)
    data=disks[:,1:].reshape(n,3,5,13)
    band=np.diff(data,axis=2,prepend=np.broadcast_to(disks[:,None,:1],(n,3,1,13)))
    full,valid,inside=[band[...,i] for i in range(3)]
    if ((full<=0.).any() or (valid< -1.e-14).any() or (valid>full+1.e-14).any()
        or (inside< -1.e-14).any() or (inside>valid+1.e-14).any()):
        raise ArithmeticError('band areas')
    return band


def profiles(band):
    """For nonempty bands, return means and two exactly additive filtered parts."""
    full,valid,inside=[band[...,i:i+1] for i in range(3)]
    if (valid<=0.).any() or not np.isfinite(band).all():
        raise ValueError('empty band')
    mean=band[...,3:8]/valid
    base=band[...,3:8].sum(axis=2,keepdims=True)/valid.sum(axis=2,keepdims=True)
    disk=(band[...,8:13]-base*inside)/valid
    other=(band[...,3:8]-band[...,8:13]-base*(valid-inside))/valid
    np.testing.assert_allclose(disk+other,mean-base,atol=5.e-11,rtol=1.e-11)
    return mean,disk,other,valid/full,inside/valid
