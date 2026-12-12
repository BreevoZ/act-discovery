"""J2 universal radial columns. Coordinates use the actual CAR map header."""
from functools import lru_cache
import ctypes as ct
import hashlib
from pathlib import Path
import os
import subprocess
import numpy as np
from scipy.spatial import cKDTree
from .catalog import r500_arcmin
from .fetch import ROOT
from .geometry import ARCMIN,car_xy
from .robustness import xyz

MCUT=[.7,1.,1.5,2.5]
ZCUT=[.3,.5,.75]
WIDTH=np.array([.12,.34,.90])
BEAM=1.6/np.sqrt(8*np.log(2))
TRUNCATE=5.5
SHAPE=(2,len(ZCUT)+1,len(MCUT)+1,len(WIDTH))
NCOL=int(np.prod(SHAPE))
F64=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')


def basis(w,hdr):
    z,m=w.z.values,w.mass.values
    ix=np.ravel_multi_index((w.spec.values,np.searchsorted(ZCUT,z,side='right'),
                             np.searchsorted(MCUT,m,side='right')),SHAPE[:-1])
    theta=r500_arcmin(z,1000*w.r500.values).clip(max=20.)
    sigma2=(theta[:,None]*WIDTH)**2
    smooth2=sigma2+BEAM**2
    amplitude=m[:,None]*(.3*(1+z[:,None])**3+.7)*sigma2/smooth2
    inv=1/(2*smooth2*ARCMIN**2)
    x,y=car_xy(hdr,w.ra.values,w.dec.values)
    radius=TRUNCATE*np.sqrt(smooth2[:,-1])*ARCMIN
    result=np.column_stack([x,y,np.deg2rad(w.dec.values),len(WIDTH)*ix,amplitude,inv,radius])
    assert result.shape==(len(w),11) and np.isfinite(result).all()
    assert np.all(np.abs(result[:,2])+radius<np.pi/2)
    return np.ascontiguousarray(result)


class Sources:
    """Find all sources whose compact radial support might intersect a patch."""
    def __init__(self,w,hdr):
        self.rows=basis(w,hdr)
        self.pos=xyz(w.ra.values,w.dec.values)
        self.tree=cKDTree(self.pos)
        self.radius=self.rows[:,-1]
        self.limit=self.radius.max()

    def intersect(self,ra,dec,radian,workers=1):
        v=xyz(ra,dec)
        radius=np.broadcast_to(radian,(len(v),))
        lists=self.tree.query_ball_point(v,2*np.sin((radius+self.limit)/2),return_sorted=True,workers=workers)
        a=np.repeat(np.arange(len(v)),list(map(len,lists)))
        j=np.concatenate(lists).astype(np.int64)
        d=self.pos[j]-v[a]
        keep=np.einsum('ij,ij->i',d,d)<=4*np.sin((radius[a]+self.radius[j])/2)**2
        num=np.bincount(a[keep],minlength=len(v))
        return np.r_[0,num.cumsum()],j[keep]


def compile_local(key,extra=None):
    """Build a project-local, content-addressed shared library from reviewed C++."""
    folder=Path(__file__).parent
    src=folder/(key+'.cpp')
    flags=['-O3','-fPIC','-shared','-fopenmp','-std=c++17','-ffp-contract=off']
    sha=hashlib.sha256(src.read_bytes()+(folder/'radial.hpp').read_bytes()+str(flags).encode())
    for name,content in (extra or {}).items():
        sha.update(name.encode()+content.encode())
    work=ROOT/'.local'/'native'/sha.hexdigest()[:20]
    work.mkdir(parents=True,exist_ok=True)
    lib=work/(key+'.so')
    if not lib.exists():
        for name,content in (extra or {}).items():
            tmp=work/f'{name}.{os.getpid()}'
            tmp.write_text(content)
            tmp.replace(work/name)
        obj=work/f'{key}_{os.getpid()}.so'
        subprocess.run(['g++',*flags,'-I',str(work),str(src),'-o',str(obj)],check=True)
        obj.replace(lib)
    return ct.CDLL(str(lib))


@lru_cache(maxsize=1)
def renderer():
    func=compile_local('sky_renderer').paint
    i,d=ct.c_int,ct.c_double
    func.argtypes=[i,i,i,i,i,d,d,i,F64,F64,i,F64]
    func.restype=i
    return func


def render(hdr,x0,y0,weight,objects,extra=0):
    """Design for a rectangle starting at zero-based CAR pixel (x0,y0)."""
    weight=np.ascontiguousarray(weight,dtype=np.float64)
    objects=np.ascontiguousarray(objects,dtype=np.float64)
    height,width=weight.shape
    if objects.shape!=(len(objects),11) or not np.isfinite(objects).all():
        raise ValueError('Bad source table')
    step=np.deg2rad([hdr['CDELT1'],hdr['CDELT2']])
    design=np.zeros((NCOL+extra,weight.size))
    status=renderer()(x0,y0,width,height,hdr['NAXIS1'],*step,len(objects),objects,weight,NCOL,design)
    if status:
        raise ValueError(f'Sky basis error {status}')
    return design
