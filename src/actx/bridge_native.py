"""Workspace build of a small self-authored, tested OpenMP CAR-map integrator."""
import ctypes
from functools import lru_cache
import hashlib
from pathlib import Path
import os
import subprocess
import numpy as np
from .two_center import expansion,directional_expansion
from .geometry import ARCMIN,car_xy
from .fetch import ROOT


def source(axis=False):
    """Convert the tested exact Taylor coefficients to straight line C++ expressions."""
    lines=['inline void polynomials(double s,double x2,double h2,double kap,double *out) {']
    terms=['kap','x2','(1.-.5*h2*s)','h2','(1.-s)','std::max(0.,s-.25*h2*s*s-x2)']
    names=['ka','xp','zp','hp','gp','wp']
    for expr,name,power in zip(terms,names,[3,4,6,3,9,7]):
        lines.append(f'    const double {name}1={expr};')
        for j in range(2,power+1):
            lines.append(f'    const double {name}{j}={name}1*{name}{j-1};')
    for p in [1,2,3]:
        poly=[]
        for coeff,*powers in (directional_expansion if axis else expansion)(p,2*p+3):
            poly.append('*'.join([str(coeff)]+[f'{name}{j}' for name,j in zip(names,powers) if j]))
        lines.append(f'    out[{p-1}]='+'\n        +'.join(poly)+';')
    return '\n'.join(lines+['}',''])


@lru_cache(maxsize=1)
def library(axis=False):
    path=Path(__file__).with_name('bridge_kernel.cpp')
    header=source(axis)
    flags=['-O3','-fPIC','-shared','-fopenmp','-std=c++17','-ffp-contract=off']
    code=hashlib.sha256(path.read_bytes()+header.encode()+str(flags).encode()).hexdigest()[:20]
    work=ROOT/'.local'/'native'/code
    work.mkdir(parents=True,exist_ok=True)
    lib=work/'aperture.so'
    if not lib.exists():
        inj=work/'polynomials.hpp'
        local=work/f'poly_{os.getpid()}.tmp'
        local.write_text(header)
        local.replace(inj)
        obj=work/f'aperture_{os.getpid()}.so'
        subprocess.run(['g++',*flags,'-I',str(work),str(path),'-o',str(obj)],check=True)
        obj.replace(lib)
    fun=ctypes.CDLL(str(lib)).measure
    d=ctypes.c_double
    i=ctypes.c_int
    f64=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    f32=np.ctypeslib.ndpointer(dtype=np.dtype('>f4'),ndim=2,flags='C_CONTIGUOUS')
    fun.argtypes=[ctypes.c_long,f64,f32,i,i,d,d,d,f64,i]
    fun.restype=ctypes.c_int
    return fun


def native(ra,dec,sep,phi,factor,im,hdr,workers=4,axis=False):
    """One map, factor times the half-separation is the aperture radius."""
    ra,dec,sep,phi=map(np.asarray,(ra,dec,sep,phi))
    x,y=car_xy(hdr,ra,dec)
    c=sep*ARCMIN/2
    assert ra.ndim==1 and ra.shape==dec.shape==sep.shape==phi.shape
    assert 0<factor<=3 and np.all((sep>0)&(sep<300))
    assert np.all(abs(np.deg2rad(dec))+factor*c<np.pi/2)
    assert im.shape==(hdr['NAXIS2'],hdr['NAXIS1'])
    geom=np.ascontiguousarray(np.column_stack([x,y,np.deg2rad(dec),c,phi]),dtype=np.float64)
    if not np.isfinite(geom).all():
        raise ValueError('Missing geometry')
    dra,ddec=np.deg2rad([hdr['CDELT1'],hdr['CDELT2']])
    out=np.full((len(x),3,4),np.nan)
    bad=library(axis)(len(geom),geom,im,*im.shape,dra,ddec,factor,out,workers)
    if bad or not np.isfinite(out).all():
        raise ValueError(f'Bad integrals, {bad} geometries missing or unsafe')
    return out
