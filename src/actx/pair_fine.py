"""Z32b. Finer angular template powers and additive responses in extended charts."""
from pathlib import Path
import numpy as np
from scipy import fft
from scipy.signal.windows import tukey
from . import pair_displacement as d
from .compact import signature

a=d.a
STEP=d.cell.STEP
BWIDTH=50
LAST=4000
NB=LAST//BWIDTH
MID=(np.arange(NB)+.5)*BWIDTH
MARGIN=240
NAME='pair_fine'


def grid(y,x,dec):
    ky=fft.fftfreq(y,STEP/(2.*np.pi))[:,None]
    kx=fft.rfftfreq(x,STEP*np.cos(np.deg2rad(dec))/(2.*np.pi))[None,:]
    ell=np.hypot(ky,kx)
    bins=np.minimum(NB,(ell.ravel()/BWIDTH).astype(int))
    wt=np.full(ell.shape,2./(y*x))
    wt[:,0]*=.5
    if x%2==0:
        wt[:,-1]*=.5
    return bins,wt.ravel()


def sums(index,weight):
    return np.bincount(index,weights=weight,minlength=NB+1)


def contraction(w,ext,dec):
    n,y,x=w.shape
    h=ext.margin
    if ext.pad!=h or ext.fields.shape[1:]!=(y+2*h,x+2*h):
        raise ValueError('apodization')
    shape=tuple(fft.next_fast_len(k+2*h,real=True) for k in [y,x])
    key,norm=grid(*shape,dec)
    apo=np.outer(tukey(y+2*h,2*h/(y+2*h-1)),tukey(x+2*h,2*h/(x+2*h-1)))
    np.testing.assert_allclose(apo[h:-h,h:-h],1.)
    ft=fft.rfft2(np.pad(w,((0,0),(h,h),(h,h))),s=shape,workers=1).reshape(n,-1)
    window=np.stack([sums(key,norm*(v.real**2+v.imag**2)) for v in ft])
    side=np.empty((len(d.METHODS),n,len(ext.fields),NB+1))
    for j,field in enumerate(ext.fields):
        t=field*apo
        for i,y0 in enumerate([t*ext.valid,t]):
            v=fft.rfft2(y0,s=shape,workers=1).ravel()
            for k,u in enumerate(ft):
                side[i,k,j]=sums(key,norm*(v.real*u.real+v.imag*u.imag))
    np.testing.assert_allclose(window.sum(axis=1),(w*w).sum(axis=(1,2)),rtol=2.e-9,atol=1.e-17)
    return window,side


def measure(data,k,patch,w):
    dec=np.rad2deg(patch.dec0+(.5*len(patch.flag)-.5)*STEP)
    ext=d.extend(data.inputs,patch,MARGIN,MARGIN,d.GAP)
    window,side=contraction(w,ext,dec)
    for v in side:
        np.testing.assert_allclose(v.sum(axis=-1),data.ref.target[k],rtol=0.,atol=5.e-9)
    return dict(window=window,terms=side,dec=dec)


def collect(read_only=True):
    z=a.p.collect(read_only=True)
    ref=a.design(z)
    tag=signature(Path(__file__),Path(d.__file__),BWIDTH,LAST,MARGIN,d.GAP,d.METHODS)
    result=a.collect(z,ref,NAME,tag,measure,read_only)
    return ref,result


if __name__=='__main__':
    ref,z=collect(False)
    print('integral error',abs(z['terms'].sum(axis=-1)-ref.target[:,None]).max())
