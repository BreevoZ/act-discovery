"""Z32. Shift tests with true sky coverage, and two-dimensional spectral contractions."""
from dataclasses import dataclass
from pathlib import Path
import numpy as np
from scipy import fft,ndimage
from scipy.signal.windows import tukey
from . import pair_adjoint as a,ilc_cov as cov
from .compact import signature

cell=a.cell
# Positive shifts increase right ascension. A pixel here is 0.5 arcmin of RA.
SHIFT=np.arange(-720,721,3)
FAR=np.abs(SHIFT)>=240
MARGIN=120
GAP=12
METHODS=['holes','fill']
ROW=96
NB=cov.NB
WIDTH=cov.WIDTH
NAME='pair_displacement'


@dataclass
class Extended:
    valid: np.ndarray
    fill: np.ndarray
    fields: np.ndarray
    pad: int
    margin: int


def extend(inputs,patch,pad,margin,gap):
    """Read the actual surrounding rows and columns. Interpolate only inside gap pixels."""
    h,sky,unit,masks=inputs
    y0,x0=patch.origin
    ny,nx=patch.flag.shape
    if not 0<margin<=pad or not 0<=gap<margin:
        raise ValueError('margin')
    lo=max(y0-margin,0)
    hi=min(y0+ny+margin,h['NAXIS2'])
    if len(masks)!=3 or not all(t.shape==(h['NAXIS2']+1,h['NAXIS1']) for t in masks):
        raise ValueError('mask dimensions')
    sh=(ny+2*margin,nx+2*pad)
    sub=slice(lo-y0+margin,hi-y0+margin)
    def read(t,extra=0):
        return cell.cut(t,lo,hi+extra,x0-pad,x0+nx+pad)
    mask=read(masks[0],1)>.99
    for t in masks[1:]:
        mask&=read(t,1)==128
    good=np.zeros(sh,bool)
    good[sub]=mask[:-1]&mask[1:]
    np.testing.assert_array_equal(good[margin:-margin,pad:-pad],patch.flag>0)
    if not good.any():
        raise ValueError('empty patch')
    if good.all() or gap==0:
        fill=good
        nearest=None
    else:
        dist,ix=ndimage.distance_transform_edt(~good,return_indices=True)
        fill=dist<=gap
        near=fill&~good
        nearest=ix[0][near],ix[1][near]
        del dist,ix
    fields=np.zeros((len(sky),)+sh)
    for j,(m,u) in enumerate(zip(sky,unit)):
        f=fields[j]
        f[sub]=read(m)
        f[~good]=0.
        f*=u
        # Subtract one mean per chart, identical in the two mask treatments.
        f[good]-=f.sum()/good.sum()
        if nearest is not None:
            f[near]=f[nearest]
    if not np.isfinite(fields).all():
        raise ArithmeticError('nonfinite surrounding map')
    return Extended(good,fill,fields,pad,margin)


def cross_rows(w,maps,shift,pad):
    """All exact translations using a sum of 1D correlations along CAR rows.

    w has shape channel by y by x. The last map axis includes pad on both
    sides. Cross sums are evaluated only where no periodic image can enter.
    """
    c,ny,nx=w.shape
    m=maps.shape[0]
    if (maps.shape[1:]!=(ny,nx+2*pad) or abs(shift).max()>pad or
        not np.issubdtype(shift.dtype,np.integer)):
        raise ValueError('invalid translation')
    n=fft.next_fast_len(nx+2*pad,real=True)
    total=np.zeros((c,m,1+n//2),complex)
    for j in range(0,ny,ROW):
        t=slice(j,j+ROW)
        u=fft.rfft(w[:,t],n=n,workers=1)
        y=fft.rfft(maps[:,t],n=n,workers=1)
        total+=np.einsum('crk,frk->cfk',u.conj(),y)
    return fft.irfft(total,n=n,workers=1)[...,pad-shift]


def displace(w,ext,shift=SHIFT):
    v=slice(ext.margin,-ext.margin)
    valid=ext.valid[v]
    sky=ext.fields[:,v]
    covs=cross_rows(np.square(w),np.stack([valid,ext.fill[v]]).astype(float),shift,ext.pad)
    cover=np.moveaxis(covs,1,0)
    # The small added region is processed as a change in the map.
    full=cross_rows(w,sky,shift,ext.pad)
    added=cross_rows(w,sky*(~valid),shift,ext.pad)
    return np.stack([full-added,full]),cover


def grid(ny,nx,dec):
    """Return the sector, band and multiplicity on a rectangular FFT grid."""
    ky=fft.fftfreq(ny,cell.STEP/(2.*np.pi))[:,None]
    kx=fft.rfftfreq(nx,cell.STEP*np.cos(np.deg2rad(dec))/(2.*np.pi))[None,:]
    ell=np.hypot(ky,kx)
    code=(np.minimum((ell/WIDTH).astype(int),NB)+(abs(ky)>kx)*(NB+1)).ravel()
    weight=np.full(ell.shape,2.)
    weight[:,0]=1.
    if not nx%2:
        weight[:,-1]=1.
    return code,weight.ravel()


def bins(code,weight):
    return np.bincount(code,weights=weight,minlength=2*(NB+1)).reshape(2,NB+1)


def transform(w,ext,dec):
    """Absolute squared weights and exact additive cross terms in oriented bands."""
    c,y,x=w.shape
    h=ext.margin
    l=ext.pad-h
    ny,nx=[fft.next_fast_len(i+2*h,real=True) for i in (y,x)]
    code,norm=grid(ny,nx,dec)
    norm/=(ny*nx)
    shape=(ny,nx)
    a0=np.pad(w,((0,0),(h,h),(h,h)))
    ft=fft.rfft2(a0,s=shape,workers=1).reshape(c,-1)
    apo=np.outer(tukey(y+2*h,2*h/(y+2*h-1)),tukey(x+2*h,2*h/(x+2*h-1)))
    np.testing.assert_allclose(apo[h:-h,h:-h],1.)
    window=np.empty((c,2,NB+1))
    for j,v in enumerate(ft):
        window[j]=bins(code,norm*(v.real**2+v.imag**2))
    valid=ext.valid[:,l:l+x+2*h]
    side=np.zeros((len(METHODS),c,len(ext.fields),2,NB+1))
    for j,field in enumerate(ext.fields):
        f=field[:,l:l+x+2*h]*apo
        for i,row in enumerate([f*valid,f]):
            z=fft.rfft2(row,s=shape,workers=1).ravel()
            for k,u in enumerate(ft):
                side[i,k,j]=bins(code,norm*(u.real*z.real+u.imag*z.imag))
    np.testing.assert_allclose(window.sum(axis=(-1,-2)),np.square(w).sum(axis=(1,2)),
                               rtol=1.e-10,atol=1.e-18)
    return window,side


def measure(data,k,patch,w):
    dec=np.rad2deg(patch.dec0+(.5*len(patch.flag)-.5)*cell.STEP)
    ext=extend(data.inputs,patch,int(abs(SHIFT).max()),MARGIN,GAP)
    shifted,cover=displace(w,ext)
    window,terms=transform(w,ext,dec)
    target=data.ref.target[k]
    for j in range(len(METHODS)):
        for v in [shifted[j,...,len(SHIFT)//2],terms[j].sum(axis=(-1,-2))]:
            np.testing.assert_allclose(v,target,atol=5.e-9,rtol=0.)
        np.testing.assert_allclose(cover[j][:,SHIFT==0].ravel(),window.sum(axis=(-1,-2)),
                                  atol=1.e-18,rtol=1.e-9)
    if (np.min(cover)<-1.e-18 or (cover[0]>cover[1]+1.e-18).any() or
        (cover>window.sum(axis=(-1,-2))[:,None]+1.e-18).any()):
        raise ArithmeticError('area loss')
    return dict(dec=dec,shifted=shifted,cover=cover,window=window,terms=terms)


def collect(read_only=True):
    z=a.p.collect(read_only=True)
    ref=a.design(z)
    stamp=signature(Path(__file__),Path(cov.__file__),SHIFT,MARGIN,GAP,ROW,NB,WIDTH,METHODS)
    result=a.collect(z,ref,NAME,stamp,measure,read_only)
    return ref,result


if __name__=='__main__':
    ref,z=collect(False)
    print('max error',abs(z['direct']-ref.target).max(),flush=True)
    print('total',z['direct'].sum(axis=0)*1.e3)
