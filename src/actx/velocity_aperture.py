"""Z1. Spherical aperture photometry at spectroscopic galaxy positions on ACT+Planck."""
from contextlib import ExitStack
import ctypes as ct
from functools import lru_cache
from time import monotonic
import numpy as np
import pandas as pd
from astropy.io import fits
from .velocity_data import FOLDER,PIVOT,OUT,sample,atomic,raw
from .geometry import car_xy,ARCMIN
from .sky_basis import compile_local,F64

RADII=np.array([1.5,2.1,3.,4.5,6.])
COLUMNS=['tsznull','cib4','y4','triple']
NG=12


@lru_cache(maxsize=1)
def native():
    i=ct.c_int
    im=np.ctypeslib.ndpointer(dtype=np.dtype('>f4'),ndim=2,flags='C_CONTIGUOUS')
    f=compile_local('velocity_aperture').integrate
    f.argtypes=[i]*4+[F64]*4+[im]*4+[i,i,ct.c_double,ct.c_double,F64,i]
    f.restype=i
    return f


def radii_in_radians(radii):
    r=np.array(radii)*ARCMIN
    return np.r_[r,2.*np.arcsin(np.sqrt(2.)*np.sin(.5*r))]


@lru_cache(maxsize=8)
def nodes(ng):
    return tuple(np.ascontiguousarray(a,float) for a in np.polynomial.legendre.leggauss(ng))


def integrate(header,images,ra,dec,radii=RADII,ng=NG,workers=4):
    x,y=car_xy(header,ra,dec)
    pos=np.ascontiguousarray(np.c_[x,y,np.deg2rad(dec)],float)
    nr,n,m=len(radii),len(pos),len(images)
    ny,nx=images[0].shape
    if not (1<=workers<=10 and pos.shape==(n,3) and 1<=m<=4 and np.isfinite(pos).all() and
            abs(pos[:,2]).max()<1.4 and ny==header['NAXIS2'] and nx==header['NAXIS1']
            and all(a.shape==(ny,nx) for a in images)
            and 1<=nr<=8 and np.min(radii)>=.5 and np.max(radii)<=10. and 4<=ng<=128):
        raise ValueError('Invalid apertures')
    delta=np.deg2rad([header['CDELT1'],header['CDELT2']])
    out=np.zeros((n,2*nr,m+1))
    radii2=radii_in_radians(radii)
    images=list(images)+[images[0]]*(4-m)
    code=native()(n,nr*2,m,ng,pos,radii2,*nodes(ng),*images,ny,nx,*delta,out,workers)
    if code or not np.isfinite(out).all():
        raise ValueError(f'Invalid or out-of-bounds pixel integral ({code})')
    truth=4.*np.pi*np.sin(.5*radii2)**2
    error=abs(out[:,:,0]/truth-1.).max(axis=0)
    if error.max()>.002:
        raise ValueError('Area normalization failure')
    circle=out[:,:nr]
    annulus=out[:,nr:]-circle
    phot=circle[:,:,1:]/circle[:,:,:1]-annulus[:,:,1:]/annulus[:,:,:1]
    return phot,error


def maps(stack,keys=COLUMNS):
    hdu=[stack.enter_context(fits.open(raw(key),memmap=True))[0] for key in keys]
    hdr=hdu[0].header
    units=[]
    for k,h in zip(keys,hdu):
        for key in ['CRPIX1','CRPIX2','CRVAL1','CRVAL2','CDELT1','CDELT2','NAXIS1','NAXIS2']:
            if h.header[key]!=hdr[key]:
                raise ValueError('Unmatched sky data')
        expected='uK' if k=='tsznull' else 'Compton-y'
        assert h.header['BUNIT']==expected
        units.append(1. if k=='tsznull' else 1.e6)
    return hdr,[h.data for h in hdu],np.asarray(units)


def path(tag):
    return FOLDER/f'apertures_{tag}.npz'


def read(tag,d):
    with np.load(path(tag)) as f:
        for k,v in [('ids',d.id.values),('radii',RADII),('names',COLUMNS)]:
            np.testing.assert_equal(f[k],v)
        return f['data']


def run(tag,h,im,units):
    start=monotonic()
    d=sample(tag)
    order=np.argsort(d.dec.values,kind='stable')
    result=np.empty((len(d),len(RADII),len(im)))
    errors=[]
    step=25000
    def batch(idx,nodes):
        value,err=integrate(h,im,d.ra.values[idx],d.dec.values[idx],ng=nodes)
        return value*units,err
    for i in range(0,len(d),step):
        ix=order[i:i+step]
        result[ix],err=batch(ix,NG)
        errors.append(err)
        if not i%200000:
            print(tag,i+len(ix),round(monotonic()-start,1),flush=True)
    check=order[np.linspace(0,len(d)-1,5000).astype(int)]
    ref,err=batch(check,NG*4)
    delta=result[check]-ref
    atomic(path(tag),ids=d.id.to_numpy(),radii=RADII,names=COLUMNS,data=result,
           check=check,delta=delta,area=np.max(errors,axis=0),high_area=err)
    print(tag,len(d),round(monotonic()-start,1),'area',np.max(errors),np.max(err),flush=True)
    for i,r in enumerate(RADII):
        for j,name in enumerate(COLUMNS):
            a=result[:,i,j]
            v=delta[:,i,j]
            yield dict(sample=tag,map=name,radius=r,n=len(d),mean=a.mean(),sd=a.std(),minimum=a.min(),
                       maximum=a.max(),area_error=np.max(errors,axis=0)[[i,i+len(RADII)]].max(),
                       high_area=err[[i,i+len(RADII)]].max(),checked=len(v),mean_change=v.mean(),
                       max_change=abs(v).max(),rms_change=np.sqrt(np.mean(v*v)))


if __name__=='__main__':
    with ExitStack() as stack:
        args=maps(stack)
        t=pd.DataFrame([row for tag in PIVOT for row in run(tag,*args)])
        print(t[t.radius==2.1].to_string(index=False))
        t.to_csv(OUT/'velocity_pixels.csv',index=False,float_format='%.12g')

