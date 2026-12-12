"""Angular apertures for pressure and foreground controls at WH24 positions."""
import ctypes as ct
from contextlib import ExitStack
from functools import lru_cache
from time import monotonic
import numpy as np
from astropy.io import fits
from .geometry import car_xy
from .bridge_measure import atomic
from .mark_sample import sample
from .sky_gram import KEYS
from .sky_basis import compile_local,F64
from .fetch import DERIVED,raw

APERTURES=['core','mid','broad','a0','a1','a2','a3','a4','a5']
LEGACY=['cib','cib2','y']


@lru_cache(maxsize=1)
def library():
    f=compile_local('mark_aperture').circular
    i,d=ct.c_int,ct.c_double
    im=np.ctypeslib.ndpointer(dtype=np.dtype('>f4'),ndim=2,flags='C_CONTIGUOUS')
    f.argtypes=[i,F64,im,im,im,i,i,d,d,F64,i]
    f.restype=i
    return f


def aperture(ra,dec,header,images,workers=5):
    x,y=car_xy(header,ra,dec)
    geo=np.ascontiguousarray(np.column_stack([x,y,np.deg2rad(dec)]),dtype=float)
    ny,nx=images[0].shape
    assert np.isfinite(geo).all() and (abs(geo[:,2])<1.4).all() and 0<workers<=12
    assert nx==header['NAXIS1'] and ny==header['NAXIS2'] and all(im.shape==(ny,nx) for im in images)
    steps=np.deg2rad([header['CDELT1'],header['CDELT2']])
    out=np.zeros((len(x),len(APERTURES),3))
    code=library()(len(x),geo,*images,ny,nx,*steps,out,workers)
    if code or not np.isfinite(out).all():
        raise ValueError(f'Bad aperture {code}')
    return out


def sky(a,keys):
    with ExitStack() as stack:
        hdus=[stack.enter_context(fits.open(raw(k),memmap=True))[0] for k in keys]
        h=hdus[0].header
        for im in hdus[1:]:
            assert all(im.header[k]==h[k] for k in ['CRVAL1','CRPIX1','CRPIX2','CDELT1','CDELT2'])
        units=[1. if name=='tsznull' else 1.e6 for name in keys]
        order=np.argsort(a.dec.values,kind='stable')
        result=np.zeros((len(a),len(APERTURES),3))
        for i in range(0,len(a),20000):
            ix=order[i:i+20000]
            result[ix]=aperture(a.ra.values[ix],a.dec.values[ix],h,[im.data for im in hdus])*units
            if i%100000==0:
                print('Read',keys[0],i+len(ix),flush=True)
        return dict(zip(keys,np.moveaxis(result,2,0)))


def read(a):
    with np.load(DERIVED/'marks_pressure.npz') as z:
        np.testing.assert_equal(z['ids'],a.id.values)
        return {k:z[k] for k in KEYS+LEGACY}


def main():
    t=monotonic()
    a=sample()
    assert a['mask'].all()
    data=sky(a,KEYS)
    data.update(sky(a,LEGACY))
    atomic(DERIVED/'marks_pressure.npz',ids=a.id.values,**data)
    print('seconds',round(monotonic()-t,1))


if __name__=='__main__':
    main()
