"""Native ACT outside both endpoint apertures with a separate distant control band."""
import argparse
import ctypes as ct
from contextlib import ExitStack
from functools import lru_cache
import hashlib
from pathlib import Path
from time import monotonic
import numpy as np
from astropy.io import fits
from .geometry import ARCMIN,car_xy
from .bridge_measure import pairs,atomic
from .sky_basis import compile_local,F64,Sources,NCOL
from .sky_gram import KEYS,fingerprint
from .sky_fit import fold
from .surroundings import wh_table
from .fetch import raw,DERIVED

FILTERS=['original','one','primary','two','cut_only','odd']
BATCH=1200
FOLDER=DERIVED/'outer'


@lru_cache(maxsize=1)
def library():
    f=compile_local('outer').outer
    i,d=ct.c_int,ct.c_double
    im=np.ctypeslib.ndpointer(dtype=np.dtype('>f4'),ndim=2,flags='C_CONTIGUOUS')
    idx=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
    f.argtypes=[i,F64,idx,idx,F64,im,im,im,i,i,d,d,F64,F64,i]
    f.restype=i
    return f


def measure(p,src,header,images,workers):
    x,y=car_xy(header,p.ra.values,p.dec.values)
    dec=np.deg2rad(p.dec.values)
    c=.5*ARCMIN*p.sep.values
    a=p.ta.values/p.sep.values
    b=p.tb.values/p.sep.values
    if not (np.all((a>0)&(a<=.201)&(b>0)&(b<=.201)) and
            np.all(abs(dec)+2*c<np.pi/2) and np.all((c>0)&(c<.02))):
        raise ValueError('Invalid geometry')
    geo=np.ascontiguousarray(np.column_stack([x,y,dec,c,p.phi.values,a,b]),dtype=float)
    assert np.isfinite(geo).all() and 0<workers<=12
    assert len(images)==3 and all(im.shape==(header['NAXIS2'],header['NAXIS1']) for im in images)
    steps=np.deg2rad([header['CDELT1'],header['CDELT2']])
    ptr,ix=src.intersect(p.ra.values,p.dec.values,2*c,workers)
    values=np.zeros((len(p),6,4))
    data=np.zeros((len(ix),3,6))
    status=library()(len(p),geo,ptr,ix,src.rows,*images,*images[0].shape,*steps,values,data,workers)
    if status or not np.isfinite(values).all() or not np.isfinite(data).all():
        raise RuntimeError(f'Invalid outer integrals, {status} problems')
    return ptr,ix,values,data


def batches(p):
    folder=Path(__file__).parent
    sha=hashlib.sha256(fingerprint().encode())
    for name in ['outer_measure.py','outer.cpp']:
        sha.update((folder/name).read_bytes())
    sha.update((DERIVED/'sky_fit.npz').read_bytes())
    for start in range(0,len(p),BATCH):
        b=p.iloc[start:start+BATCH]
        g=b[['ida','idb','ra','dec','sep','phi','ta','tb']].values
        meta=hashlib.sha256(sha.digest()+g.tobytes()).hexdigest()
        yield FOLDER/f'{start:07d}.npz',meta,start,b


def main(resume=False,workers=5):
    start=monotonic()
    p=pairs('outer')
    w=wh_table()
    FOLDER.mkdir(parents=True,exist_ok=True)
    with np.load(DERIVED/'sky_fit.npz') as f:
        ref=f['baseline'][:,:,0]
    with ExitStack() as stack:
        hdus=[stack.enter_context(fits.open(raw(k),memmap=True))[0] for k in KEYS]
        header=hdus[0].header
        for h in hdus[1:]:
            assert all(h.header[k]==header[k] for k in ['CRVAL1','CRPIX1','CRPIX2','CDELT1','CDELT2'])
        src=Sources(w,header)
        for file,meta,j,b in batches(p):
            if resume and file.is_file():
                with np.load(file) as f:
                    if f['meta']!=meta:
                        raise ValueError('Stale outer cache')
                continue
            ptr,ix,values,data=measure(b,src,header,[h.data for h in hdus],workers)
            i=np.repeat(np.arange(len(b)),np.diff(ptr))
            col=src.rows[ix,3].astype(int)[:,None]+np.arange(3)
            end=(w.id.values[ix]==b.ida.values[i])|(w.id.values[ix]==b.idb.values[i])
            if not np.all(np.bincount(i[end],minlength=len(b))==2):
                raise ValueError('Lost endpoint')
            y=np.einsum('ijk,ij->ik',data[end],ref[fold(b.ra.values)[i[end],None],col[end]])
            endpoint=np.zeros((len(b),6))
            np.add.at(endpoint,i[end],y)
            X=np.zeros((len(b),NCOL,6))
            np.add.at(X,(i[:,None],col),data)
            atomic(file,values=values,X=X.swapaxes(1,2).copy(),endpoint=endpoint,meta=meta)
            if j%(BATCH*10)==0 or j+len(b)==len(p):
                print(j+len(b),'of',len(p),'seconds',round(monotonic()-start,1),flush=True)


def load(p):
    data=np.empty((len(p),6,4))
    X=np.empty((len(p),6,NCOL))
    end=np.empty((len(p),6))
    for file,meta,j,b in batches(p):
        sl=slice(j,j+len(b))
        with np.load(file) as z:
            if z['meta']!=meta:
                raise ValueError('Stale outer cache')
            data[sl],X[sl],end[sl]=z['values'],z['X'],z['endpoint']
    return data,X,end


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,default=5)
    ap.add_argument('--resume',action='store_true')
    args=ap.parse_args()
    main(args.resume,args.workers)
