"""J2. Exact native projection per WH24 source, radial width and pair."""
import argparse
import ctypes as ct
from functools import lru_cache
import hashlib
from pathlib import Path
from time import monotonic
import numpy as np
from astropy.io import fits
from .bridge_measure import atomic,pairs
from .bridge_native import source
from .fetch import raw,DERIVED
from .geometry import ARCMIN,car_xy
from .sky_basis import Sources,compile_local,F64
from .sky_gram import fingerprint,KEYS
from .surroundings import wh_table

BATCH=1400
HERE=Path(__file__).parent


def coeff():
    return source()+source(True).replace('polynomials','axial_polynomials')


@lru_cache(maxsize=1)
def projector():
    f=compile_local('sky_aperture',{'pair_polynomials.hpp':coeff()}).project
    i,d=ct.c_int,ct.c_double
    i64=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
    f.argtypes=[i,F64,i64,i64,F64,i,i,d,d,F64,i]
    f.restype=i
    return f


def project(header,p,sources,workers=5):
    x,y=car_xy(header,p.ra.values,p.dec.values)
    r=p.sep.values*ARCMIN
    dec=np.deg2rad(p.dec.values)
    geo=np.ascontiguousarray(np.column_stack([x,y,dec,r*.5,p.phi.values]),dtype=np.float64)
    if (not np.isfinite(geo).all() or not np.all((r>0)&(r<.04)) or
            not np.all(abs(dec)+r<np.pi/2) or not 1<=workers<=12):
        raise ValueError('Bad projection parameters')
    ptr,ids=sources.intersect(p.ra.values,p.dec.values,r,workers)
    step=np.deg2rad([header['CDELT1'],header['CDELT2']])
    out=np.zeros((len(ids),3,6))
    failed=projector()(len(p),geo,ptr,ids,sources.rows,header['NAXIS2'],header['NAXIS1'],*step,out,workers)
    if failed or not np.isfinite(out).all():
        raise ValueError(f'Projection bounds, {failed} invalid pairs')
    return ptr,ids,out


def meta():
    sha=hashlib.sha256(fingerprint().encode()+coeff().encode())
    for name in ['sky_projection.py','sky_aperture.cpp']:
        sha.update((HERE/name).read_bytes())
    return sha.hexdigest()


def chunks(p,label):
    ident=meta()
    folder=DERIVED/('projection_'+label)
    folder.mkdir(parents=True,exist_ok=True)
    for j in range(0,len(p),BATCH):
        b=p.iloc[j:j+BATCH]
        geom=b[['ida','idb','ra','dec','sep','phi']].values
        digest=hashlib.sha256(ident.encode()+geom.tobytes()).hexdigest()
        yield folder/f'{j:07d}.npz',digest,j,b


def read(p,label='spec'):
    for file,digest,j,b in chunks(p,label):
        with np.load(file) as z:
            if z['meta']!=digest:
                raise ValueError('Stale projection cache')
            idx=j+np.repeat(np.arange(len(b)),z['count'])
            yield idx,z['id'],z['data']


def main(label='spec',workers=5,resume=False):
    start=monotonic()
    p=pairs(label)
    hdr=fits.getheader(raw(KEYS[0]))
    src=Sources(wh_table(),hdr)
    for file,digest,j,b in chunks(p,label):
        if resume and file.is_file():
            with np.load(file) as z:
                if z['meta']!=digest:
                    raise ValueError('Stale projection cache')
            continue
        ptr,ids,data=project(hdr,b,src,workers)
        atomic(file,meta=digest,count=np.diff(ptr),id=ids.astype(np.int32),data=data)
        if j%(BATCH*8)==0 or j+len(b)==len(p):
            print('pairs',j+len(b),'of',len(p),'last count',len(ids),'seconds',round(monotonic()-start,1),flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--label',choices=['spec','photo'],default='spec')
    ap.add_argument('--workers',type=int,default=5)
    ap.add_argument('--resume',action='store_true')
    args=ap.parse_args()
    main(args.label,args.workers,args.resume)
