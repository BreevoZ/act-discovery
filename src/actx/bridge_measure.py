"""Native pixel integrals for optically selected unordered pairs with restartable batches."""
import argparse
from functools import lru_cache
import hashlib
import json
import time
import numpy as np
import pandas as pd
from astropy.io import fits
from .fetch import raw,ROOT,DERIVED
from .bridge_native import native,source

MAPS=['cib4','y4','y','cib','cib2','tsznull']
FACTORS=[2.,1.5,1.]
BATCH=20000


def pairs(label='spec'):
    return pd.read_csv(DERIVED/f'bridges_{label}.csv',float_precision='round_trip')


def path(label,key,factor):
    return DERIVED/f'bridge_{label}_{key}_r{int(round(factor*10))}.npz'


@lru_cache(maxsize=16)
def identity(key,axis=False):
    digest=hashlib.sha256()
    for f in ['bridge_measure.py','bridge_native.py','bridge_kernel.cpp','geometry.py']:
        digest.update((ROOT/'src'/'actx'/f).read_bytes())
    digest.update(source(axis).encode())
    digest.update(json.loads((ROOT/'data/checksums.json').read_text())[key]['sha256'].encode())
    return digest.hexdigest()


def atomic(file,**fields):
    tmp=file.with_suffix('.part.npz')
    np.savez(tmp,**fields)
    tmp.replace(file)


def measure(p,label,key,factor,workers=5,resume=False,axis=False):
    start=time.monotonic()
    meta=identity(key,axis)
    out=np.zeros((len(p),3,4),float)
    order=np.argsort(p.dec.values,kind='stable')
    dest=path(label+('_axis' if axis else ''),key,factor)
    chunks=DERIVED/'bridge_chunks'
    chunks.mkdir(exist_ok=True)
    with fits.open(raw(key),memmap=True) as hdul:
        im,h=hdul[0].data,hdul[0].header
        for j in range(0,len(p),BATCH):
            ids=order[j:j+BATCH]
            b=p.iloc[ids]
            geom=b[['ra','dec','sep','phi']].to_numpy()
            ck=chunks/f'{dest.stem}_{j}.npz'
            if resume and ck.is_file():
                with np.load(ck) as f:
                    assert f['meta']==meta and np.array_equal(f['geometry'],geom)
                    v=f['data']
            else:
                v=native(*geom.T,factor,im,h,workers=workers,axis=axis)
                if key!='tsznull':
                    v*=1.e6
                atomic(ck,geometry=geom,data=v,meta=meta)
            out[ids]=v
            if j%(BATCH*3)==0 or j+BATCH>=len(p):
                print(label,key,factor,j+len(b),'of',len(p),round(time.monotonic()-start,1),'seconds',flush=True)
    np.testing.assert_allclose(out[:,:,0],out[:,:,2]-out[:,:,3],atol=5.e-12)
    atomic(dest,ida=p.ida.values,idb=p.idb.values,meta=meta,data=out)


def load(p,key='cib4',factor=2.,label='spec'):
    with np.load(path(label,key,factor)) as z:
        assert np.array_equal(z['ida'],p.ida.values) and np.array_equal(z['idb'],p.idb.values)
        return z['data']


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--label',choices=['spec','photo'],default='spec')
    ap.add_argument('--workers',type=int,default=5)
    ap.add_argument('--resume',action='store_true')
    ap.add_argument('--axis',action='store_true',help='Reject radial midpoint profiles as well')
    ap.add_argument('--factor',type=float,choices=FACTORS,default=2.)
    ap.add_argument('maps',nargs='+',choices=MAPS)
    args=ap.parse_args()
    p=pairs(args.label)
    for key in args.maps:
        measure(p,args.label,key,args.factor,args.workers,args.resume,args.axis)
