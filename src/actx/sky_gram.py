"""J2. Stream simultaneous WH24 radial basis fits to ACT CAR tiles.

Store only each tile's area, coverage and intercept-marginalized normal
equations. CPU by default, double-precision cuBLAS available on approved runs.
"""
import argparse
from contextlib import ExitStack
from concurrent.futures import ThreadPoolExecutor
from collections import deque
import hashlib
import json
from pathlib import Path
from time import monotonic
import numpy as np
from astropy.io import fits
from .bridge_measure import atomic
from .fetch import raw,ROOT,DERIVED
from .sky_basis import Sources,NCOL,render,renderer
from .surroundings import wh_table

TILE=240
KEYS=['cib4','y4','tsznull']
UNITS=[1.e6,1.e6,1.]
ROWS=NCOL+len(KEYS)+1
FOLDER=DERIVED/'sky_gram'


def fingerprint():
    manifest=json.loads((ROOT/'data/checksums.json').read_text())
    manifest.update(json.loads((ROOT/"data/ancillary_checksums.json").read_text()))
    digest=hashlib.sha256()
    for key in KEYS+['wh','mask4']:
        digest.update(manifest[key]['sha256'].encode())
    for name in ['sky_gram.py','sky_basis.py','sky_renderer.cpp','radial.hpp','gpu_gram.py',
                 'catalog.py','surroundings.py','geometry.py']:
        digest.update(Path(__file__).with_name(name).read_bytes())
    return digest.hexdigest()


def marginal(g):
    """Eliminate last (per-tile intercept) column/row via the Schur complement."""
    assert g[-1,-1]>0
    c=g[:-1,:-1]-np.outer(g[:-1,-1],g[-1,:-1])/g[-1,-1]
    return .5*(c+c.T)


def coords(hdr,x,y):
    ra=(hdr['CRVAL1']+(x+1-hdr['CRPIX1'])*hdr['CDELT1'])%360
    dec=(y+1-hdr['CRPIX2'])*hdr['CDELT2']
    return ra,dec


def check_maps(images,mask,header):
    for hdu in images:
        for key in ('NAXIS1','NAXIS2','CRPIX1','CRPIX2','CRVAL1','CRVAL2','CDELT1','CDELT2'):
            assert hdu.header[key]==header[key]
    for key in ('NAXIS1','NAXIS2','CRPIX1','CRVAL1','CRVAL2','CDELT1','CDELT2'):
        assert mask.header[key]==header[key]
    assert mask.header['CRPIX2']-header['CRPIX2']==.5
    assert header['NAXIS1']%TILE==header['NAXIS2']%TILE==0


def mask_rows(data,y):
    """Science row j falls half a pixel above mask row j."""
    stop=min(y+TILE,data.shape[0]-1)
    valid=np.zeros((TILE,data.shape[1]),bool)
    valid[:stop-y]=(data[y:stop]>.99)&(data[y+1:stop+1]>.99)
    return valid


def design(header,x0,y0,weight,objects,images):
    v=render(header,x0,y0,weight,objects,extra=len(KEYS)+1)
    v[-1]=weight.ravel()
    for row,hdu,unit in zip(v[NCOL:-1],images,UNITS):
        a=hdu.data[y0:y0+TILE,x0:x0+TILE]
        row[:]=np.where(weight>0,a,0.).ravel()*(v[-1]*unit)
    if not np.isfinite(v[NCOL:]).all():
        raise ValueError('Nonfinite science data on a valid pixel')
    return v


def stripe(header,y0,sources,mask,images,workers,gpu):
    valid=mask_rows(mask.data,y0)
    npix=valid.reshape((TILE,-1,TILE)).sum(axis=(0,2))
    loc=np.flatnonzero(npix)
    x0=loc*TILE
    r=(TILE-1)*.5
    ra,dec=coords(header,x0+r,np.full(len(x0),y0+r))
    weighted=valid*np.sqrt(np.cos(np.deg2rad(coords(header,0,y0+np.arange(TILE))[1])))[:,None]
    gram=np.zeros((len(x0),ROWS-1,ROWS-1))
    areas=np.zeros(len(x0))
    accuracy=np.full(len(x0),np.nan)
    count=np.zeros(len(x0),int)
    if len(x0):
        bound=np.deg2rad(r*np.hypot(header['CDELT1'],header['CDELT2']))
        ptr,ids=sources.intersect(ra,dec,bound,workers)
        count[:]=np.diff(ptr)
        def prepare(j):
            x=x0[j]
            return design(header,x,y0,weighted[:,x:x+TILE],sources.rows[ids[ptr[j]:ptr[j+1]]],images)
        def finish(j,v):
            if gpu is not None:
                g=gpu(v)
                if j==np.argmax(count):
                    reference=v@v.T
                    scale=np.sqrt(np.diag(reference))
                    error=np.abs(g-reference)/np.maximum(1.,scale[:,None]*scale)
                    accuracy[j]=error.max()
                    if accuracy[j]>2.e-12:
                        raise ArithmeticError('Large cuBLAS difference vs CPU')
            else:
                g=v@v.T
            areas[j]=g[-1,-1]
            gram[j]=marginal(g)
        # Bounded prefetch. Only the main thread may call CUDA.
        with ThreadPoolExecutor(max_workers=workers) as ex:
            queue=deque()
            for j in range(len(x0)):
                queue.append((j,ex.submit(prepare,j) if gpu else ex.submit(lambda i: finish(i,prepare(i)),j)))
                if len(queue)>=workers+1 or j==len(x0)-1:
                    while len(queue)>=workers+1 or (queue and j==len(x0)-1):
                        i,job=queue.popleft()
                        a=job.result()
                        if gpu:
                            finish(i,a)
                        del a,job
    return dict(ra=ra,dec=dec,gram=gram,area=areas,pixels=npix[loc],candidates=count,
                x=x0,y=np.full_like(x0,y0),accuracy=accuracy)


def load():
    meta=fingerprint()
    parts=[]
    for y in range(0,fits.getheader(raw(KEYS[0]))['NAXIS2'],TILE):
        with np.load(FOLDER/f'y{y:05d}.npz') as z:
            if z['meta']!=meta:
                raise ValueError('Out-of-date Gram matrix')
            parts.append({k:z[k] for k in z.files if k not in ('meta','device')})
    return {k:np.concatenate([p[k] for p in parts]) for k in parts[0]}


def run(use_gpu=False,workers=4,resume=False,only=None):
    if not 1<=workers<=12:
        raise ValueError('Choose 1 to 12 worker threads')
    start=monotonic()
    meta=fingerprint()
    FOLDER.mkdir(parents=True,exist_ok=True)
    with ExitStack() as stack:
        def read(key):
            a=stack.enter_context(fits.open(raw(key),memmap=True))[0]
            assert a.data is not None
            return a
        images=[read(k) for k in KEYS]
        mask=read('mask4')
        header=images[0].header
        check_maps(images,mask,header)
        renderer()
        sources=Sources(wh_table(),header)
        gpu=None
        if use_gpu:
            from .gpu_gram import gpu_gram
            gpu=stack.enter_context(gpu_gram(ROWS,TILE*TILE))
        for y in range(0,header['NAXIS2'],TILE):
            if only is not None and y!=only:
                continue
            dest=FOLDER/f'y{y:05d}.npz'
            if resume and dest.is_file():
                with np.load(dest) as f:
                    if f['meta']!=meta:
                        raise ValueError(f'Out-of-date cache {dest}')
                continue
            result=stripe(header,y,sources,mask,images,workers,gpu)
            err=result['accuracy']
            error=np.nanmax(err) if np.isfinite(err).any() else None
            print('y',y,'tiles',len(err),'pixels',result['pixels'].sum(),'error',error,
                  'seconds',round(monotonic()-start,1),flush=True)
            atomic(dest,**result,meta=meta,device='gpu' if use_gpu else 'cpu')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--gpu',action='store_true')
    ap.add_argument('--resume',action='store_true')
    ap.add_argument('--workers',type=int,default=4)
    ap.add_argument('--only',type=int,choices=range(0,10320,TILE))
    a=ap.parse_args()
    run(a.gpu,a.workers,a.resume,a.only)
