"""M. Central apertures with equal-radius angular controls around a neighbor."""
import argparse
from contextlib import ExitStack
import ctypes as ct
from functools import lru_cache
import hashlib
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from astropy.io import fits
from .exclusion import arcmin_mpc
from .fetch import ROOT,DERIVED,raw
from .bridge_measure import atomic
from .geometry import ARCMIN,car_xy,destination,vector
from .surroundings import wh_table
from .sky_basis import NCOL,Sources,F64,compile_local
from .sky_gram import KEYS,fingerprint
from .sky_fit import fold,BUFFER

BATCH=1500
FOLDER=DERIVED/'neighbor'
SIGMA=.75
ANGLES=np.arange(8)*np.pi/4


def select(w):
    cols=['ra','dec','sep','eta','dv','ta','tb','z','ida','idb','massa','massb']
    p=pd.read_csv(DERIVED/'wide_spec.csv',usecols=cols,float_precision='round_trip')
    keep=(p.sep>=3)&(p.massa<=3)&(p.massb>=.47)
    p=p[keep].copy()
    x=pd.Index(w.id).get_indexer(p[['ida','idb']].to_numpy().ravel()).reshape(-1,2)
    assert (x>=0).all() and w.spec.values[x].min()==1
    r=w.r500.values[x].max(axis=1)
    p['q']=p.sep.values/(arcmin_mpc(p.z.values)*r)
    for label,j in zip('ab',x.T):
        p['idx'+label]=j
        for key in ['ra','dec','z']:
            p[key+label]=w[key].values[j]
        np.testing.assert_equal(p['mass'+label].values,w.mass.values[j])
    return p[(p.q>=1.65)&(p.q<6.5)].reset_index(drop=True)


def contrast(order):
    # Residual of projecting out circular harmonics 0,...,order-1.
    if order<1 or order>4:
        raise ValueError('Need between 1 and 4 removed orders')
    D=1+2*np.cos(np.arange(1,order)[:,None]*ANGLES).sum(axis=0)
    w=np.eye(8)[0]-D/8.
    return w/w[0]


def anchors(p,header):
    a=p[['raa','rab']].values
    d=p[['deca','decb']].values
    u=vector(a[:,::-1],d[:,::-1],a,d)
    np.testing.assert_allclose(abs(u),np.broadcast_to(p.sep.values[:,None],a.shape),rtol=2.e-10)
    ra,dec=destination(a[:,::-1,None],d[:,::-1,None],p.sep.values[:,None,None],
                       np.angle(u)[:,:,None]+ANGLES)
    x,y=car_xy(header,ra,dec)
    return np.ascontiguousarray(np.stack([x,y,np.deg2rad(dec)],axis=-1))


@lru_cache(maxsize=1)
def library():
    f=compile_local('neighbor').anchors
    i,d=ct.c_int,ct.c_double
    im=np.ctypeslib.ndpointer(dtype=np.dtype('>f4'),ndim=2,flags='C_CONTIGUOUS')
    idx=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
    f.argtypes=[i,F64,idx,idx,F64,im,im,im,i,i,d,d,d,F64,F64,F64,i,i]
    f.restype=i
    return f


def measure(p,src,header,images,workers,discrete=False):
    geom=anchors(p,header)
    assert np.isfinite(geom).all() and (abs(geom[:,:,:,2])<1.4).all()
    assert 0<workers<=12 and len(images)==3
    assert all(im.shape==(header['NAXIS2'],header['NAXIS1']) for im in images)
    steps=np.deg2rad([header['CDELT1'],header['CDELT2']])
    radius=(1.5*p.sep.values+5.5*SIGMA)*ARCMIN
    ptr,ix=src.intersect(p.ra.values,p.dec.values,radius,workers)
    Y=np.zeros((len(p),2,2,3))
    data=np.zeros((len(ix),2,2,3))
    weights=np.stack([contrast(1),contrast(3)])
    status=library()(len(p),geom,ptr,ix,src.rows,*images,*images[0].shape,*steps,
                     SIGMA*ARCMIN,weights,Y,data,int(discrete),workers)
    if status or not np.isfinite(Y).all() or not np.isfinite(data).all():
        raise RuntimeError(f'Invalid neighbor integrals, {status} problems')
    return ix,ptr,Y,data


def compress(p,src,ix,ptr,Y,data):
    i=np.repeat(np.arange(len(p)),np.diff(ptr))
    col=src.rows[ix,3].astype(int)[:,None]+np.arange(3)
    X=np.zeros((len(p),NCOL,2,2))
    np.add.at(X,(i[:,None],col),data.transpose(0,3,1,2))
    own=np.empty_like(Y)
    comp=np.empty_like(Y)
    ids=p[['idxa','idxb']].values
    for j in range(2):
        use=ix==ids[i,j]
        np.testing.assert_equal(i[use],np.arange(len(p)))
        own[:,j]=data[use,j]
        comp[:,1-j]=data[use,1-j]
    first=src.rows[ids,3].astype(int)
    return dict(Y=Y,X=X.transpose(0,2,3,1).copy(),own=own,comp=comp,first=first)


def batches(p):
    folder=Path(__file__).parent
    sha=hashlib.sha256(fingerprint().encode())
    for name in ['neighbor_measure.py','neighbor.cpp']:
        sha.update((folder/name).read_bytes())
    for start in range(0,len(p),BATCH):
        b=p.iloc[start:start+BATCH]
        g=b[['idxa','idxb','ra','dec','sep','ida','idb']].values
        meta=hashlib.sha256(sha.digest()+g.tobytes()).hexdigest()
        yield FOLDER/f'{start:07d}.npz',meta,start,b


def validate(p,src,header,images,workers):
    p=p.iloc[np.random.default_rng(76372).choice(len(p),1000,replace=False)]
    with np.load(DERIVED/'sky_fit.npz') as f:
        ref=f['baseline'][:,:,0]
    r=[compress(p,src,*measure(p,src,header,images,workers,q)) for q in [False,True]]
    np.testing.assert_equal(r[0]['Y'],r[1]['Y'])
    beta=ref[fold(p.ra.values)]
    output=[]
    for x in r:
        x['prediction']=np.einsum('nijk,nk->nij',x['X'],beta)
        x['leakage']=x['comp']
    for k in ['X','own','prediction','leakage']:
        dif=r[0][k]-r[1][k]
        for t in [0,1]:
            v=dif[:,:,t]
            output.append(dict(quantity=k,order=1+2*t,n_pairs=len(p),
                               max_analytic=np.max(abs(r[0][k][:,:,t])),
                               max_direct=np.max(abs(r[1][k][:,:,t])),
                               max_diff=np.max(abs(v)),rms_diff=np.sqrt(np.mean(v**2))))
    table=pd.DataFrame(output)
    print(table.to_string(index=False),flush=True)
    table.to_csv(ROOT/'results/neighbor_native.csv',index=False,float_format='%.10g')
    assert max(table.max_diff)<5.e-5


def run(resume=False,workers=5):
    start=monotonic()
    w=wh_table()
    p=select(w)
    FOLDER.mkdir(parents=True,exist_ok=True)
    r=(1.5*p.sep.values+5.5*SIGMA)*ARCMIN
    gap=BUFFER-1.-np.rad2deg(np.arcsin(np.sin(r)/np.cos(np.deg2rad(p.dec.values))))
    assert gap.min()>0
    print('Pairs',len(p),'training gap in RA at least',gap.min(),flush=True)
    with ExitStack() as stack:
        hdus=[stack.enter_context(fits.open(raw(k),memmap=True))[0] for k in KEYS]
        header=hdus[0].header
        for h in hdus[1:]:
            assert all(h.header[k]==header[k] for k in ['CRVAL1','CRPIX1','CRPIX2','CDELT1','CDELT2'])
        src=Sources(w,header)
        images=[h.data for h in hdus]
        validate(p,src,header,images,workers)
        for file,meta,j,b in batches(p):
            if resume and file.exists():
                with np.load(file) as f:
                    if f['meta']!=meta:
                        raise ValueError('Stale neighbor data')
                continue
            out=compress(b,src,*measure(b,src,header,images,workers))
            atomic(file,meta=meta,**out)
            if j%(BATCH*10)==0 or j+len(b)==len(p):
                print(j+len(b),'of',len(p),'seconds',round(monotonic()-start,1),flush=True)


def load(p):
    data={}
    for file,meta,j,b in batches(p):
        with np.load(file) as z:
            if z['meta']!=meta:
                raise ValueError('Stale neighbor data')
            for k in ['Y','X','own','comp','first']:
                value=z[k]
                if k not in data:
                    data[k]=np.empty((len(p),)+value.shape[1:],dtype=value.dtype)
                data[k][j:j+len(b)]=value
    return {k:v.reshape((len(p)*2,)+v.shape[2:]) for k,v in data.items()}


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,default=5)
    ap.add_argument('--resume',action='store_true')
    args=ap.parse_args()
    run(args.resume,args.workers)
