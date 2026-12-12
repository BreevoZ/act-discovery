"""V5b. Direct local sums of the band-limited lens prediction by annulus and relative z."""
import argparse
import ctypes as ct
from functools import lru_cache
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from .tomo_maps import read,FOLDER,SLICES,OUT,CAP,beam,longbands,atomic,NZ
from .lrg_catalog import Sky,I64,ARCMIN
from .sky_basis import compile_local,F64

EDGES=np.array([.2,3.,8.,30.,60.])
CUTS=np.array([.01,.05,.08])
RINGS=['center','inner','outer','field','far']
RELATIVE=['near','separated','tail','remote']
STEPS=65536
BATCH=4800


def impulse(chord2):
    """Sum the two harmonic-band responses at squared chord distance on the unit sphere."""
    x=1.-.5*np.asarray(chord2)
    p=np.ones_like(x)
    q=x.copy()
    ell=np.arange(CAP+1)
    f=longbands()*((2.*ell+1.)*beam(ell)/(4.*np.pi))
    out=np.zeros((len(x),2))
    assert not f[:,:2].any()
    for l in range(2,CAP+1):
        p,q=q,((2*l-1)*x*q-(l-1)*p)/l
        out[:,0]+=f[0,l]*q
        out[:,1]+=f[1,l]*q
    return out


@lru_cache(maxsize=1)
def window():
    limit=(2.*np.sin(.5*EDGES[-1]*ARCMIN))**2
    return impulse(np.linspace(0.,limit,STEPS+1))


@lru_cache(maxsize=1)
def native():
    extra={'lrg_shared.inc':Path(__file__).with_name('lrg.cpp').read_text()}
    f=compile_local('tomo_project',extra).project
    i=ct.c_int
    f.restype=i
    f.argtypes=[i,F64,I64,F64,F64,F64,F64,F64,F64,i,F64,i]
    return f


def compute(sky,ra,dec,z,scale):
    t=np.column_stack([ra,dec,z]).astype(float)
    assert t.shape==(len(ra),3) and np.isfinite(t).all() and scale.shape==(NZ,2)
    assert len(EDGES)==5 and len(CUTS)==3 and len(SLICES)==8 and window().shape==(STEPS+1,2)
    out=np.zeros((len(t),NZ,len(EDGES),len(CUTS)+1,2,2,2))
    rc=native()(len(t),t,sky.index,sky.records,EDGES,SLICES,CUTS,
                np.ascontiguousarray(scale),window(),STEPS,out,sky.workers)
    if rc or not np.isfinite(out).all():
        raise RuntimeError('Invalid direct field sum')
    return out


def factors():
    df=pd.read_csv(FOLDER/'weights_weighted.csv',float_precision='round_trip')
    return df[['gal_factor','random_factor']].values


def chunks(a,base):
    for i in range(0,len(a),BATCH):
        p=a.iloc[i:i+BATCH]
        q=FOLDER/(f'local_{base}_{i:06d}.npz')
        if base=='ref':
            z=np.where(np.isfinite(p.ref.values),p.ref.values,p.z.values)
        elif base=='wh':
            z=p.z.values
        else:
            raise ValueError('Bad base')
        yield p,q,z


def verify(h,a,z,scale):
    for key,x in [('ids',a.id.values),('redshift',z),('ra',a.ra.values),('dec',a.dec.values),
                  ('angles',EDGES),('scale',scale),('cut',CUTS),('steps',STEPS)]:
        np.testing.assert_equal(h[key],x)


def batches(a,base='ref'):
    scale=factors()
    for p,q,z in chunks(a,base):
        with np.load(q) as f:
            verify(f,p,z,scale)
            yield p,f['values']


def run(resume):
    a,_,_=read()
    start=monotonic()
    sky=Sky()
    scale=factors()
    for base in ['ref','wh']:
        for p,q,z in chunks(a,base):
            if resume and q.exists():
                with np.load(q) as h:
                    verify(h,p,z,scale)
                continue
            x=compute(sky,p.ra.values,p.dec.values,z,scale)
            atomic(q,values=x,redshift=z,ids=p.id.values,ra=p.ra.values,dec=p.dec.values,
                   scale=scale,angles=EDGES,cut=CUTS,steps=STEPS)
            print(q.name,round(monotonic()-start,1),flush=True)
    p=pd.DataFrame(window()[::256],columns=['low','middle'])
    p['theta']=2*np.arcsin(np.sin(EDGES[-1]*ARCMIN/2.)*np.sqrt(np.linspace(0.,1.,len(p))))/ARCMIN
    p.to_csv(OUT/'tomo_kernel.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--resume',action='store_true')
    opt=parser.parse_args()
    run(opt.resume)
