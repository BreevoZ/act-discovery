"""Exact angular and wavelength differences for a template-free spectroscopic check."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path
import json
from time import monotonic
import numpy as np
import pandas as pd
from . import alias_slice as win, selection_rings as sr, conditional_data as cd
from .sky_basis import compile_local,F64
from .compact import signature, write_npz
from .fetch import raw,sha,DATA

C=win.C
FOLDER=win.cg.rl.vd.FOLDER/'compact'/'line_pairs'
FG={'desi':(.4,1.1),'sdss':(.43,1.),'cmass':(.43,.70)}
LINES=list(win.LINES)
LOG=C*np.log(np.array(list(win.LINES.values()))/win.OII)
ANG=np.array([0.,1.,3.,10.,15.,24.])
DV=np.array([-2050,-1650,-1250,-1000,-800,-600,-400,-200,0,
                 200,400,600,800,1000,1250,1650,2050],float)
SHIFT=np.array([-20000,-16000,-12000,-8000,-4000,4000,8000,12000,16000,20000],float)
SPAN=len(DV)-1+len(SHIFT)
NC=2+len(LINES)*SPAN
I64=np.ctypeslib.ndpointer(dtype=np.int64,ndim=1,flags='C_CONTIGUOUS')


@lru_cache(maxsize=1)
def kernel():
    f=compile_local('alias_pairs').line_pairs
    f.argtypes=[ct.c_int]*6+[ct.c_double]*3+[F64,F64,I64,I64,F64,F64,F64,F64,F64]
    f.restype=ct.c_int
    return f


def reference(name):
    if name=='desi':
        return cd.spectra('lrg')
    d=cd.spectra('cmass')
    if name=='cmass':
        return d
    if name!='sdss':
        raise ValueError('unknown reference')
    r=cd.spectra('dr16lrg')
    return pd.concat([d,r[r.z>.70]],ignore_index=True)


def pack(a,weight):
    v=sr.points(a.ra.values,a.dec.values)
    d=np.ascontiguousarray(np.column_stack([v,C*np.log1p(a.z.values),weight]),dtype=np.float64)
    if d.shape!=(len(a),5) or not np.isfinite(d).all():
        raise ValueError('invalid coordinates')
    return d


def pairs(t,mark,r,bounds,workers=5):
    x=pack(t,mark)
    y=pack(r,r.w)
    lower,upper=C*np.log1p(bounds)
    if (y[:,3]<=lower).any() or (y[:,3]>=upper).any():
        raise ValueError('reference redshift')
    l=np.column_stack([t.block.values,t.north.values])
    ptr=np.ascontiguousarray(np.r_[0,1+np.flatnonzero(np.any(l[1:]!=l[:-1],axis=1)),len(t)],np.int64)
    groups=l[ptr[:-1]]
    if len(groups)!=len(np.unique(groups,axis=0)):
        raise ValueError('order by sky and cap')
    sq=(2.*np.sin(.5*ANG*sr.ARCMIN))**2
    step=max(.01,np.sqrt(sq[-1])*(1+1.e-10))
    side=int(2./step)+1
    ix=np.floor((1.+y[:,:3])/step).astype(np.int64)
    if ix.min()<0 or ix.max()>=side:
        raise ValueError('angular index')
    key=(ix[:,0]*side+ix[:,1])*side+ix[:,2]
    ids=np.zeros(side**3+1,np.int64)
    ids[1:]=np.bincount(key,minlength=side**3).cumsum()
    pool=np.ascontiguousarray(y[np.argsort(key,kind='stable')])
    out=np.zeros((len(groups),len(ANG)-1,NC,4))
    if (len(LOG),len(DV),len(SHIFT),len(ANG))!=(4,17,10,6):
        raise ValueError('native layout')
    if kernel()(len(t),len(r),len(groups),side,workers,NC,step,lower,upper,x,pool,ptr,ids,
                sq,LOG,DV,SHIFT,out):
        raise ValueError('native pair failure')
    eligible=(x[:,3,None]-LOG[None,:]>lower+2050.)&(x[:,3,None]-LOG[None,:]<upper-2050.)
    sizes=np.add.reduceat(eligible.astype(np.int64),ptr[:-1],axis=0)
    return dict(groups=groups,n=np.diff(ptr),eligible=sizes,counts=out)


def targets():
    t=win.elgs().sort_values(['block','north'],kind='stable',ignore_index=True)
    w,_,_,_=win.sc.lr.strata(t)
    return t,w-1.


def signature_key():
    d=json.loads((DATA/'checksums.json').read_text())
    for tag in ['lrg','elg','cmass','dr16lrg']:
        for cap in ['ngc','sgc']:
            name=tag+'_'+cap
            if sha(raw(name))!=d[name]['sha256']:
                raise ValueError('unexpected raw checksum')
    return signature(Path(__file__),Path(__file__).with_suffix('.cpp'),Path(win.__file__),
                     Path(sr.__file__),Path(cd.__file__),DATA/'checksums.json')


def run():
    start=monotonic()
    spec=signature_key()
    t,m=targets()
    h=signature(spec,t.ra.values,t.dec.values,t.z.values,t.id.values,t.block.values,m)
    result={}
    for name,bounds in FG.items():
        dest=FOLDER/f'{name}.npz'
        r=reference(name)
        ident=signature(h,name,bounds,r.ra.values,r.dec.values,r.z.values,r.w.values)
        if not dest.exists():
            a=pairs(t,m,r,bounds)
            write_npz(dest,ident=ident,**a)
        with np.load(dest,allow_pickle=False) as f:
            if ident!=str(f['ident']):
                raise ValueError('stale line correlation')
            a={k:f[k] for k in ['n','eligible','groups','counts']}
        x=a['counts']
        if (not np.isfinite(x).all() or x.shape!=(len(a['groups']),5,NC,4)
            or a['n'].sum()!=len(t) or (x[:,:,0,2]<x[:,:,1,2]).any()):
            raise ValueError('bad pair summaries')
        print(name,len(t),len(r),a['eligible'].sum(axis=0),round(monotonic()-start,2),flush=True)
        result[name]=a
    return result


if __name__=='__main__':
    run()
