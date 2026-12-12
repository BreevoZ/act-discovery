"""W. Exact spectra in angular rings and in each entire 6 degree parent cell."""
from time import monotonic
from functools import lru_cache
import ctypes as ct
import numpy as np
import pandas as pd
from .conditional_data import FOLDER,TRACERS,population,spectra
from .sky_basis import compile_local,F64
from .lrg_catalog import atomic,I64,ARCMIN
from .robustness import xyz

ANGLES=np.array([.2,3.,8.,15.,30.,60.])
U=np.array([.005,.01,.025,.05,.065,.08,.10,.15])
POWER=['main','raw','no_sys','deep']


def optical():
    x=pd.read_csv(FOLDER/'optical.csv',float_precision='round_trip')
    assert x.id.is_unique and len(x)>500000
    return x


def weighted(c,choices):
    return np.column_stack([{'main':c.w.values,'raw':np.ones(len(c)),'no_sys':c.w.values/c.imaging.values,
                             'deep':c.w.values*c.deep.values}[k] for k in choices])


def cell_cdf(q,c,w,cuts=U):
    """Integrate exactly over spectra from the same geographic cell as the target."""
    if w.ndim!=2 or len(w)!=len(c):
        raise ValueError('Invalid weights')
    t=q.region.values
    g=c.region.values
    result=np.zeros((len(t),len(cuts)+1,2,w.shape[1]))
    groups=np.unique(t)
    def members(x):
        order=np.argsort(x,kind='stable')
        limit=np.searchsorted(x[order],groups)
        top=np.searchsorted(x[order],groups,side='right')
        return [order[i:j] for i,j in zip(limit,top)]
    for i,j in zip(members(t),members(g)):
        if not len(j):
            continue
        h=j[np.argsort(c.z.values[j],kind='stable')]
        spec=c.z.values[h]
        sums=np.concatenate([np.zeros((1,w.shape[1])),w[h].cumsum(axis=0)])
        z=q.z.values[i,None]
        dz=(1.+z)*cuts[None,:]
        center=np.searchsorted(spec,z)
        low=np.searchsorted(spec,z-dz,side='right')
        high=np.searchsorted(spec,z+dz,side='left')
        index=np.concatenate([np.zeros_like(center),low[:,::-1],center,high,
                              np.full_like(center,len(spec))],axis=1)
        windows=np.diff(sums[index],axis=1)
        k=len(cuts)+1
        result[i,:,0]=windows[:,:k][:,::-1]
        result[i,:,1]=windows[:,k:]
    return result


@lru_cache(maxsize=1)
def native():
    i=ct.c_int
    f=compile_local('conditional').conditional
    f.argtypes=[i,i,F64,F64,I64,i,F64,i,F64,i,F64,F64,i]
    f.restype=i
    return f


def coords(a):
    return np.ascontiguousarray(np.column_stack([xyz(a.ra.values,a.dec.values),a.z.values]),float)


def angular(q,c,w,angles=ANGLES,cuts=U,workers=6):
    """Restrict both catalogs to the same region. No polar holes, no flat-sky distances."""
    angles=np.ascontiguousarray(angles,float)
    cuts=np.ascontiguousarray(cuts,float)
    if not (0<len(q)<2**31 and 0<len(c)<2**31 and w.ndim==2 and len(w)==len(c)
            and 0<workers<=10 and (np.diff(angles)>0.).all() and (np.diff(cuts)>0.).all()
            and cuts[0]>0. and angles[0]>0. and angles[-1]<=180. and np.isfinite(w).all()):
        raise ValueError('Bad annular count inputs')
    g=c.region.values
    t=q.region.values
    # Regions are small integer labels. The 256 degree stride prevents interleaving.
    assert max(abs(g).max(),abs(t).max())<1.e6 and np.isfinite(c.z).all() and np.isfinite(q.z).all()
    x=256.*g+c.dec.values
    order=np.argsort(x,kind='stable')
    margin=angles[-1]/60.+1.e-6
    y=t*256.+q.dec.values
    limits=np.ascontiguousarray(np.searchsorted(x[order],y[:,None]+np.array([-margin,margin])),np.int64)
    X=coords(q)
    Y=coords(c)[order]
    assert np.isfinite(X).all() and np.isfinite(Y).all()
    out=np.zeros((len(q),len(angles),len(cuts)+1,2,w.shape[1]))
    err=native()(len(q),len(c),X,Y,limits,len(angles),angles*ARCMIN,len(cuts),cuts,
                 w.shape[1],np.ascontiguousarray(w[order],float),out,workers)
    if err:
        raise RuntimeError('Spectral counts failed')
    return out


def save(q,t,key,x,b,angles,cuts):
    FOLDER.mkdir(exist_ok=True)
    if (x<0.).any() or (b<0.).any() or not (np.isfinite(x).all() and np.isfinite(b).all()):
        raise ValueError('Invalid counts')
    np.testing.assert_array_less(x.sum(axis=1),b+1.e-6)
    atomic(FOLDER/f'{t}_{key}.npz',angle=angles,cuts=cuts,ids=q.id.values,region=q.region.values,
           z=q.z.values,counts=x,cell=b)


def compute(q,c,t):
    time=monotonic()
    for name,choices,angles,cuts in [
        ('main',['main'],ANGLES,U),
        ('checks',['raw','no_sys']+(['deep'] if t in ('elg','lrg') else []),
         np.array([8.,30.]),np.array([.01,.05,.065]))]:
        w=weighted(c,choices)
        b=cell_cdf(q,c,w,cuts)
        x=angular(q,c,w,angles,cuts)
        for j,choice in enumerate(choices):
            save(q,t,choice,x[...,j],b[...,j],angles,cuts)
        print(t,name,len(q),len(c),round(monotonic()-time,1),flush=True)
        del x,b,w


def load(a,t,variant='main'):
    with np.load(FOLDER/f'{t}_{variant}.npz') as f:
        idx=pd.Index(a.id)
        idx=idx.get_indexer(f['ids'])
        assert (idx>=0).all()
        q=a.iloc[idx].reset_index(drop=True).assign(region=f['region'])
        np.testing.assert_array_equal(q.z.values,f['z'])
        return q,(f['counts'],f['cell'],f['angle'],f['cuts'])


if __name__=='__main__':
    a=optical()
    for t in TRACERS:
        compute(*population(a,t,spectra(t)),t)
