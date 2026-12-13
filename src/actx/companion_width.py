"""Galaxy-centered neighborhood features for the conditional width experiment."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path
import numpy as np
import pandas as pd
from . import velocity_data as vd,velocity_aperture as va,coherence as c
from .sky_basis import compile_local,F64
from .geometry import ARCMIN
from .compact import signature

LIMITS={'cmass':(.43,.70),'low':(.4,.70),'high':(.75,1.10)}
EDGES=np.array([0,1.5,2.5,3.5,5.,10.,20.])
BASE=vd.FOLDER/'compact'/'width'
OUT=vd.OUT
CHANNELS=[f'{key}_{radius:g}' for radius in va.RADII for key in va.COLUMNS]
PRIMARY='y4_2.1'


@lru_cache(maxsize=1)
def native():
    func=compile_local('companion_width').companion_counts
    func.argtypes=[ct.c_int]*4+[ct.c_double,F64,F64,
        np.ctypeslib.ndpointer(dtype=np.int64,ndim=1,flags='C_CONTIGUOUS'),
        F64,ct.c_double,F64,ct.c_int]
    func.restype=ct.c_int
    return func


def coords(t):
    p=c.points(t.ra.values,t.dec.values)
    if (not t.id.is_unique or (np.abs(t.id.values)>2**52).any() or
        (t.z<=-1).any() or not np.isfinite(t.z).all()):
        raise ValueError('galaxy identity')
    return np.ascontiguousarray(np.c_[p,t.id.values,c.C*np.log1p(t.z.values)],float)


class Neighbors:
    def __init__(self,t):
        u=coords(t)
        self.step=.01
        self.side=int(2./self.step)+1
        self.edge=(2.*np.sin(.5*EDGES*ARCMIN))**2
        grid=np.floor((1.+u[:,:3])/self.step).astype(np.int64)
        if (grid.min()<0 or grid.max()>=self.side or not np.isfinite(t.weight).all() or
            (t.weight<=0.).any()):
            raise ValueError('reference')
        code=(grid[:,0]*self.side+grid[:,1])*self.side+grid[:,2]
        self.index=np.zeros(self.side**3+1,np.int64)
        self.index[1:]=np.cumsum(np.bincount(code,minlength=self.side**3))
        order=np.argsort(code,kind='stable')
        self.data=np.ascontiguousarray(np.c_[u,t.weight.values][order],float)

    def count(self,a,workers=5):
        centers=coords(a)
        ans=np.zeros((len(a),6,10))
        ret=native()(len(a),len(self.data),self.side,workers,self.step,centers,
                     self.data,self.index,self.edge,ARCMIN,ans,60)
        if ret or not np.isfinite(ans).all():
            raise ValueError(('neighbor search or self link',ret))
        return ans


def tracer(tag):
    if tag not in LIMITS:
        raise ValueError('sample')
    return 'cmass' if tag=='cmass' else 'lrg'


def population(tag):
    source=tracer(tag)
    a=vd.sample(source)
    ref=vd.catalog(source)
    lo,hi=LIMITS[tag]
    ref=ref[(ref.z>lo)&(ref.z<hi)]
    r=c.C*np.log1p(a.z.to_numpy())
    valid=(r>=c.C*np.log1p(lo)+6000.)&(r<=c.C*np.log1p(hi)-6000.)
    marked=a.loc[valid].copy()
    idx=marked.sort_values('block',kind='stable').index
    data=va.read(source,a)[idx]
    marked=a.loc[idx].reset_index(drop=True)
    if not np.isfinite(data).all() or len(np.unique(marked.id))!=len(idx):
        raise ValueError('aperture sample')
    return marked,ref,data.reshape(len(data),-1)


def controls(a,t,*,far=False,wide=False):
    """Return counts for exact strata, wing score and all additive columns."""
    i=2 if wide else 1
    s=slice(i,4)
    j=6 if far else 2
    n=t[:,s,0].sum(axis=1)
    k=t[:,s,j]
    wing=t[:,s,j+1].sum(axis=1)
    strata=np.column_stack([a.block,n,k]).astype(np.int64)
    if np.any(wing>k.sum(axis=1)) or np.any(k.sum(axis=1)>n):
        raise ValueError('invalid nested counts')
    z=a.z.values
    z=z-z.mean()
    x={'redshift':z,'squared':z**2,'weight':a.weight.values}
    if a.kind.max()>0:
        for code in sorted(a.tile.unique())[1:]:
            x[f'tile{code}']=(a.tile.values==code).astype(float)
        x['assignment']=(a.kind.values>=20).astype(float)
    for h in range(i,4):
        if h!=3:
            x[f'projected{h}']=t[:,h,0]
        x[f'angular{h}']=t[:,h,j+3]
    x['total_weight']=t[:,s,1].sum(axis=1)
    x['close_weight']=t[:,s,j+2].sum(axis=1)
    for name,part in [('inner',slice(0,i)),('middle',slice(4,5)),('outer',slice(5,6))]:
        x[f'n_{name}']=t[:,part,0].sum(axis=1)
        x[f'k_{name}']=t[:,part,j].sum(axis=1)
    return strata,wing,x


def key(tag):
    source=tracer(tag)
    src=Path(__file__)
    return signature(src,src.with_suffix('.cpp'),Path(vd.__file__),Path(va.__file__),
                     Path(c.__file__),vd.path(source),va.path(source),
                     *(vd.raw(source+'_'+cap) for cap in ['ngc','sgc']),tag)
