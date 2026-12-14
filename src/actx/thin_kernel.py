"""Z35. Endpoint identities in the exact native masked-aperture statistic."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path
import numpy as np
from . import member_shells as sh,member_operator as op
from .compact import signature
from .geometry import ARCMIN

a,cell,al=op.a,op.cell,op.al
F64=a.p.grid.F64
EDGE=np.sin(.5*sh.RADII*ARCMIN)**2
BASIS=np.ascontiguousarray(.5*al.Q)
U8=np.ctypeslib.ndpointer(dtype=np.uint8,ndim=2,flags='C_CONTIGUOUS')
CASES=op.CASES+('deep',)


def stamp():
    return signature(Path(__file__),Path(__file__).with_suffix('.cpp'),sh.stamp(),Path(op.__file__),
                BASIS,EDGE,CASES,Path(cell.__file__),Path(a.__file__))


@lru_cache(maxsize=1)
def native():
    np.testing.assert_array_equal(al.RADII,[8.,12.,16.])
    if BASIS.shape!=(3,2) or sh.SHAPE!=(4,2,11) or EDGE.shape!=(11,):
        raise ArithmeticError('basis or geometry')
    lib=a.p.grid.compile_local('thin_kernel')
    lib.thin_pairs.argtypes=[ct.c_int]*6+[ct.c_double]*2+[F64]*7+[U8]+[F64]*3
    lib.thin_sources.argtypes=[ct.c_int]*4+[ct.c_double]*2+[F64]*4
    lib.thin_pairs.restype=lib.thin_sources.restype=ct.c_int
    return lib


def checked(x,shape):
    u=np.ascontiguousarray(x,dtype=float)
    if u.shape!=shape or not np.isfinite(u).all():
        raise ValueError(('shape or finite',u.shape,shape))
    return u


class Catalog(sh.Sources):
    """Local rows contain angular position, profile class, global index, weight, chi, direction."""
    def __init__(self,h,tab):
        super().__init__(h,tab)
        self.rows[:,3]=np.arange(len(tab))
        self.chi=tab.chi.values
        self.ids=tab.id.values
        if (np.diff(self.ids)<=0.).any() or not np.isfinite(self.chi).all():
            raise ValueError('optical identifiers')

    def patch_rows(self,patch):
        layer=self.select(patch)
        u=layer.rows
        j=u[:,3].astype(int)
        v=np.column_stack([u,self.chi[j],self.vector[j]])
        return np.ascontiguousarray(v[np.argsort(v[:,5],kind='stable')])

    def index(self,rows,t):
        out=np.full(len(t),-1)
        take=t.list_id.values==0
        target=t.id.values[take]
        k=self.ids[rows[:,3].astype(int)]
        order=np.argsort(k)
        idx=order[np.searchsorted(k,target,sorter=order)]
        np.testing.assert_array_equal(k[idx],target)
        out[take]=idx
        return out


def sky_sum(patch,rows,planes):
    """Input planes are already weighted and valid. Output is source by ring by plane."""
    ny,nx=patch.flag.shape
    nf=planes.shape[-1]
    n=len(rows)
    if not 1<=nf<=32 or ny*nx*nf>68000000 or n>80000:
        raise ValueError('sky sum dimensions')
    out=np.zeros((n,len(EDGE),nf))
    status=native().thin_sources(n,ny,nx,nf,cell.STEP,patch.dec0,
        checked(rows,(n,9)),EDGE,checked(planes,(ny,nx,nf)),out)
    if status or not np.isfinite(out).all():
        raise ArithmeticError(('source sums',status))
    return out


def profile(band,elig):
    """Two projected aperture directions with original and cluster-excluded normalizations."""
    sel=(elig<0).any(axis=1)
    n=len(band)
    q=np.broadcast_to(al.Q.T,(n,2,3))
    coef=np.zeros((n,2,16,2))
    coef[:,0]=a.disk_coeff(q,band[...,1])
    if sel.any():
        coef[sel,1]=a.disk_coeff(q[sel],a.p.k.outside(band[sel])[...,1])
    return coef


def contract(patch,rows,anchors,elig,coef):
    """Two optical roles. Catalog and sky projections before survey normalization."""
    n,m=len(anchors),len(rows)
    ny,nx=patch.flag.shape
    cases=elig.shape[1]
    if not (0<n<=120000 and 0<=m<=80000 and 1<=cases<=8 and
            1<=nx<=2048 and 1<=ny<=2048 and np.isin(patch.flag,[0,1,2]).all()):
        raise ValueError('pair dimensions')
    ids=np.zeros((m,cases,2,2))
    response=np.zeros((cases,2,*sh.SHAPE))
    audit=np.zeros((n,6))
    v=checked(anchors,(n,11))
    cases0=checked(elig,(n,cases))
    error=native().thin_pairs(n,m,ny,nx,cases,2 if cases0.min()<0. else 1,
          cell.STEP,patch.dec0,checked(rows,(m,9)),EDGE,v,
          checked(cell.boundaries(v[:,5]),(n,16)),checked(coef,(n,2,16,2)),cases0,
          BASIS,np.ascontiguousarray(patch.flag,np.uint8),ids,response,audit)
    if error or any(not np.isfinite(z).all() for z in (ids,response,audit)):
        raise ArithmeticError(('endpoint integrals',error))
    np.testing.assert_array_equal(audit[:,5],(elig!=0.).any(axis=1))
    return ids,response,audit


def inputs(data,k,cat,rows,tab,patch):
    """Reconstruct all original eligibility gates before changing any inclusion."""
    current=np.arange(len(tab))
    band=cell.rings(patch.measure())
    ok=a.p.s.fraction(band)>=.8
    band=band[ok]
    t=tab.iloc[current[ok]]
    take,_=op.sample(t,band,data.ref,k)
    selected=take.any(axis=1)
    t=t.iloc[np.flatnonzero(selected)]
    band=band[selected]
    pos=patch.pos[current[ok][selected]]
    take=take[selected]
    elig=take.astype(float)
    for j,case in enumerate(data.ref.cases):
        if case=='mask5':
            elig[:,j]*=-1.
    labels=t.list_id.values
    count=np.stack([take[labels==j].sum(axis=0) for j in range(3)],axis=1)
    real=labels==0
    h=np.zeros((len(t),2))
    ref=t.iloc[np.flatnonzero(real)]
    if len(ref):
        opt=data.index.measure(ref.ra.values,ref.dec.values,ref.chi.values)
        h[real]=(a.signed(opt,ref.list_id.values,data.ref.window)@BASIS)*ref.q.values[:,None]
    direction=a.p.grid.points(t.ra.values,t.dec.values) if len(t) else np.empty((0,3))
    anchors=np.column_stack([pos,direction,t.chi.values,t.q.values,labels,cat.index(rows,t),h])
    return t,anchors,elig,band,count

def separation(x,y):
    return np.arctan2(np.linalg.norm(np.cross(x,y),axis=-1),np.sum(x*y,axis=-1))


def directions(patch,xy):
    x,y=xy.T
    lon=x*(-cell.STEP)
    lat=patch.dec0+y*cell.STEP
    return np.column_stack([np.cos(lon)*np.cos(lat),np.sin(lon)*np.cos(lat),np.sin(lat)])


def patch_vectors(patch):
    y,x=np.indices(patch.flag.shape)
    return directions(patch,np.column_stack([x.ravel(),y.ravel()]))


def explicit_aperture(patch,source,planes):
    u=patch_vectors(patch)
    v=directions(patch,source[:,:2])
    out=np.zeros((len(v),len(sh.RADII),planes.shape[-1]))
    for j,row in enumerate(v):
        dist=separation(row,u)
        bins=np.searchsorted(sh.RADII*ARCMIN,dist,side='right')
        use=bins<len(sh.RADII)
        np.add.at(out[j],bins[use],planes.reshape(len(u),-1)[use])
    return out


def direct(patch,source,anchors,elig,coef):
    """Slow independent calculation using angular distances for every pixel and pair."""
    u=patch_vectors(patch)
    ny,nx=patch.flag.shape
    flag=patch.flag.ravel()
    v=directions(patch,source[:,:2])
    targets=directions(patch,anchors[:,:2])
    cos=np.repeat(np.cos(patch.dec0+cell.STEP*np.arange(ny)),nx)
    label=np.zeros((len(source),elig.shape[1],2,2))
    raw=np.zeros((elig.shape[1],2,*sh.SHAPE))
    count=np.zeros((len(anchors),6))
    for pos,(a0,t) in enumerate(zip(anchors,targets)):
        sel=elig[pos]
        if not sel.any():
            continue
        count[pos,5]=1.
        theta=separation(u,t)
        radii=2.*np.arcsin(np.sqrt(cell.boundaries(a0[5:6])[0]))
        weights=(theta[:,None]<radii).astype(float)
        maps=np.stack([(weights@coef[pos,k])*cos[:,None] for k in range(2)])
        maps[0,flag==0]=0.
        maps[1,flag!=1]=0.
        real=int(a0[8])
        def contribute(j,d,role):
            b=source[j]
            edges=np.searchsorted(sh.RADII*ARCMIN,separation(u,v[j]),side='right')
            keep=edges<len(sh.RADII)
            for case,active in enumerate(sel):
                if active==0.:
                    continue
                label[j,case,role]+=d
                value=maps[int(active<0),keep]@d
                vector=np.bincount(edges[keep],value,minlength=len(sh.RADII))
                raw[case,role,int(b[2])]+=np.array([1.,b[4]])[:,None]*vector
        if real>=0:
            contribute(real,a0[9:],0)
        sep=separation(v,t)
        r=2.*np.sin(.5*sep)*a0[5]
        hole=2.*np.sin(1.5*ARCMIN)*a0[5]
        dist=abs(source[:,5]-a0[5])
        good=(r>=hole)&(r<al.RADII[-1])&((dist<24.)|((dist>=84.)&(dist<108.)))
        for j in np.flatnonzero(good):
            k=0 if dist[j]<24. else 1
            count[pos,k]+=1.
            w=(r[j]**2-hole**2)/(al.RADII**2-hole**2)
            s=(1.-2*k)*source[j,4]*12./np.sqrt(al.RADII**2-hole**2)
            q=s*np.sqrt(5.)*(6.*w*w-6.*w+1.)*(w<1.)
            count[pos,2:5]+=q
            d=a0[6]*a.m.CROSS[int(a0[7]),0]*(q@BASIS)
            contribute(j,d,1)
    return label,raw,count
