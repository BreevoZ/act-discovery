"""W3b. Local spectroscopic composition at equal-area directions, crossed between splits."""
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
import pandas as pd
from scipy.sparse import csr_array
from scipy.spatial import cKDTree
import ducc0
from .conditional_counts import optical,ARCMIN,xyz,atomic
from .tracer_pair import domain,cells,anchors,load,CUTS,SETS,FOLDER,reweight
from .tracer_compare import select

RINGS=dict(field=(8.,30.),outer=(3.,8.),far=(30.,60.))
MOMENTS=['rr','re','ee','naive_rr','naive_re','naive_ee']
SPLITS=16
SEED=3904518


def points(nside,regions):
    hp=ducc0.healpix.Healpix_Base(nside,'RING')
    z=hp.pix2ang(np.arange(12*nside**2),nthreads=4)
    f=pd.DataFrame(dict(ra=np.rad2deg(z[:,1]),dec=90.-np.rad2deg(z[:,0])))
    f['region']=cells(f)
    return f[f.region.isin(regions)].reset_index(drop=True)


def bands(z,z0,cuts=CUTS):
    """Rows are galaxies. The last two axes index common anchors and A/R."""
    u=z0[:,None]
    dt=cuts*(1.+u)
    side=((z[:,None,None]>=(u+dt)[None,:,:])|(z[:,None,None]<=(u-dt)[None,:,:]))
    return np.stack((side[...,0]&~side[...,1],side[...,2]),axis=-1)


def neighbors(ra,dec,sky,limit):
    """Spherical chord separations. Inputs for one region only."""
    a=cKDTree(xyz(ra,dec))
    g=cKDTree(xyz(sky.ra.values,sky.dec.values))
    pairs=a.sparse_distance_matrix(g,2.*np.sin(limit*.5*ARCMIN),output_type='ndarray')
    return pairs,(len(ra),len(sky))


def window(neigh,limits):
    pairs,shape=neigh
    low,hi=2.*np.sin(np.array(limits)*.5*ARCMIN)
    ok=(pairs['v']>=low)&(pairs['v']<hi)
    return csr_array((np.ones(ok.sum()),(pairs['i'][ok],pairs['j'][ok])),shape=shape)


def split_weights(z,w,z0,rng,reps=SPLITS,shuffle=False):
    # First column is the sum over both halves. Each remaining column selects half 1.
    mark=bands(z,z0)*w[:,None,None]
    if shuffle:
        mark=mark[rng.permutation(len(w))]
    keep=rng.integers(0,2,size=(len(w),reps),dtype=np.int8).astype(bool)
    first=np.column_stack((np.ones(len(w),bool),keep))
    return mark[:,:,:,None]*first[:,None,None,:]


def halves(W,mark):
    n,k,l,r=mark.shape
    h=(W@mark.reshape(n,-1)).reshape(W.shape[0],k,l,r)
    # The full sum minus the first half uses the same summation order when half 2 is empty.
    second=h[...,:1]-h[...,1:]
    if second.min(initial=0.)< -1.e-10:
        raise ValueError('Negative count in split')
    return np.stack((h[...,1:],np.maximum(second,0.)),axis=-1)


def moments(x,y,bound=0.):
    """x,y [positions, anchors, A/R, split, half]. Use the same support in every product."""
    u=x.sum(axis=2)
    v=y.sum(axis=2)
    ok=(np.minimum(u,v)>bound).all(axis=-1)
    n=ok.sum(axis=0)
    scale=1./np.maximum(n,1)
    def centered(a,t):
        f=np.divide(a,t,out=np.zeros_like(a,dtype=float),where=ok[...,None])
        return f-ok[...,None]*(f.sum(axis=0)*scale[...,None])
    r=centered(x[:,:,0],u)
    e=centered(y[:,:,0],v)
    r0=centered(x[:,:,0].sum(axis=-1,keepdims=True),u.sum(axis=-1,keepdims=True))[...,0]
    e0=centered(y[:,:,0].sum(axis=-1,keepdims=True),v.sum(axis=-1,keepdims=True))[...,0]
    products=[r[...,0]*r[...,1],.5*(r[...,0]*e[...,1]+r[...,1]*e[...,0]),e[...,0]*e[...,1],
              r0*r0,r0*e0,e0*e0]
    return np.stack([n]+[term.sum(axis=0)*scale for term in products],axis=-1)


def sky_cell(block,h,gals,z0,settings,seed=SEED,reps=SPLITS):
    bounds={v[0] for v in settings.values()}
    high=max(RINGS[r][1] for r in bounds)
    ns=[neighbors(h.ra.values,h.dec.values,g,high) for g in gals]
    out={}
    for color,scramble in sorted({(v[1],v[2]) for v in settings.values()}):
        w=[split_weights(g.z.values,g[color].values,z0,np.random.default_rng([seed,block,j]),
                         reps,scramble) for j,g in enumerate(gals)]
        for ring in sorted(bounds):
            cases=[(k,v[3]) for k,v in settings.items() if v[:3]==(ring,color,scramble)]
            if not cases:
                continue
            x,y=[halves(window(q,RINGS[ring]),m) for q,m in zip(ns,w)]
            for label,bound in cases:
                out[label]=moments(x,y,bound)
            del x,y
    return np.stack([out[k] for k in settings])


def file(tag,nside):
    return FOLDER/f'sky_{tag}_{nside}.npz'


def setup(a,tag):
    q,c,grid,z0=domain(a,tag)
    names,w,_=reweight(c,grid,z0,tag=tag,sensitivity=True)
    for d,v in zip(c,w):
        d['unique']=v[:,names.index('unique')]
        d['raw']=v[:,names.index('raw')]
    regions=np.unique(q.region.values)
    return c,regions,z0


def support(a,tag,regions,z0,ring,color):
    v,*_=select(*load(a,tag,weight=color),ring=ring)
    i=np.searchsorted(regions,v.region.values)
    j=np.searchsorted(z0,anchors(v.z.values))
    n=np.zeros((len(regions),len(z0)),int)
    np.add.at(n,(i,j),1)
    return n


def settings(nside):
    cases=dict(field=('field','unique',False,0.))
    if nside==256:
        cases.update(populated=('field','unique',False,3.),dense=('field','unique',False,8.),
                     outer=('outer','unique',False,0.),far=('far','unique',False,0.),
                     permuted=('field','unique',True,0.),raw=('field','raw',False,0.))
    return cases


def compute(a,tag,workers=4):
    start=monotonic()
    c,regions,z0=setup(a,tag)
    catalogs=[t.groupby('region').indices for t in c]
    cached={}
    for nside in (256,128):
        cases=settings(nside)
        h=points(nside,regions)
        idx=h.groupby('region').indices
        def one(block):
            g=[t.iloc[v[block]] for t,v in zip(c,catalogs)]
            return sky_cell(block,h.iloc[idx[block]],g,z0,cases)
        result=[]
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for i,x in enumerate(pool.map(one,regions)):
                result.append(x)
                if (i+1)%40==0:
                    print(tag,nside,i+1,round(monotonic()-start,1),flush=True)
        for ring,color,_,_ in cases.values():
            if (ring,color) not in cached:
                cached[ring,color]=support(a,tag,regions,z0,ring,color)
        weight=np.stack([cached[v[:2]] for v in cases.values()])
        values=np.stack(result,axis=1)
        if not np.isfinite(values).all():
            raise ValueError('Nonfinite sky moment')
        atomic(file(tag,nside),regions=regions,z0=z0,fields=MOMENTS,labels=list(cases),
               directions=np.array([len(idx[k]) for k in regions]),n=weight,values=values)
        print(tag,nside,len(h),values.shape,round(monotonic()-start,2),flush=True)


if __name__=='__main__':
    a=optical()
    for tag in SETS:
        compute(a,tag)
