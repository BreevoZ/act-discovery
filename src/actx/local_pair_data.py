"""Z16b. Model survey geometry of disjoint halves and preserve the common marginal."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass,replace
from time import monotonic
import numpy as np
from . import local_pair as u,pair_projection as p

r,f,g=p.r,p.f,p.g
LAYERS=['survey','unit','pooled','angles']
PARTS={'main':('ra',4.),'latitude':('dec',4.),'wide':('ra',10.)}


def masked(place,blocks):
    v=r.randoms()
    if place=='act':
        mask=r.checked_mask(v)
    elif place=='north':
        mask=v.dec>25.
    else:
        raise ValueError('area')
    v=v[mask&v.block.isin(blocks)].reset_index(drop=True)
    return v,r.d.q.points(v.ra.values,v.dec.values),v.groupby('block').indices


@dataclass
class Split:
    label:str
    distance:np.ndarray
    half:np.ndarray
    centers:np.ndarray
    gap:float


def divide(data,o,place='act'):
    a,x,_,_,ref=data
    n=g.DEFAULT
    v,y,rg=masked(place,o.sky.block)
    z=r.classes(a)
    out={k:Split(k,np.full(len(x),np.nan),np.zeros((len(o.hist),len(LAYERS),2,n)),
           np.zeros((len(o.hist),2,2)),gap) for k,(_,gap) in PARTS.items()}
    np.testing.assert_array_equal(o.sky.block,ref['block'])
    ag=a.groupby('block').indices
    for row,b in enumerate(o.sky.block):
        i=ag[b]
        j=rg[b]
        w=r.depth_weights(z[i],v.level.values[j])[0][:,0]
        R=g.Edges.make(y[j],n)
        D=g.Edges.make(x[i],n)
        for label,(axis,gap) in PARTS.items():
            d,e=u.median_distance(x[i],y[j],w,axis)
            def counts(q,weight,dist):
                return u.bins(q.left,q.right,q.group,weight,dist,gap,n)
            rt=counts(R,w,e)
            plain=counts(R,np.ones(len(e)),e)
            observed=counts(D,np.ones(len(d)),d)
            if np.any(rt.sum(axis=1)<=0.):
                raise ValueError('random half empty')
            t=out[label]
            t.distance[i]=d
            t.half[row]=[rt,plain,u.pooled(rt),observed]
            t.centers[row]=[[np.sum(h<-gap),np.sum(h>gap)] for h in (d,e)]
    for k,s in out.items():
        if not np.isfinite(s.distance).all():
            raise ValueError('split')
        print(k,'regions omitted per reference',np.sum(s.half.min(axis=(2,3))==0.,axis=0),flush=True)
    return out


def restrict(o,x,valid):
    """Drop unsupported contributions in both estimators. Keep full-sample q and dq."""
    if valid.all():
        return o
    if valid.shape!=(len(o.sky.block),) or valid.dtype!=bool or valid.sum()<6:
        raise ValueError('invalid region subset')
    keep=valid[o.region]
    grad=o.grad.copy()
    # Infer member order from the blocks passed separately with the coordinates.
    pos,blocks=x
    for k in np.where(~valid)[0]:
        ix=np.where(blocks==o.sky.block[k])[0]
        s=g.Edges.make(pos[ix]).accumulate(marks=o.marks.select(ix))
        np.testing.assert_allclose(o.total[k],s['total'],atol=1.e-10)
        grad-=s['grad']
    def mask(a):
        return np.einsum('i,i...->i...',valid,a)
    geom=f.Angular(o.sky.block,mask(o.sky.pairs),mask(o.sky.angular),mask(o.sky.count))
    return replace(o,sky=geom,region=o.region[keep],angle=o.angle[keep],
                   left=o.left[keep],right=o.right[keep],grad=grad,total=mask(o.total))


def reference(o,ref):
    t=p.angular(o,ref)
    return [t[k if k!='pooled' else 'survey'].coarsen(g.DEFAULT) for k in LAYERS]


def contract(o,refs,part,workers=3):
    if not 1<=workers<=4:
        raise ValueError('workers')
    start=monotonic()
    n=len(o.sky.block)
    c=o.cloud(g.DEFAULT)
    if (np.diff(c.region)<0).any():
        raise ValueError('unsorted cell')
    q=f.m.joint_law(o.hist,o.weights)[0]
    windows=o.marks.windows
    low=part.distance<-part.gap
    high=part.distance>part.gap
    h0=low[o.left]&low[o.right]
    h1=high[o.left]&high[o.right]
    limits=np.r_[0,np.bincount(c.region,minlength=n).cumsum()]
    supported=part.half.min(axis=(2,3))>0.
    def work(j):
        sl=slice(limits[j],limits[j+1])
        one=f.m.Pairs(*(t[sl] for t in [c.region,c.angle,c.first,c.second,c.y,c.z]),
                      c.nreg,c.nang,c.nvel)
        X,Y=[u.half_pairs(one,index[sl]) for index in [h0,h1]]
        np.testing.assert_array_equal(part.half[j,-1],np.stack(
              [np.bincount(p.angle,minlength=c.nang) for p in (X,Y)]))
        T=np.stack([t.angular[j] for t in refs])
        den=part.half[j].copy()
        den[~supported[j]]=1.
        T[~supported[j]]=0.
        return u.weighted(X,Y,q,windows,u.normalization(T,den))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        results=list(pool.map(work,range(n)))
    pred,grad=[np.stack(t) for t in zip(*results)]
    if not (np.isfinite(pred).all() and np.isfinite(grad).all()):
        raise ValueError('nonfinite local model')
    print('local',part.label,'seconds',round(monotonic()-start,2),flush=True)
    return pred,grad,supported
