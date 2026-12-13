"""Z16e. Transfer the northern NTILE rule and the two exposure weights to ACT."""
from dataclasses import replace
from pathlib import Path
import numpy as np
import pandas as pd
from . import local_pair_stats as s
from .compact import signature

l,u,f,p,r,cm=s.l,s.u,s.f,s.p,s.r,s.cm
TAGS=('high','low')
VARIANTS=('all','deep','other','cap90','density')


def coverage(data,o):
    a,_,_,_,ref=data
    t=a[['block','id','z']].copy()
    t['multi']=a.tile%10>=3
    t=t.groupby('block').agg(count=('id','size'),z_mean=('z','mean'),multi=('multi','mean'))
    np.testing.assert_array_equal(t.index,o.sky.block)
    np.testing.assert_array_equal(t.index,ref['block'])
    np.testing.assert_array_equal(t['count'],o.hist[:,0].sum(axis=1))
    t['random']=ref['depth'][:,:,1].sum(axis=1)
    t['ratio']=t['count']/t.random
    t['quartets']=o.sky.count
    for j,band in enumerate(p.BANDS):
        t[band]=o.total[:,j,0]
    return t


def weights(t):
    x=t.near.to_numpy()
    ratio=t.ratio.to_numpy()
    if not (np.isfinite(x+ratio+t.multi).all() and (ratio>0).all() and (x>=0).all()
            and t.multi.between(0.,1.).all() and np.quantile(x,.9)>0):
        raise ValueError('invalid exposure')
    cap=np.quantile(x,.9)
    deep=t.multi.to_numpy()>=.5
    return dict(all=np.ones(len(t)),deep=deep.astype(float),other=(~deep).astype(float),
          cap90=cap/np.maximum(x,cap),density=np.clip((np.median(ratio)/ratio)**4,1/16,16.))


def reduce(data,o,refs,part,w,tag):
    ok=w>0.
    if ok.sum()<6 or (w<0.).any() or not np.isfinite(w).all():
        raise ValueError('invalid support')
    if np.all(w==1.):
        return o,refs,part
    a,x,v,y,_=data
    sel=a.block.isin(o.sky.block[ok]).values
    origin=p.d.q.C*np.log1p(p.d.LIMITS[tag][0])
    z=f.prepare(x[sel],v[sel],y[sel,2],a.block.values[sel],origin,weights=w[ok])
    info=[f.Angular(t.block[ok],t.pairs[ok],t.angular[ok],t.count[ok]) for t in refs]
    geo=replace(part,distance=part.distance[sel],half=part.half[ok],centers=part.centers[ok])
    np.testing.assert_array_equal(o.total[ok,:,0],z.total[:,:,0])
    np.testing.assert_array_equal(o.sky.block[ok],z.sky.block)
    return z,info,geo


def cache(o,refs,part,tag,label):
    if label not in VARIANTS or tag not in TAGS or part.label!='main' or l.LAYERS[0]!='survey':
        raise ValueError('unexpected design')
    if label=='all':
        check=s.local_cache(o,refs,part,tag,'act')
        if not check['valid'][:,0].all():
            raise ValueError('missing coverage')
        return check['pred'][:,0],check['gradient'][0]
    key=signature(Path(__file__),r.version(),*[Path(m.__file__) for m in [l,u,f,f.m,p]],
                  tag,label,part.distance,part.half,part.gap,o.sky.block,o.marks.val,
                  o.marks.ix,o.weights,o.hist,refs[0].angular,o.left,o.right,o.angle)
    def build():
        pred,grad,ok=l.contract(o,refs,part)
        if not np.all(ok[:,0]):
            raise ValueError('unsupported survey reference')
        return dict(pred=pred[:,0],gradient=f.total(o.weights,grad[:,0]))
    a=r.cached(r.BASE/f'depth_{tag}_{label}.npz',key,build)
    return a['pred'],a['gradient']


def evaluate(o,band,pred,gradient):
    # estimate() accepts individual derivatives and forms their weighted sum.
    # Only the aggregate is needed, so distribute it uniformly per unit weight.
    w=o.weights
    q=np.broadcast_to(gradient/w.sum(),(len(w),*gradient.shape))
    result=u.estimate(o,band,pred,q)
    result.score*=w[:,None]
    np.testing.assert_allclose(result.score.sum(axis=0),0.,atol=1.e-10)
    return result


def measures(tag):
    data=p.load(tag,'act')
    o=p.observed(data,tag=tag)
    refs=l.reference(o,data[-1])
    split=l.divide(data,o,'act')['main']
    t=coverage(data,o)
    variants=weights(t)
    if (variants['deep'].sum(),variants['other'].sum())!=(61,155):
        raise ValueError('changed depth definition or sample')
    fits={}
    for label,w in variants.items():
        z,info,geo=reduce(data,o,refs,split,w,tag)
        pred,grad=cache(z,info,geo,tag,label)
        for j,name in enumerate(p.BANDS):
            fits[label,name]=evaluate(z,j,pred[:,j],grad[j])
        fits[label,'near_minus_far']=p.difference(fits[label,'near'],fits[label,'far'],f.CORE)
        print('complete',tag,label,'cells',len(z.weights),flush=True)
    return t,variants,fits
