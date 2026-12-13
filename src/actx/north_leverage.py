"""Z16d. Post hoc joint omissions, depth weights and PHOTSYS decomposition."""
from dataclasses import replace
from pathlib import Path
import numpy as np
import pandas as pd
from . import local_pair_stats as s,regional_sign as rs
from .compact import write_csv,signature

l,u,f,p,r,cm=s.l,s.u,s.f,s.p,s.r,s.cm
g=f.g
THREE=[20030,20031,20032]
KEYS=['sign','pred_sign','res_sign']


def indices(a,ref,o):
    x=a[['block','ra','dec','id']].copy()
    x['multi']=a.tile%10>=3
    x['deep']=a.tile%10>=4
    x['photo']=a.tile>=10
    t=x.groupby('block').agg(n=('id','size'),west=('ra','min'),east=('ra','max'),
        lower=('dec','min'),upper=('dec','max'),multi=('multi','mean'),
        deep=('deep','mean'),photo=('photo','mean'))
    np.testing.assert_array_equal(t.index,o.sky.block)
    t['random']=ref['depth'][:,:,1].sum(axis=1)
    t['ratio']=t.n/t.random
    t['quartets']=o.sky.count
    t['near']=o.total[:,0,0]
    t['far']=o.total[:,1,0]
    t['rank_n']=t.near.rank(method='first',ascending=False)
    t['trio']=t.index.isin(THREE)
    if not np.array_equal(t.trio,t.rank_n<=3):
        raise ValueError('different top three')
    lim=t.near.quantile(.9)
    t['capped']=lim/np.maximum(lim,t.near)
    t['density']=(t.ratio.median()/t.ratio).pow(4).clip(1./16.,16.)
    return t


def variants(t):
    yield 'all',np.ones(len(t))
    yield 'outside_three',(~t.trio).to_numpy(float)
    yield 'outside_strip',np.asarray(t.index//1000!=20,float)
    yield 'outside_deep',np.asarray(t.multi<.5,float)
    yield 'deep_only',np.asarray(t.multi>=.5,float)
    yield 'cap90',t.capped.to_numpy(float)
    yield 'density',t.density.to_numpy(float)


def photo(data,o,t):
    a,x=data[:2]
    zone=a.tile.values>=10
    g1=a.groupby('block').indices
    z=np.zeros((len(t),2,3,4))
    for i,k in enumerate(t.index):
        members=g1[k]
        for h,which in enumerate([True,False]):
            ix=members[zone[members]==which]
            if len(ix)<4:
                continue
            r0=g.Edges.make(x[ix]).accumulate(marks=o.marks.select(ix))
            z[i,:,h,:]=r0['total'][:,[0,1,6,7]]
    z[:,:,2]=o.total[:,:,[0,1,6,7]]-z[:,:,:2].sum(axis=2)
    if (z[:,:,:,0]<-1.e-8).any():
        raise ValueError('exposure')
    out=[]
    for label,test in [('all',np.ones(len(t),bool)),('three',t.trio),('outside',~t.trio)]:
        y=z[test].sum(axis=0)
        for j,band in enumerate(p.BANDS):
            for name,(w,h,we,he) in zip(['N','S','mixed'],y[j]):
                out.append(dict(subset=label,band=band,photometry=name,W=w,U=h,exact_W=we,exact_U=he,
                      exposure=w/y[j,:,0].sum(),score=h/w if w else np.nan,
                      contribution=h/y[j,:,0].sum()))
    return out


def reduced(data,o,ref,part,weights):
    use=weights>0.
    a,x,v,y,_=data
    sel=a.block.isin(o.sky.block[use]).values
    if use.sum()<6:
        raise ValueError('too few cells')
    if np.all(weights==1.):
        return o,ref,part
    z=f.prepare(x[sel],v[sel],y[sel,2],a.block.values[sel],p.d.q.C*np.log1p(.75),
                weights=weights[use])
    info=[f.Angular(v.block[use],v.pairs[use],v.angular[use],v.count[use]) for v in ref]
    geo=replace(part,distance=part.distance[sel],half=part.half[use],centers=part.centers[use])
    np.testing.assert_array_equal(o.total[use,:,0],z.total[:,:,0])
    np.testing.assert_array_equal(o.sky.block[use],z.sky.block)
    return z,info,geo


def calculate(a,t,b,label):
    if label=='all':
        z=s.local_cache(a,t,b,'high','north')
        return z['pred'][:,0],z['gradient'][0]
    def build():
        d,h,v=l.contract(a,t,b)
        if not np.all(v[:,0]):
            raise ValueError('unsupported cell')
        return dict(pred=d[:,0],gradient=f.total(a.weights,h[:,0]))
    version=signature(Path(__file__),r.version(),*[Path(m.__file__) for m in [f.m,f,p,l,u]],
            a.marks.val,a.marks.ix,a.weights,a.hist,b.distance,b.half,t[0].angular)
    z=r.cached(r.BASE/f'leverage_{label}.npz',version,build)
    return z['pred'],z['gradient']


def evaluate(o,band,pr,deriv):
    w=o.weights
    # The fitted marginal derivative is the weighted sum across participating cells.
    per=np.broadcast_to(deriv/w.sum(),(len(w),*deriv.shape))
    a=u.estimate(o,band,pr,per).subset(KEYS)
    a.score*=w[:,None]
    np.testing.assert_allclose(a.score.sum(axis=0),0.,atol=1.e-10)
    expo=w*o.total[:,band,0]
    frac=expo/expo.sum()
    return a,frac


def run():
    data=p.load('high','north')
    o=p.observed(data)
    refs=l.reference(o,data[-1])
    part=l.divide(data,o,'north')['main']
    coverage=indices(data[0],data[-1],o)
    appearance=photo(data,o,coverage)
    rows=[]
    detail=[]
    for key,w in variants(coverage):
        z,t,b=reduced(data,o,refs,part,w)
        pred,grad=calculate(z,t,b,key)
        for j,name in enumerate(p.BANDS):
            a,wt=evaluate(z,j,pred[:,j],grad[j])
            e=a.subset(['res_sign'])
            q=rs.stats(e.value[0],e.score[:,0],wt)
            checks=dict(sample=key,band=name,raw_population=z.hist[:,0].sum(),
                 W=z.total[:,j,0].sum(),weight_min=z.weights.min(),weight_max=z.weights.max(),
                 max_fraction=wt.max(),pred_sign=a.value[1],sign=a.value[0],
                 delete_min=e.deleted.min(),delete_max=e.deleted.max(),**q)
            if key=='all':
                test=pd.read_csv(rs.OUT/'regional_sign.csv')
                check=test[(test.tag=='high')&(test.place=='north')&(test.band==name)&
                        (test.width==6.)&(test.quantity=='res_sign')].iloc[0]
                for k in ['estimate','se','t','sign_low','sign_high']:
                    np.testing.assert_allclose(q[k],check[k],atol=2.e-10)
            rows.append(checks)
            for i,region in enumerate(a.block):
                detail.append(dict(sample=key,band=name,block=region,weight=z.weights[i],
                         exposure=wt[i],score=e.score[i,0],fixed_drop=e.deleted[i,0]))
            if j==0:
                print(key,len(a.block),q['estimate'],q['se'],q['sign_p'],flush=True)
    for name,vals in [('depth',coverage.reset_index()),('photometry',appearance),
                      ('cuts',rows),('regions',detail)]:
        write_csv(rs.OUT/f'north_leverage_{name}.csv',pd.DataFrame(vals))


if __name__=='__main__':
    run()
