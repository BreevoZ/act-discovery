"""Ratios of disjoint sign sums, paired changes and Fieller uncertainty sets."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import disjoint_data as d,cmass_moments as cm,quartet_stats as qs
from .companion import diff
from .compact import write_csv
from .inference import holm
from .ratios import fieller

FIELDS=d.FIELDS[1:]
SEED=934515
KEYS=['S','change_y','change_act','change_temperature','signed_y','y']


def estimate(block,t,names,func):
    total=t.sum(axis=0)
    v=func(total)
    h=func(total+1j*1.e-20*t).imag/1.e-20
    a=func(total-t)
    np.testing.assert_allclose(h.sum(axis=0),0.,atol=1.e-9)
    if not np.isfinite(h+a).all() or len(v)!=len(names) or len(v)!=len(set(names)):
        raise ValueError('unidentified parameter')
    active=np.ones(len(block),bool)
    return cm.Estimate(block,active,active,names,v,h,a)


def parameters(x):
    m=len(d.FIELDS)
    y,z=x[...,:m],x[...,m:]
    p,q=y[...,:1],z[...,:1]
    a,b=y[...,1:],z[...,1:]
    s=p+q
    delta=a/p-b/q
    return np.concatenate([(p-q)/s,(a+b)/s,delta,(a-b)/s,a/p,b/q,
                          delta[...,1:3]-delta[...,:1]],axis=-1)


def signed(block,t):
    take=t[:,:,0].sum(axis=1)>0
    d0=t[take].reshape(take.sum(),-1)
    names=['S']+[prefix+k for prefix in ['', 'change_','signed_','positive_','negative_']
                    for k in FIELDS]+['cib_change','triple_change']
    if (t[:,:,0].sum(axis=0)<=t[:,:,0].max(axis=0)).any() or len(d0)<6:
        raise ValueError('sign support')
    return estimate(block[take],d0,names,parameters)


def rates(block,t,area):
    """Each survey galaxy supplies an exposure, including regions with zero terms."""
    b=np.union1d(block,area[0])
    score=np.zeros((len(b),3))
    score[np.searchsorted(b,block),:2]=t[:,:,0]
    score[np.searchsorted(b,area[0]),2]=area[1]
    def f(x):
        u=x[...,0:1]
        v=x[...,1:2]
        return 1000.*np.concatenate([u-v,u+v],axis=-1)/x[...,2:3]
    return estimate(b,score,['balance','active'],f)


def test_sign(t):
    keep=t[:,:,0].sum(axis=1)>0
    z=t[keep]
    w=z.sum(axis=0)
    terms=[z[:,0,0]-z[:,1,0]]
    for col in ['y','act']:
        j=d.FIELDS.index(col)
        p=w[:,j].sum()/w[:,0].sum()
        x=(z[:,:,j]-p*z[:,:,0])/w[:,0]
        terms.append(x[:,0]-x[:,1])
    return dict(zip(['S','change_y','change_act'],qs.signs(np.column_stack(terms),SEED)))


def ratio(e,key,field='y'):
    w=e.subset(['signed_'+field,'S'])
    cov,n,df=cm.covariance(w)
    x,y=w.value
    typ,lo,hi=fieller(x,y,cov,df+1)
    return dict(**key,quantity=field,numerator=x,denominator=y,ratio=x/y if y else np.nan,
       se_num=np.sqrt(cov[0,0]),se_den=np.sqrt(cov[1,1]),cov=cov[0,1],interval=typ,
       low=lo,high=hi,regions=n)


def family(band,var,name):
    if var=='all':
        if name=='S':
            return 'positive' if band=='near' else 'distant'
        if name=='change_y' and band=='near':
            return 'pressure'
        if name=='change_act' and band=='near':
            return 'cluster'
    return 'diagnostic'


def adjust(rows):
    v=pd.DataFrame(rows)
    for label,n in [('positive',4),('distant',4),('pressure',4),('cluster',4),('contrast',8)]:
        take=v.family==label
        if take.sum()!=n:
            raise ValueError('family size '+label)
        r=v[take]
        p=student.sf(r.t,r.df) if label=='positive' else r.p.to_numpy()
        v.loc[take,'tail']=p
        v.loc[take,'adjusted']=holm(np.where(np.isfinite(p),p,1.))
    return v


def combine(o,tag,entries):
    for variant in d.BOTH:
        for field in ['S','balance','active','change_y','change_act','change_temperature','signed_y']:
            a,b=[entries[band,variant,field in ('balance','active')].subset([field])
                    for band in ['near','far']]
            u=diff(a,b)
            key=dict(tag=tag,band='near_minus_far',variant=variant)
            u.names=[field]
            family='contrast' if variant=='all' and field in ('S','balance') else 'diagnostic'
            o['values'].extend(dict(**r,family=family) for r in cm.describe(u,key))
            if variant=='all':
                o['geography'].extend(cm.describe(u,key,True))


def report(data):
    out={name:[] for name in ['counts','values','regions','geography','ratios']}
    for tag in d.TAGS:
        sample=d.vd.sample(d.tracer(tag))
        low,high=d.LIMITS[tag]
        area=np.unique(sample.loc[(sample.z>low)&(sample.z<high),'block'],return_counts=True)
        cache={}
        for band in d.g.WINDOWS:
            a=data[tag,band]
            if area[1].sum()!=a['population']:
                raise ValueError('exposure')
            b=a['block']
            base=a['total'][:,0,:,0].sum()
            for j,label in enumerate(d.variants(band)):
                t=a['total'][:,j]
                key=dict(tag=tag,band=band,variant=label)
                w=t[:,:,0].sum(axis=0)
                z=t[:,:,0].sum(axis=1)
                meta={k:v.item() for k,v in a.items() if v.ndim==0} if j==0 else {}
                out['counts'].append(dict(**key,**meta,terms=w.sum(),plus=w[0],minus=w[1],
                    regions=(z>0.).sum(),peak=z.max()/z.sum(),total_part=(w[0]-w[1])/base,
                    share=w.sum()/base))
                e=signed(b,t)
                r=rates(b,t,area)
                cache[band,label,False]=e
                cache[band,label,True]=r
                sign=test_sign(t) if j==0 else {}
                for est in (e,r):
                    for row in cm.describe(est,key):
                        k=row['quantity']
                        out['values'].append(dict(**row,family=family(band,label,k),
                                                 sign_p=sign.get(k,np.nan)))
                if j==0:
                    out['geography'].extend(cm.describe(e.subset(KEYS),key,True))
                    out['geography'].extend(cm.describe(r,key,True))
                for field in ['y','cib','triple','temperature','clip','act']:
                    out['ratios'].append(ratio(e,key,field))
                if not j:
                    for h,m in enumerate(e.block):
                        i=np.searchsorted(b,m)
                        record=dict(**key,block=m,plus=t[i,0,0],minus=t[i,1,0])
                        for k in KEYS:
                            ix=e.names.index(k)
                            record['score_'+k]=e.score[h,ix]
                            record['deleted_'+k]=e.deleted[h,ix]
                        out['regions'].append(record)
        combine(out,tag,cache)
    t=adjust(out['values'])
    out['values']=t
    print(t.loc[t.family!='diagnostic',['tag','band','quantity','value','se','t','adjusted',
                                             'sign_p']].to_string(index=False))
    for name,entries in out.items():
        write_csv(d.OUT/f'disjoint_{name}.csv',pd.DataFrame(entries))


if __name__=='__main__':
    report(d.run())
