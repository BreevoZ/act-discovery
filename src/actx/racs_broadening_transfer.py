"""Z90b. Predict separation profiles in another region using only its controls."""
import numpy as np
import pandas as pd
from scipy.special import ndtr
from scipy.optimize import brentq
from . import racs_broadening as f

b=f.b
LEVELS=np.r_[.01,.025,.05,.075,.10,.125,.15,.175,.20,.225,.25,.30,.35,.40,.50,.60]
NAMES=['mean','tail','cap']
METHODS=['gaussian','mixture']


def rectified(x,s):
    if s==0.:
        return np.maximum(x,0.)
    t=x/s
    return s/np.sqrt(2.*np.pi)*np.exp(-.5*t*t)+x*ndtr(t)


def broaden(x,s,cap=None):
    d=rectified(x,s)+rectified(-x,s)
    if cap is not None:
        d=d-rectified(x-cap,s)-rectified(-x-cap,s)
    return d


def beyond(x,s,limit):
    if s==0.:
        return (abs(x)>limit).astype(float)
    return ndtr((x-limit)/s)+ndtr((-x-limit)/s)


def pairdata(z,p,keep):
    ok=keep[p.g]
    weight=p.weight[ok]
    return weight/weight.sum(),abs(z.w.lr.values[p.i[ok]]-z.w.lr.values[p.j[ok]])


def predict(pair,p,s):
    w,x=pair
    gap=broaden(x,s)
    cap=gap-rectified(x-.1,s)-rectified(-x-.1,s)
    d=np.stack([(1.-p)*x+p*gap,(1.-p)*(x>.2)+p*beyond(x,s,.2),
                (1.-p)*np.minimum(x,.1)+p*cap])
    return d@w


def fit_mean(pair,target):
    w,x=pair
    if w@x>=target:
        raise ValueError('mean boundary')
    return 1.,brentq(lambda t:w@broaden(x,t)-target,0.,target*2.+1.)


def response(v,mass,keep):
    r=f.diagnostics(f.fold(v,mass*keep))[0]['ratio'][0]
    return r[f.L],r[f.H]


def moments(r,case):
    if case=='gaussian':
        return 1.,f.gaussian(r[0])
    if case=='mixture':
        return f.mixture(*r)
    raise ValueError('fit method')


def curve(pair,p,s):
    w,x=pair
    return np.array([w@((1.-p)*(x>h)+p*beyond(x,s,h)) for h in LEVELS])


def profile(out,key,samples,v):
    z=samples[key]
    keep=np.ones(len(z.mass),bool)
    target=pairdata(z,z.ec,keep)
    base=pairdata(z,z.cc,keep)
    ref=predict(target,1.,0.)
    cases=[('data','observed'),('data','control'),(key,'match_mean'),
           *((source,method) for source in samples for method in METHODS)]
    truth=curve(target,1.,0.)
    for source,method in cases:
        row=dict(target=key,source=source,method=method)
        pair=target if method=='observed' else base
        try:
            if source=='data':
                p,s=1.,0.
            elif method=='match_mean':
                p,s=fit_mean(base,ref[0])
            else:
                a=samples[source]
                r=response(v[source],a.mass,np.ones(len(a.mass),bool))
                p,s=moments(r,method)
        except ValueError as exc:
            out['profile'].append(dict(**row,valid=0,reason=str(exc)))
            continue
        test=predict(pair,p,s)
        survival=curve(pair,p,s)
        np.testing.assert_allclose(test[1],survival[np.flatnonzero(LEVELS==.20)[0]],atol=1.e-12)
        out['profile'].append(dict(**row,valid=1,reason='ok',p=p,scale=s,
                max_abs=abs(survival-truth).max(),rmse=np.mean((survival-truth)**2)**.5,
                **dict(zip(NAMES,test,strict=True))))
        out['survival'].extend(dict(**row,threshold=h,rate=r,observed=q,residual=r-q)
            for h,r,q in zip(LEVELS,survival,truth,strict=True))


def evaluate(source,target,features,omit1,omit2):
    a=pairdata(target,target.ec,~omit2)
    c=pairdata(target,target.cc,~omit2)
    ref=predict(a,1.,0.)
    r=response(features,source.mass,~omit1)
    stats={}
    for method in METHODS:
        try:
            p,s=moments(r,method)
        except ValueError:
            p,s=np.nan,np.nan
        pred=predict(c,p,s) if np.isfinite(s) else np.full(len(ref),np.nan)
        stats.update({(method,k):v for k,v in zip(NAMES,pred-ref,strict=True)})
        stats[method,'mass']=p
        stats[method,'scale']=s
    for k in NAMES:
        stats['advantage',k]=abs(stats['gaussian',k])-abs(stats['mixture',k])
    return stats


def transfer(out,train,key,samples,v):
    source,target=samples[train],samples[key]
    point=evaluate(source,target,v[train],np.zeros(len(source.mass),bool),np.zeros(len(target.mass),bool))
    for step in b.s.GRID:
        j=b.s.s.region(source.phase,*step)
        i=b.s.s.region(target.phase,*step)
        ids=np.unique(np.r_[i,j])
        dat=[evaluate(source,target,v[train],j==g,i==g) for g in ids]
        meta=dict(source=train,target=key,width=step[0],offset=step[1],regions=len(ids))
        for name,estimate in point.items():
            method,metric=name
            values=np.array([estimate]+[r[name] for r in dat])
            result=f.intervals(values)
            out['transfer'].append(dict(**meta,method=method,term=metric,point=estimate,
                              failures=(~np.isfinite(values[1:])).sum(),**result))
            if method!='advantage':
                out['paired'].extend(dict(**meta,method=method,term=metric,region=g,value=u)
                                  for g,u in zip(ids,values[1:],strict=True))


def run():
    w=b.collect()
    samples={key:b.build(b.select(w,key,'main')) for key in b.TARGETS}
    v={k:f.phases(z) for k,z in samples.items()}
    out={k:[] for k in ['profile','survival','transfer','paired']}
    for key in samples:
        profile(out,key,samples,v)
    for train,key in [('south','north'),('north','south')]:
        transfer(out,train,key,samples,v)
    for k,rows in out.items():
        f.write(k,rows)
    print(pd.DataFrame(out['profile']).query('target!="spt" and source!="spt"').to_string(index=False))


if __name__=='__main__':
    run()
