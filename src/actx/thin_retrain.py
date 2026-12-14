"""Z35b. Nonlinear delete-one and bootstrap retraining of short and full supports."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from time import monotonic
import numpy as np
from . import thin_support as b,member_mark_validation as v
from .inference import group_sum

t,a=b.t,b.a
s,f=a.s,b.f
SEED=729284
DRAWS=1499
NAMES=['short','full','contrast','neighbor','loss_change','reuse','refit','prediction','measurement']
FIELDS=['y4','cib4','core','extended']
IDX=b.PRODUCTS+[b.F,b.F+1]


def cases(real):
    combo=b.mc.combine(real,t.injection(real,b.inj.templates()))
    one=b.select(combo,[0])
    q=one.problem
    small=replace(q,xy=q.xy[...,IDX],power=q.power[...,IDX],observed=q.observed[...,IDX],
                      centered=q.centered[...,IDX])
    full=replace(one,problem=small)
    return [b.mc.slim(full,b.upto(b.PIVOT)),full]


def derivatives(systems):
    results=[]
    for j in systems:
        one,_=t.diagnose(j,1.)
        half,_=t.diagnose(j,.5)
        results.append(half['shared']-one['shared'])
    rows=[*results,results[1]-results[0],one['neighbor'],half['gain']-one['gain'],
          half['both'],half['independent']-one['shared'],one['shared'],one['observed']]
    values=np.stack([x.value.reshape(len(FIELDS)) for x in rows])
    scores=np.stack([x.score.reshape(-1,len(FIELDS)) for x in rows],axis=1)
    return values,scores


def evaluate(systems,w):
    changes=[]
    for j in systems:
        y,x=j.problem.maps(w)
        u,_=j.centered(w)
        e=u.sum(axis=2)
        p=j.problem
        b1=f.fit(p,w).beta
        q=j.adjust(.5)
        b2=f.fit(q,w).beta
        def effect(kernel,coef):
            return (kernel[:,0,None,:]@coef).sum(axis=0)[0]
        first=effect(x,b1)
        refit=effect(x,b2)-first
        reuse=effect(e,b2)
        changes.append(refit+reuse)
    def power(mat,coef):
        gain=(coef*(2.*mat.xy-mat.gram@coef)).sum(axis=1)
        return (w@gain)/(w@mat.power)
    diff=power(q,b2)-power(p,b1)
    return np.stack([*changes,changes[1]-changes[0],effect(u[:,:,1],b1),diff,reuse,
              refit,first,y[:,0].sum(axis=0)])


def resample(systems,labels,nboot,seed):
    _,idx=np.unique(labels,return_inverse=True)
    idx=idx.ravel()
    n=1+idx.max()
    weights=v.direct_weights(n,nboot,seed)
    with ThreadPoolExecutor(max_workers=3) as pool:
        def work(w):
            return evaluate(systems,w[idx])
        results=np.stack(list(pool.map(work,weights)))
    return results[0],results[1:n+1],results[n+1:]


def measure(systems):
    start=monotonic()
    signal,h=derivatives(systems)
    for i,(width,off) in enumerate([(6.,0.),(12.,6.),(24.,0.)]):
        labels=s.geo.merge_blocks(systems[0].problem.block,width,off)
        score=group_sum(h,labels)
        n=len(score)
        seed=SEED+i
        count=DRAWS if i==0 else 699
        value,leave,boots=resample(systems,labels,count,seed)
        np.testing.assert_allclose(value,signal,atol=2.e-10)
        se=s.se(score)
        jack=np.sqrt(((leave-leave.mean(axis=0))**2).sum(axis=0)*(n-1)/n)
        err=abs(leave-value+score*n/(n-1)).max(axis=0)
        low,high=np.quantile(boots,[.025,.975],axis=0)
        for j,name in enumerate(NAMES):
            for k,field in enumerate(FIELDS):
                y=boots[:,j,k]
                z=leave[:,j,k]
                yield dict(width=width,offset=off,groups=n,draws=count,seed=seed,
                       term=name,field=field,value=value[j,k],se=se[j,k],
                       jack=jack[j,k],minimum=z.min(),maximum=z.max(),max_error=err[j,k],
                       boot_mean=y.mean(),boot_std=y.std(ddof=1),lower=low[j,k],upper=high[j,k])
        print('refits',width,off,count,round(monotonic()-start,2),flush=True)


def run():
    ref,z=t.m.collect()
    systems=cases(t.prepare(ref,z))
    a.finish(dict(refits=list(measure(systems))),'thin_scan_')


if __name__=='__main__':
    run()
