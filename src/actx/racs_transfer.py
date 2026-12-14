"""Z81. Reserved-strip comparisons and transfer of the signed coefficient."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_transfer_data as h

m,b,d,s=h.m,h.b,h.d,h.s


def measurements(out,tab,key,case):
    n=len(tab.ra)
    meta=dict(sample=key,case=case,n=n)
    if n<95 or len(np.unique(s.region(tab.ra,6)))<5:
        if case=='main':
            raise ValueError('primary support')
        out['main'].append(dict(**meta,term='unsupported',primary=0))
        return
    steps=b.GRID if case in ['main','south50','north50'] else b.GRID[:1]
    values={k:[] for k in tab.names}
    for step in steps:
        fit=m.fit(tab,step)
        crit=t.isf(.05/8.,len(fit.parent)-1)
        log=dict(**meta,width=step[0],offset=step[1],regions=len(fit.parent),leverage=fit.share.max())
        for j,k in enumerate(tab.names):
            a=fit.value[j]
            se=fit.se[j]
            z=dict(**log,term=k,value=a,se=se,low=a-crit*se,high=a+crit*se,
                   min_delete=fit.delete[:,j].min(),max_delete=fit.delete[:,j].max())
            values[k].append(z)
            if len(steps)>1:
                out['grid'].append(z)
            if case=='main' and k in b.KEYS:
                out['delete'].extend(dict(**log,term=k,region=u,value=v,share=w)
                      for u,v,w in zip(fit.parent,fit.delete[:,j],fit.share,strict=True))
    for j,(k,z) in enumerate(values.items()):
        lo=min(x['low'] for x in z)
        hi=max(x['high'] for x in z)
        test=case=='main' and k in b.KEYS
        ok=int(lo>-m.SIX[k] and hi<m.SIX[k]) if test and key=='N2' else -1
        out['main'].append(dict(**meta,primary=int(test),term=k,value=z[0]['value'],se=z[0]['se'],
            raw=tab.y[:,j].mean(),low=lo,high=hi,max_se=max(x['se'] for x in z),
            minimum=min(x['regions'] for x in z),leverage=max(x['leverage'] for x in z),
            min_delete=min(x['min_delete'] for x in z),max_delete=max(x['max_delete'] for x in z),
            equivalent=ok,q10=np.quantile(tab.x[:,0],.1),q90=np.quantile(tab.x[:,0],.9)))


def cross(tab,select):
    """Test-only partial second moments. Q has no fitted response here."""
    j=[tab.names.index(k) for k in b.KEYS]
    z=np.column_stack([tab.x[select,0],tab.y[select][:,j]])
    u=h.p.residuals(z,tab.x[select,1:],tab.stratum[select])
    return u.T@u/len(u)


def risk(a,beta):
    # a is a batch of uncentered second moments of residuals [Q, y1, y2].
    error0=np.diagonal(a,axis1=-2,axis2=-1)[...,1:]
    q2=a[...,0,:1]
    qy=a[...,0,1:]
    gain=beta*(2.*qy-q2*beta)
    return dict(mse0=error0,improvement=gain,fraction=gain/error0,
                estimate=qy/q2,excess=qy/q2-beta)


def predictions(out,tab,key,source,train):
    n=len(tab.ra)
    j=[train.names.index(k) for k in b.KEYS]
    full=cross(tab,np.ones(n,bool))
    for step in b.GRID:
        fit=m.fit(train,step)
        group=s.region(tab.ra,*step)
        parent=np.union1d(fit.parent,np.unique(group))
        a=np.array([cross(tab,group!=k) for k in parent])
        beta=fit.value[j]
        paired=np.tile(beta,(len(parent),1))
        paired[np.searchsorted(parent,fit.parent)]=fit.delete[:,j]
        complete=risk(full,beta)
        for mode,pred in [('frozen',beta),('paired',paired)]:
            leave=risk(a,pred)
            for name,z in complete.items():
                for k,term in enumerate(b.KEYS):
                    w=leave[name][:,k]
                    error=w.std()*np.sqrt(len(w)-1)
                    err=t.isf(.025,len(w)-1)*error
                    out['risk'].append(dict(train=source,sample=key,term=term,width=step[0],
                          offset=step[1],mode=mode,summary=name,regions=len(parent),n=n,
                          coefficient=beta[k],value=z[k],se=error,low=z[k]-err,high=z[k]+err,
                          min_delete=w.min(),max_delete=w.max()))


def run():
    out={k:[] for k in ['main','grid','delete','rows','bins','risk']}
    previous=d.collect('sumss')
    old={name:b.build(previous,name,'main') for name in ['S1','S2']}
    for key in h.NEW:
        v=h.collect(key)
        for case in h.CASES+(['south50','north50'] if key=='S3' else []):
            z=h.build(v,key,case)
            measurements(out,z,key,case)
            if case=='main':
                m.geography(out,z,key)
                m.partial(out,z,key)
                for name,train in old.items():
                    predictions(out,z,key,name,train)
        print(key,'complete',flush=True)
    t0=pd.DataFrame(out['main'])
    p=t0[t0.primary==1]
    if len(p)!=4:
        raise ValueError('missing primary result')
    print(p.to_string(index=False))
    risk=pd.DataFrame(out['risk'])
    print(risk[(risk.width==6)&(risk['mode']=='paired')&(risk.summary=='fraction')].to_string(index=False))
    for k,x in out.items():
        d.write('transfer_'+k,x)


if __name__=='__main__':
    run()
