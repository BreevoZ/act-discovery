"""Estimate odd pointing terms and retain all validation attempts."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import radio_parity_sample as b
from .compact import write_csv

r,s,g,q=b.r,b.s,b.g,b.q
GRID=r.a.GRID
TERMS=['alpha','peak','size','same','flat','west','north','sep','noise']


def write(name,records):
    write_csv(g.o.ROOT/'results'/('radio_parity_'+name+'.csv'),pd.DataFrame(records))


def estimate(tab,step,select=None):
    i=slice(None) if select is None else select
    group=s.region(tab.ra[i],*step)
    h=q.regression(tab.x[i],tab.y[i],tab.strata[i],group)
    z=np.vstack([h.value,h.delete])
    j,k,l=[tab.names.index(name) for name in ('alpha','peak','size')]
    np.testing.assert_allclose(z[:,j],z[:,k]-z[:,l],atol=1.e-9)
    return h


def analyze(tab,key,case,out):
    meta=dict(sample=key,case=case,n=len(tab.i))
    grid=GRID if case=='main' else GRID[:1]
    all_rows={k:[] for k in tab.names}
    for step in grid:
        h=estimate(tab,step)
        critical=t.isf(.05/8.,len(h.parent)-1)
        info=dict(**meta,width=step[0],offset=step[1],regions=len(h.parent),leverage=h.share.max())
        for k,name in enumerate(tab.names):
            y=h.value[k]
            se=h.se[k]
            z=h.delete[:,k]
            val=dict(**info,term=name,value=y,se=se,low=y-critical*se,high=y+critical*se,
                    min_delete=z.min(),max_delete=z.max())
            all_rows[name].append(val)
            if case=='main' and name in TERMS:
                out['grid'].append(val)
                if name in ['alpha','peak','size']:
                    out['delete'].extend(dict(**info,term=name,region=j,value=co,share=w)
                           for j,co,w in zip(h.parent,z,h.share,strict=True))
    for name,z in all_rows.items():
        first=z[0]
        out['main'].append(dict(**meta,term=name,
             primary=int(key in b.PRIMARY and case=='main' and name in ['alpha','peak']),
             value=first['value'],se=first['se'],max_se=max(w['se'] for w in z),
             regions=first['regions'],minimum=min(w['regions'] for w in z),
             leverage=max(w['leverage'] for w in z),low=min(w['low'] for w in z),
             high=max(w['high'] for w in z),min_delete=min(w['min_delete'] for w in z),
             max_delete=max(w['max_delete'] for w in z)))


def extra(tab,key,out):
    """A view of the partial residuals and the variation by pointing row."""
    v=np.column_stack([tab.x[:,0],tab.y])
    u=b.p.residuals(v,tab.x[:,1:],tab.strata)
    h=estimate(tab,(6,0))
    np.testing.assert_allclose(h.value,u[:,0]@u[:,1:]/(u[:,0]@u[:,0]),atol=1.e-8)
    order=np.argsort(u[:,0])
    parent=s.region(tab.ra,6)
    regions,labels=np.unique(parent,return_inverse=True)
    for j,i in enumerate(np.array_split(order,10)):
        cnt=np.bincount(labels[i],minlength=len(regions))
        val=q.grouped(u[i],labels[i],len(regions))
        delete=(val.sum(axis=0)-val)/(len(i)-cnt[:,None])
        mean=u[i].mean(axis=0)
        err=delete.std(axis=0)*np.sqrt(len(regions)-1.)
        for k,name in enumerate(tab.names,1):
            if name in TERMS:
                out['bins'].append(dict(sample=key,term=name,bin=j,n=len(i),x=mean[0],
                           value=mean[k],se=err[k]))
    for j in np.unique(tab.row):
        for kind in ['only','omit']:
            mask=tab.row==j if kind=='only' else tab.row!=j
            if len(np.unique(parent[mask]))<5 or mask.sum()<50:
                out['rows'].append(dict(sample=key,row=j,cut=kind,n=mask.sum(),
                           term='unsupported',value=np.nan,se=np.nan))
                continue
            y=estimate(tab,(6,0),mask)
            for i,name in enumerate(tab.names):
                if name in TERMS:
                    out['rows'].append(dict(sample=key,row=j,cut=kind,n=mask.sum(),term=name,
                             value=y.value[i],se=y.se[i]))


def run():
    v=g.collect()
    out={k:[] for k in ['support','grid','delete','main','bins','rows']}
    indices=[]
    for key in b.SETS:
        for case in b.CASES:
            tab=b.build(v,key,case)
            if case=='main':
                indices.extend(tab.i)
                out['support'].append(b.audit(v,key,tab))
                extra(tab,key,out)
            analyze(tab,key,case,out)
        print(key,len(b.CASES),'settings',flush=True)
    if len(indices)!=len(set(indices)):
        raise ValueError('reused radio positions')
    for k,rows in out.items():
        write(k,rows)
    print(pd.DataFrame(out['support']).to_string(index=False),flush=True)
    rec=pd.DataFrame(out['main'])
    print(rec[(rec.case=='main')&rec.term.isin(['alpha','peak','size','flat'])].to_string(index=False),
          flush=True)


if __name__=='__main__':
    run()
