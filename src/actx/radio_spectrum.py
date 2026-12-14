"""Z74. Paired flat-minus-steep contrasts with RA deletion inference."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import radio_spectrum_sample as s,stratified as q

d=s.d
GRID=[(6,0),(12,0),(12,6),(18,0),(18,9),(24,0),(24,12)]


def balanced(rows):
    m,c,h,w=q.overlap(rows.flat,rows.y,rows.strata)
    steep,flat=c[h>0.].sum(axis=0)
    f=rows.flat
    return m,dict(n=len(f),flat=f.sum(),steep=(~f).sum(),bins=len(c),both=(h>0.).sum(),
                   use_flat=flat,use_steep=steep,weight=h.sum(),
                   eff_flat=1./(w[f]@w[f]),eff_steep=1./(w[~f]@w[~f]),
                   max_weight=w.max())


def estimate(rows,scale):
    parent=s.region(rows.ra,*scale)
    fit=q.regression(rows.x,rows.y,rows.strata,parent)
    if rows.x.shape[1]==1:
        m=balanced(rows)[0]
        np.testing.assert_allclose(fit.value,m[1]-m[0],atol=3.e-10)
    return fit


def check_identities(tab,fit,task):
    z=np.vstack([fit.value,fit.delete])
    def take(k):
        return z[:,tab.names.index(k)]
    for layer in ['S','I','both'] if task=='mask' else ['Y','T']:
        if task=='mask':
            on,off,gap=[take(layer+'_'+k) for k in ['on','off','gap']]
        else:
            on,off,gap=[take(k+'_'+layer+'_1') for k in s.d.r.SLOTS]
        np.testing.assert_allclose(on-off,gap,atol=1.e-10)


def assess(area,case,task,rows,out):
    meta=dict(area=area,case=case,task=task)
    m,stats=balanced(rows)
    out['support'].append(dict(**meta,**stats))
    keys=s.KEYS[task]
    irows=[]
    for scale in GRID if case=='main' else GRID[:1]:
        fit=estimate(rows,scale)
        if case!='clip':
            check_identities(rows,fit,task)
        k=len(fit.parent)
        base=dict(**meta,width=scale[0],offset=scale[1],regions=k,max_share=fit.share.max())
        critical=t.isf(.05/12.,k-1)
        for i,name in enumerate(rows.names):
            effect=fit.value[i]
            se=fit.se[i]
            a,b=fit.delete[:,i].min(),fit.delete[:,i].max()
            desc=dict(**base,term=name,value=effect,se=se,min_delete=a,max_delete=b)
            if scale==GRID[0]:
                out['main'].append(dict(**desc,mean_steep=m[0,i],mean_flat=m[1,i],
                   raw_steep=rows.y[~rows.flat,i].mean(),raw_flat=rows.y[rows.flat,i].mean()))
            if case=='main' and name in keys:
                item=dict(**desc,low=effect-se*critical,high=effect+se*critical)
                out['grid'].append(item)
                irows.append(item)
                out['delete'].extend(dict(**base,term=name,region=p,value=y,share=w)
                    for p,y,w in zip(fit.parent,fit.delete[:,i],fit.share,strict=True))
    if case=='main':
        for key in keys:
            h=[v for v in irows if v['term']==key]
            out['test'].append(dict(**meta,term=key,n=stats['n'],flat=stats['flat'],
                    value=h[0]['value'],se=h[0]['se'],max_se=max(v['se'] for v in h),
                    regions=h[0]['regions'],min_regions=min(v['regions'] for v in h),
                    peak=max(v['max_share'] for v in h),low=min(v['low'] for v in h),
                    high=max(v['high'] for v in h),min_delete=min(v['min_delete'] for v in h),
                    max_delete=max(v['max_delete'] for v in h)))


def run():
    out={k:[] for k in ['support','main','grid','delete','test']}
    for area in d.AREAS:
        z,raw=d.collect(area)
        for case in s.CASES:
            for task in s.KEYS:
                rows=s.rows(z,raw,case,task)
                assess(area,case,task,rows,out)
        print(area,'checked',len(s.CASES),'selections',flush=True)
    print(pd.DataFrame(out['test']).to_string(index=False),flush=True)
    for key,rows in out.items():
        d.write(key,rows)


if __name__=='__main__':
    run()
