"""Z85. Does two-epoch contrast select ACT mask centers at fixed brightness?"""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_epochs_sample as s

a,b,q=s.a,s.b,s.q
PRIMARY='site'
CHECKS=['site','site_on','site_off','reject','remaining','inpaint']
BINS=np.array([-np.inf,-.30,-.20,-.10,-.05,0.,.05,.10,.20,.30,np.inf])


def bins(out,v,tab,meta):
    z=tab.delta
    for k,(l,h) in enumerate(zip(BINS[:-1],BINS[1:],strict=True)):
        use=(z>=l)&(z<h)
        if not use.any():
            continue
        r=tab.index[use]
        rec=dict(**meta,bin=k,n=len(r),mean=z[use].mean(),flux=np.median(v['avg'][r]),
               median1=np.median(v['flux'][r]),median2=np.median(v['p_flux'][r]))
        rec.update({name:w[use].mean() for name,w in zip(tab.names,tab.y.T,strict=True)})
        out['bins'].append(rec)


def fit(tab,step):
    ra=tab.ra
    region=s.s.region(ra,*step)
    h=q.regression(tab.x,tab.y,tab.cell,region)
    z=q.regression(tab.x[:,[1,0,*range(2,tab.x.shape[1])]],tab.y,tab.cell,region)
    y=np.vstack([h.value,h.delete])
    w=np.vstack([z.value,z.delete])
    for u in [y,w]:
        for k in ['site','reject','inpaint','wide']:
            np.testing.assert_allclose(u[:,tab.names.index(k)],
                 u[:,tab.names.index(k+'_on')]-u[:,tab.names.index(k+'_off')],atol=1.e-10)
    arms=dict(magnitude=y,signed=w,up=y+w,down=y-w)
    return h,arms


def estimate(out,tab,meta):
    main=meta['case']=='main'
    n=len(tab.ra)
    info=dict(**meta,n=n)
    if n<12 or len(np.unique(s.s.region(tab.ra,6)))<3:
        out['support'].append(dict(**info,supported=0,reason='few_rows'))
        return
    steps=s.GRID if main else s.GRID[:1]
    rows=[]
    deletes=[]
    for step in steps:
        try:
            h,arms=fit(tab,step)
        except ValueError as exc:
            if str(exc) not in ['no residual rank for slope','need at least three regions']:
                raise
            out['support'].append(dict(**info,supported=0,reason='rank_or_regions'))
            return
        count=len(h.parent)
        w=t.isf(.0125,count-1)
        z=t.isf(.00625,count-1)
        for slope,x in arms.items():
            y=x[0]
            se=x[1:].std(axis=0)*np.sqrt(count-1)
            for j,name in enumerate(tab.names):
                if slope!='magnitude' and name!='site':
                    continue
                if not main and name not in CHECKS:
                    continue
                primary=int(main and meta['band']=='main' and name=='site' and slope=='magnitude')
                rec=dict(**info,primary=primary,width=step[0],offset=step[1],regions=count,term=name,
                         slope=slope,value=y[j],se=se[j],low=y[j]-w*se[j],high=y[j]+w*se[j],
                         low4=y[j]-z*se[j],high4=y[j]+z*se[j],
                         min_delete=x[1:,j].min(),max_delete=x[1:,j].max(),share=h.share.max())
                rows.append(rec)
                if main and slope=='magnitude' and name=='site':
                    for k,(i,g) in enumerate(zip(h.parent,h.share,strict=True)):
                        deletes.append(dict(**info,width=step[0],offset=step[1],region=i,share=g,
                                    value=x[k+1,j],signed=arms['signed'][k+1,j]))
    out['support'].append(dict(**info,supported=1,reason='ok',cells=len(np.unique(tab.cell)),
            median=np.median(tab.delta),q10=np.quantile(tab.delta,.1),
            q90=np.quantile(tab.delta,.9),clipped=(abs(tab.delta)>b.CAP).sum(),
            lower=(tab.delta<-.1).sum(),upper=(tab.delta>=.1).sum()))
    if main:
        out['grid'].extend(rows)
        out['delete'].extend(deletes)
    for slope in ['magnitude','signed','up','down']:
        for name in tab.names:
            sub=[z for z in rows if z['term']==name and z['slope']==slope]
            if not sub:
                continue
            r=sub[0]
            out['main'].append(dict(**info,primary=r['primary'],term=name,slope=slope,
                   value=r['value'],se=r['se'],max_se=max(z['se'] for z in sub),grids=len(sub),
                   regions=r['regions'],minimum=min(z['regions'] for z in sub),
                   low=min(z['low'] for z in sub),high=max(z['high'] for z in sub),
                   low4=min(z['low4'] for z in sub),high4=max(z['high4'] for z in sub),
                   min_delete=min(z['min_delete'] for z in sub),
                   max_delete=max(z['max_delete'] for z in sub),share=max(z['share'] for z in sub)))


def flow(out,v,group):
    for area in b.AREAS:
        ok=s.mask_area(v,area)
        rec=dict(area=area,code=group,anchors=ok.sum())
        for key,valid in b.cuts(v,group).items():
            ok=ok&valid
            rec['structure' if key=='code' else key]=ok.sum()
        out['flow'].append(rec)


def run():
    v,z=a.collect()
    w=s.scene(v,z)
    out={k:[] for k in ['flow','counts','support','grid','delete','main','bins']}
    seen=[]
    for group in b.GROUPS:
        flow(out,v,group)
        cal=s.calibration(v,group)
        for area in b.AREAS:
            for band in b.TARGETS:
                for case in s.CASES if band=='main' else ['main','peak','shape','clean','compact']:
                    info=dict(area=area,code=group,band=band,case=case)
                    rows=out['counts'] if case=='main' else None
                    tab=s.build(v,w,cal(case),group,area,band,case,rows)
                    if case=='main':
                        bins(out,v,tab,info)
                        seen.append(tab.index)
                    estimate(out,tab,info)
            print(group,area,'complete',flush=True)
    ids=np.concatenate(seen)
    if len(np.unique(v['id'][ids]))!=len(ids) or len(np.unique(v['p_id'][ids]))!=len(ids):
        raise ValueError('overlap across primary partitions')
    for k,rows in out.items():
        b.write(k,rows)
    print(pd.DataFrame(out['counts']).to_string(index=False))
    print(pd.DataFrame(out['main']).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
