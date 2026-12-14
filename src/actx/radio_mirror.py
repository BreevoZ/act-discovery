"""Z79. Mirror number counts at 843 MHz and 1.4 GHz without radio matching."""
import numpy as np
import pandas as pd
from . import radio_mirror_score as m
from .compact import write_csv

b=m.b
ORDER=[('sumss','overlap'),('sumss','extension'),('nvss','overlap')]


def write(key,x):
    write_csv(b.g.o.ROOT/'results'/('radio_mirror_'+key+'.csv'),pd.DataFrame(x))


def record(out,info,models):
    stats={}
    primary=info['case']=='main'
    for step,model in models.items():
        extra=dict(**info,width=step[0]*b.P,offset=step[1]*b.P)
        for st in m.summary(model):
            k=st['term']
            stats.setdefault(k,[]).append(st)
            if primary:
                out['grid'].append(dict(**extra,**st))
        if primary:
            for region,value,share in zip(model.parent,model.delete,model.share,strict=True):
                out['delete'].append(dict(**extra,region=region,share=share,
                       beta=value[0],gamma=value[1],gain=value[2]))
    for term,v in stats.items():
        np.testing.assert_allclose([k['value'] for k in v],v[0]['value'],atol=1.e-11)
        z=dict(v[0])
        z.update(low=min(k['low'] for k in v),high=max(k['high'] for k in v),
                 max_se=max(k['se'] for k in v),max_share=max(k['max_share'] for k in v),
                 minimum=min(k['regions'] for k in v),min_delete=min(k['min_delete'] for k in v),
                 max_delete=max(k['max_delete'] for k in v))
        out['main'].append(dict(**info,primary=int(primary and term=='beta'),**z))


def fits(out,tag,area,case,z):
    info=dict(tag=tag,area=area,case=case)
    t=z.threshold
    h=z.f>=t
    q=z.q[h]
    steps=b.STEPS if case=='main' else b.STEPS[:1]
    models={step:m.fit(z,step) for step in steps}
    pred=models[steps[0]].value
    out['support'].append(dict(**info,threshold=t,n=len(q),before=z.before,nlow=len(z.f),
                      nhigh=np.sum(z.f>=t*b.STEP),**m.audit(q,pred[0])))
    record(out,info,models)
    if case=='main':
        for row in np.unique(z.row):
            sel=z.row==row
            use=np.flatnonzero(sel)
            d=b.Sample(t,z.i[use],z.q[use],z.axis[use],z.f[use],z.row[use],z.before)
            n=np.sum(d.f>=t)
            if n<75 or np.unique(b.s.region(d.axis,b.P*2)).size<5:
                out['rows'].append(dict(**info,row=row,n=n,term='unsupported'))
                continue
            for st in m.summary(m.fit(d,steps[0])):
                out['rows'].append(dict(**info,row=row,n=n,**st))
    return models


def scan(out,v,tag,area):
    z=b.select(v,tag,area,'whole')
    i=z.i[z.f>=z.threshold]
    ra,dec=v['ra'][i],v['dec'][i]
    origin=np.floor(ra/b.P)*b.P
    for phase in np.arange(48)/48.:
        # Reflect within each whole period. The source mask is identical at every phase.
        r=(ra-b.P*phase)%360.
        u=origin+np.remainder(2.*phase*b.P-(ra-origin),b.P)
        q=b.b.template(r,dec)[0]
        q2=b.b.template((u-b.P*phase)%360.,dec)[0]
        np.testing.assert_allclose(q,-q2,atol=1.e-10,rtol=0.)
        if phase==0.:
            np.testing.assert_allclose(q,v['q'][i],atol=1.e-10,rtol=0.)
        out['phase'].append(dict(tag=tag,area=area,phase=phase,n=len(q),
                                 beta=m.root(q)[0],score=q.sum(),info=q@q))


def run():
    out={k:[] for k in ['main','support','grid','delete','rows','phase']}
    pair={}
    old=None
    for tag,area in ORDER:
        if tag!=old:
            v=b.data(tag)
            old=tag
        for case in b.CASES:
            if case=='total' and tag=='nvss':
                pair[tag,case]=pair[tag,'main']
                continue
            z=b.select(v,tag,area,case)
            models=fits(out,tag,area,case,z)
            if area=='overlap':
                pair[tag,case]=models
        scan(out,v,tag,area)
        print(tag,area,'complete',flush=True)
    for case in b.CASES:
        a,c=pair['sumss',case],pair['nvss',case]
        steps=b.STEPS if case=='main' else b.STEPS[:1]
        diff={key:m.paired(a[key],c[key]) for key in steps}
        record(out,dict(tag='difference',area='overlap',case=case),diff)
    for key,rows in out.items():
        write(key,rows)
    print(pd.DataFrame(out['support']).query("case=='main'").to_string(index=False))
    print(pd.DataFrame(out['main']).query("case=='main'").to_string(index=False))


if __name__=='__main__':
    run()
