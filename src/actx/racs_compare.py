"""Z80. Location of the signed flux and position shifts on a third instrument."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_sample as b

q,d,s=b.q,b.d,b.s
SHORT=['ln_ratio','ln_peak','ln_size','same','west','north','noise','sep','ref_ratio']
SIX={'ln_ratio':.02,'west':.15}


def fit(tab,step,sel=None):
    i=slice(None) if sel is None else sel
    h=q.regression(tab.x[i],tab.y[i],tab.stratum[i],s.region(tab.ra[i],*step))
    y=np.vstack([h.value,h.delete])
    v={k:y[:,j] for j,k in enumerate(tab.names)}
    if 'ln_peak' in v:
        np.testing.assert_allclose(v['ln_peak']+v['ln_size'],v['ln_ratio'],atol=1.e-10)
    if 'diff_ln_ratio' in v:
        for k in ['west','north','ln_ratio']:
            np.testing.assert_allclose(v['sumss_'+k]-v['nvss_'+k],v['diff_'+k],atol=1.e-10)
    return h


def analyze(out,tab,key,case):
    meta=dict(sample=key,case=case,n=len(tab.ra))
    if len(tab.ra)<100 or len(np.unique(s.region(tab.ra,6)))<5:
        if case=='main':
            raise ValueError('primary sample too small')
        out['support'].append(dict(**meta,supported=0))
        return
    x=tab.x[:,0]
    out['support'].append(dict(**meta,supported=1,cells=len(np.unique(tab.stratum)),
        q10=np.quantile(x,.1),q90=np.quantile(x,.9),rms=x.std(),
        correlation=np.corrcoef(x,tab.x[:,1])[0,1]))
    steps=b.GRID if case=='main' else b.GRID[:1]
    entries={k:[] for k in tab.names}
    for step in steps:
        h=fit(tab,step)
        crit=t.isf(.05/12.,len(h.parent)-1)
        a=dict(**meta,width=step[0],offset=step[1],regions=len(h.parent),leverage=h.share.max())
        for j,k in enumerate(tab.names):
            y,se=h.value[j],h.se[j]
            cuts=h.delete[:,j]
            info=dict(**a,term=k,value=y,se=se,low=y-se*crit,high=y+se*crit,
                 min_delete=cuts.min(),max_delete=cuts.max())
            entries[k].append(info)
            if case=='main':
                out['grid'].append(info)
                if k in b.KEYS or k in ['diff_ln_ratio','diff_west']:
                    out['delete'].extend(dict(**a,term=k,region=i,value=u,share=w)
                          for i,u,w in zip(h.parent,cuts,h.share,strict=True))
    for j,(name,vals) in enumerate(entries.items()):
        main=case=='main' and name in b.KEYS and key in d.SETS
        low=min(v['low'] for v in vals)
        high=max(v['high'] for v in vals)
        equiv=int(low>-SIX[name] and high<SIX[name]) if main and key=='N' else -1
        out['main'].append(dict(**meta,primary=int(main),term=name,raw_mean=tab.y[:,j].mean(),
                value=vals[0]['value'],se=vals[0]['se'],max_se=max(v['se'] for v in vals),
                low=low,high=high,equivalent=equiv,regions=vals[0]['regions'],
                minimum=min(v['regions'] for v in vals),leverage=max(v['leverage'] for v in vals),
                min_delete=min(v['min_delete'] for v in vals),max_delete=max(v['max_delete'] for v in vals)))


def geography(out,tab,key):
    for which,group in [('row',tab.row),('dec',np.floor(tab.dec))]:
        for j in np.unique(group):
            for cut in ['only','omit'] if which=='row' else ['only']:
                keep=(group==j) if cut=='only' else (group!=j)
                info=dict(sample=key,group=which,label=int(j),case=cut,n=keep.sum())
                if keep.sum()<80 or len(np.unique(s.region(tab.ra[keep],6)))<5:
                    out['rows'].append(dict(**info,term='unsupported'))
                    continue
                h=fit(tab,(6,0),keep)
                for k,name in enumerate(tab.names):
                    if name in SHORT or name.startswith('diff_'):
                        out['rows'].append(dict(**info,term=name,value=h.value[k],se=h.se[k],
                                                raw=tab.y[keep,k].mean()))


def partial(out,tab,key):
    x=np.column_stack([tab.x[:,0],tab.y])
    u=b.p.residuals(x,tab.x[:,1:],tab.stratum)
    h=fit(tab,(6,0))
    np.testing.assert_allclose(u[:,0]@u[:,1:]/(u[:,0]@u[:,0]),h.value,atol=1.e-8)
    unique,labels=np.unique(s.region(tab.ra,6),return_inverse=True)
    for i,j in enumerate(np.array_split(np.argsort(u[:,0]),10)):
        mean=u[j].mean(axis=0)
        v=q.grouped(u[j],labels[j],len(unique))
        n=np.bincount(labels[j],minlength=len(unique))
        delete=(v.sum(axis=0)-v)/(len(j)-n[:,None])
        se=delete.std(axis=0)*np.sqrt(len(unique)-1.)
        for k,name in enumerate(tab.names,1):
            if name in SHORT or name.startswith('diff_'):
                out['bins'].append(dict(sample=key,term=name,bin=i,n=len(j),x=mean[0],
                                 value=mean[k],se=se[k]))


def run():
    data={tag:d.collect(tag) for tag in d.TAGS}
    out={k:[] for k in ['support','main','delete','grid','rows','bins']}
    for key in [*d.SETS,'common']:
        for case in b.CASES if key!='common' else ['main']:
            tab=(b.triple(data['sumss'],data['nvss']) if key=='common'
                 else b.build(data[d.SETS[key][0]],key,case))
            analyze(out,tab,key,case)
            if case=='main':
                geography(out,tab,key)
                partial(out,tab,key)
        print(key,'complete',flush=True)
    df=pd.DataFrame(out['main'])
    primary=df[df.primary==1]
    if len(primary)!=6:
        raise ValueError('six primary responses')
    print(primary.to_string(index=False),flush=True)
    for k,rows in out.items():
        d.write('compare_'+k,rows)


if __name__=='__main__':
    run()
