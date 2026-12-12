"""X. Comparison with Planck beyond the ACT footprint and on common optical centers."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .planck_maps import load,OUT,COHORTS,ACT,VARIANTS
from .matched_rank import Contrast
from .balance import build
from .matched_analysis import holm

ORDERS=['M','M_at_B','B_at_M']
AREAS=['distant','joint']


def designs(q,orders=ORDERS):
    for tag in orders:
        ranking='bcg' if tag.startswith('B') else 'logM'
        if tag.endswith('_pooled'):
            yield tag,Contrast(q,key=ranking,count='none')
        elif '_at_' in tag:
            yield tag,build(q,ranking)
        else:
            yield tag,Contrast(q,key=ranking)


def fields(q,g,with_act=False):
    v=g.copy()
    for name in VARIANTS:
        v[name+'_sub']=v[name+'_long']-v[name+'_mf']
        v[name+'_add']=v[name+'_long']+v[name+'_mf']
    v['TT_PP']=v.TT_long-v.PP_long
    if with_act:
        for k in ACT:
            v[k]=q['act_'+k].values
        v['gap']=v.MV_long-v.baseline_long_beam
        v['gap_TT']=v.TT_long-v.tonly_long_beam
        v['gap_PP']=v.PP_long-v.polonly_long_beam
        v['PR4_minus_curl']=v.MV_long-v.curl_long_beam
    for k in ['z','logM','bcg','Ngal','zmag','w1mag','source','logR','fraction5','fraction15',
              'fraction30','fraction60','inside30','latitude','guard','act_mask']:
        v[k]=q[k].values
    v['abs_b']=np.abs(q.latitude.values)
    return v


def result(f,name):
    j=f.names.index(name)
    return f.mean[j],f.se[j]


def describe(f,d):
    m=f.names.index('MV_long')
    o=f.mean[m]
    s=f.se[m]
    stat=o/s
    active=d.meta.get('supported',d.meta.get('support'))
    weight=f.scores[:,m]**2
    row=dict(n=d.meta['n'],support=active,pairs=d.meta['pairs'],blocks=len(f.block),
             value=o,se=s,t=stat,effective=weight.sum()**2/(weight@weight),
             max_weight=f.totals.max())
    keys=['TT_long','PP_long','MV_mf','MV_low','MV_middle','MV_to400','MV_below100',
          'logM','bcg','z','Ngal','baseline_long_beam','gap','cib4_core']
    for h in keys:
        if h in f.names:
            row[h],row[h+'_se']=result(f,h)
    if 'gap' in f.names:
        j=f.names.index('baseline_long_beam')
        row['corr']=f.cov[m,j]/(s*f.se[j])
    return row


def run():
    a,g=load()
    rows=[]
    detail=[]
    contrasts=[]
    for sample in COHORTS:
        for area in AREAS:
            k=(a.cohort==sample)&a[area]
            q=a[k].reset_index(drop=True)
            v=fields(q,g[k].reset_index(drop=True),area=='joint')
            for tag,d in designs(q,ORDERS+['B','M_pooled']):
                f=d.evaluate(v)
                row=describe(f,d)
                info=dict(sample=sample,area=area,ordering=tag)
                u=row['t']
                row['p']=t.sf(u,len(f.block)-1) if tag.startswith('B') else t.cdf(u,len(f.block)-1)
                rows.append(dict(**info,**row))
                for j,h in enumerate(f.names):
                    detail.append(dict(**info,field=h,value=f.mean[j],se=f.se[j],blocks=len(f.block)))
                cm={name:f.scores[:,f.names.index(name)] for name in
                    ['MV_long','TT_long','PP_long','baseline_long_beam','gap','cib4_core'] if name in f.names}
                contrasts.append(pd.DataFrame(dict(block=f.block,weight=f.totals,**cm)).assign(**info))
            print(sample,area,len(q),flush=True)
    s=pd.DataFrame(rows)
    k=(s['sample']=='main')&s.ordering.isin(ORDERS)
    assert k.sum()==6
    s['holm_6']=np.nan
    s.loc[k,'holm_6']=holm(s.loc[k,'p'].values)
    print(s.loc[s['sample']=='main',['area','ordering','support','value','se','t','p','holm_6','TT_long',
                                     'PP_long','MV_mf','baseline_long_beam','gap','gap_se','corr']].round(7).to_string(index=False))
    for label,y in [('primary',s),('fields',detail),('scores',pd.concat(contrasts,ignore_index=True))]:
        pd.DataFrame(y).to_csv(OUT/f'pr4_{label}.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
