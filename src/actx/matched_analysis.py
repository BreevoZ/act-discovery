"""Exact recorded N, redshift, imaging and area comparisons. High minus low optical M."""
import numpy as np
import pandas as pd
from .matched_maps import load,COHORTS,Y,BANDS
from .matched_rank import Contrast,paired
from .pivotal_analysis import OUT,holm


def frame(a,g):
    y={k:a[k].to_numpy(float) for k in ['z','logM','mass','logR','S','bcg','zW1',
                                         'w1mag','zmag','richness','sources','inpaint']}
    for key in Y:
        v=g[key]
        y[key+'_core']=v[:,0]-v[:,2]
        y[key+'_mid']=v[:,1]-v[:,2]
        y[key+'_outer']=v[:,8]
    for key,value in g.items():
        if value.ndim==1 and not key.startswith('cibdeproj_'):
            y[key]=value
    for key in ['y4','cib','cib2','triple']:
        for tag in ['long_beam','small_beam','core']:
            if tag=='core' and key=='triple':
                continue
            y['delta_'+key+'_'+tag]=y[key+'_'+tag]-y['cib4_'+tag]
    for tag in ['long_beam','small_beam','main']:
        y['delta_lens_'+tag]=y['tonly_'+tag]-y['polonly_'+tag]
    return pd.DataFrame(y)


def basic(a):
    return a.Ngal.between(6,15).values


def run():
    rows=[]
    details=[]
    pairs=[]
    for name in COHORTS:
        a,g=load(name)
        y=frame(a,g)
        k=basic(a)
        contrast=Contrast(a[k])
        z=contrast.evaluate(y[k])
        e=z.table()
        e.insert(0,'cohort',name)
        details.append(e)
        c=e.set_index('field')
        joint=paired(z)
        rows.append(dict(cohort=name,**contrast.meta,**joint,
                         dz=c.loc['z','estimate'],dlogM=c.loc['logM','estimate']))
        p=pd.DataFrame(z.cov,index=y.columns,columns=y.columns)
        for k1 in ['cib4_core','cib4_long_beam','cib4_small_beam','baseline_long_beam','baseline_small_beam']:
            for k2 in p:
                pairs.append(dict(cohort=name,first=k1,second=k2,cov=p.loc[k1,k2],
                                  corr=p.loc[k1,k2]/np.sqrt(p.loc[k1,k1]*p.loc[k2,k2])))
        print(name,contrast.meta['supported'],joint,flush=True)
    df=pd.DataFrame(rows)
    df['holm_4']=holm(df.p)
    print(df.round(7).to_string(index=False),flush=True)
    df.to_csv(OUT/'matched_primary.csv',index=False,float_format='%.12g')
    pd.concat(details).to_csv(OUT/'matched_contrasts.csv',index=False,float_format='%.12g')
    pd.DataFrame(pairs).to_csv(OUT/'matched_cov.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()

