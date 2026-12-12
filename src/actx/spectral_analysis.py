"""U1. Angular-band slope comparison in the external lower mass sample."""
import numpy as np
import pandas as pd
from .spectral_maps import read,inputs
from .angular_analysis import (regress,gradients,compare,pairs,cut,CORE,CENTRAL,OUT,BANDS,
                               PRESSURE,data as high_data)
from .response_rank import test_rank
from .external_maps import cells,eligible_training
from .aperture_pairs import E
from .mark_stats import holm


def low_data():
    a,g=inputs()
    f=read(a)
    k=g['baseline_mask']>.99
    for key in ['curl','tonly','polonly','diff_f150_f090']:
        assert (g[key+'_mask'][k]>.99).all()
    return a[k].reset_index(drop=True),f[k].reset_index(drop=True),g['cibdeproj_mask'][k]>.99,g['mask_60'][k]>.99


def high_sample():
    a,f,c,guard,_=high_data()
    a=a.copy()
    a['ratio']=a.r500.values*E(a.z.values)**(2./3.)
    a['shared']=np.isin(cells(a),cells(eligible_training()))
    a['external']=(~a.shared)&(a.ratio<=.80)
    return a,f,c,guard


def moment(est,fields,names):
    ids=[list(fields).index(k) for k in names]
    n=est['blocks']
    return est['B'][ids],est['score'].reshape(n,-1,2)[:,ids,:]


def primary(a,f):
    fit=regress(a,f)
    comp=compare(fit,f,pairs(),'external')
    comp['holm_4']=holm(comp.common_p)
    q=[]
    for row in comp.itertuples():
        m,s=moment(fit,f,[row.first,row.second])
        score=test_rank(m,s,tol=1.e-8)
        assert score['q_low']-1.e-8<row.common_q<score['q_high']+1.e-8
        q.append(score)
    comp=pd.concat([comp,pd.DataFrame(q).add_prefix('bound_')],axis=1)
    print(comp.iloc[:,:12].round(7).to_string(index=False),flush=True)
    diag=gradients(fit,f,'external')
    print(diag[diag.quantity.isin(CENTRAL)].round(7).to_string(index=False),flush=True)
    cols=[k+'_'+v for k in CENTRAL for v in ['M','N']]
    B,C=cut(fit,[list(f).index(k) for k in CENTRAL])
    pd.DataFrame(C,index=cols,columns=cols).to_csv(OUT/'spectral_cov.csv',float_format='%.14g')
    comp.to_csv(OUT/'spectral_primary.csv',index=False,float_format='%.12g')
    return fit,diag


def changes(f):
    d={}
    for b in BANDS:
        for y in PRESSURE[1:]:
            if y!='tsznull':
                d[y+'_minus_cib4_'+b]=f[y+'_'+b]-f['cib4_'+b]
        d['tonly_minus_polonly_'+b]=f['tonly_'+b]-f['polonly_'+b]
    return pd.concat([f,pd.DataFrame(d)],axis=1)


def check(a,f,mask,guard,parent):
    core=a.external.values
    all_rows=np.ones(len(a),bool)
    specs=[('all',all_rows,{}),('shared',a.shared&(a.ratio<=.80),{}),('external',core,{}),
           ('shared_all',a.shared,{}),('off_sky',~a.shared,{}),
           ('guard',core&guard,{}),('sources',core&a.sources&a.inpaint,{}),
           ('i',core&(a.source==1),{}),('no_i',core&(a.source==2),{}),
           ('low_z',core&(a.z<=.9),{}),('high_z',core&(a.z>.9),{}),
           ('N9',core&(a.Ngal>=9),{}),('low_mass',core&(a.mass<(1.5 if parent=='high' else .7)),{}),
           ('high_mass',core&(a.mass>=(1.5 if parent=='high' else .7)),{}),('no_area',core,dict(local=False)),
           ('local_1',core,dict(parts=6)),('local_3',core,dict(parts=2)),
           ('wide_grid',core,dict(width=12.,parts=6)),('shift_grid',core,dict(offset=3.)),
           ('BCG_S',core,dict(extra=('bcg','S'))),('cib_lensing',core&mask,{})]
    comp=[]
    coef=[]
    for label,k,kw in specs:
        k=np.asarray(k)
        if k.sum()<500:
            continue
        columns=CENTRAL+[y+'_'+b for y in ['polonly','tonly','triple','tsznull','y4'] for b in CORE]
        tests=pairs()+pairs(k='polonly')[:2]+pairs(k='tonly')[:2]+pairs('triple')[:2]+pairs('y4')[:2]
        if label=='cib_lensing':
            columns+=['cibdeproj_'+b for b in CORE]
            tests+=pairs(k='cibdeproj')[:2]
        y=f.loc[k,columns]
        x=regress(a[k],y,**kw)
        tag=parent+'_'+label
        coef.append(gradients(x,y,tag))
        comp.append(compare(x,y,tests,tag))
    return pd.concat(coef),pd.concat(comp)


def main():
    lo=low_data()
    a,f,c,guard=lo
    k=a.external
    fields=changes(f.loc[k,~f.columns.str.startswith('cibdeproj_')])
    t,diag=primary(a[k],fields)
    tests=pairs()+[(y+'_'+band,'baseline_'+band) for y in PRESSURE for band in BANDS]
    for m in ['polonly','tonly','curl','diff_f150_f090']:
        tests+=pairs(k=m)
    cross=compare(t,fields,list(dict.fromkeys(tests)),'external')
    diag.to_csv(OUT/'spectral_slopes.csv',index=False,float_format='%.12g')
    cross.to_csv(OUT/'spectral_cross.csv',index=False,float_format='%.12g')
    left,right=check(*lo,'low')
    u,v=check(*high_sample(),'high')
    pd.concat([left,u]).to_csv(OUT/'spectral_partial.csv',index=False,float_format='%.12g')
    pd.concat([right,v]).to_csv(OUT/'spectral_sensitivity.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()

