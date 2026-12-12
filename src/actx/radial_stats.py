"""R2. Per-redshift-method estimates combined with shared-sky covariance."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .index_test import estimate
from .lrg_stats import PERP,PARALLEL
from .measure import sky_blocks
from .mark_stats import sums,holm
from .source_test import align
from .angular_analysis import OUT
from .radial_filter import FILE,EDGES,SCAN
from .los_sample import sample

EDGE=['primary_2','primary_4','primary_avg']
FIELDS=['logM','logN']


def inputs():
    a=sample()
    with np.load(FILE) as z:
        np.testing.assert_equal(a.id.values,z['ids'])
        np.testing.assert_equal(z['edges'],EDGES)
        y=pd.DataFrame(z['fields'],columns=z['cols'].tolist())
        h={k:z[k] for k in z.files if k not in ['ids','fields','cols','edges']}
    return a,y,h


def separate(a,fields,**opt):
    width=opt.get('width',6.)
    offset=opt.get('offset',0.)
    obs=fields.values
    y=obs
    # Compute the two partial regressions without sharing nuisance terms across spec flags.
    blocks=sky_blocks(a.ra.values,a.dec.values,width,offset)
    components=[]
    names=['mean','logM','logN','along','resid','S']
    for flag in [0,1]:
        active=a.spec.values==flag
        if not active.any():
            continue
        k=np.flatnonzero(active)
        b=a.iloc[k]
        cells,idx=np.unique(blocks[k],return_inverse=True)
        A=estimate(b,b[FIELDS].values,obs[k],**opt)
        R=estimate(b,b[FIELDS+['S']].values,obs[k],**opt)
        assert len(cells)==A['blocks']==R['blocks']
        n=len(cells)
        Y=y[k]
        mean=Y.mean(axis=0)
        U=sums(idx.ravel(),Y-mean)/len(k)
        B=A['B']
        S=A['score'].reshape(n,obs.shape[1],2)
        V=R['score'].reshape(n,obs.shape[1],3)
        coeff=np.column_stack([mean,B,B@PARALLEL,B@PERP,R['B'][:,-1]])
        score=np.concatenate([U[:,:,None],S,(S@PARALLEL)[:,:,None],(S@PERP)[:,:,None],V[:,:,-1:]],axis=2)
        components.append(dict(kind=['photo','spec'][flag],cells=cells,n=len(k),active=A['used'],B=coeff,Z=score))
    return components,names


def combine(components,weights=None):
    cells=np.unique(np.concatenate([r['cells'] for r in components]))
    n=sum(x['n'] for x in components)
    frac=[r['n']/n for r in components] if weights is None else weights
    assert len(frac)==len(components)
    B=sum(c*q['B'] for q,c in zip(components,frac))
    Z=sum(c*align(q['cells'],q['Z'].reshape(len(q['cells']),-1),cells)
          for q,c in zip(components,frac)).reshape(len(cells),*B.shape)
    return dict(kind='mixture' if weights is None else 'photo_minus_spec',n=n,
                cells=cells,active=sum(r['active'] for r in components),B=B,Z=Z)


def summarize(r,names,fields,variant):
    n=len(r['cells'])
    out=dict(variant=variant,sample=r['kind'],n=r['n'],active=r['active'],blocks=n,measure=fields.columns)
    for j,key in enumerate(names):
        b=r['B'][:,j]
        u=r['Z'][:,:,j]
        var=(u*u).sum(axis=0)
        se=np.sqrt(var*n/(n-1))
        out.update({key:b,key+'_se':se,key+'_p':2*t.sf(abs(b/se),n-1),
                    key+'_max':(u*u).max(axis=0)/var})
    return pd.DataFrame(out)


def run(a,fields,tag,all_groups=False,**opt):
    parts,names=separate(a,fields,**opt)
    group=[combine(parts)]
    if all_groups and len(parts)==2:
        group+=parts+[combine(parts,[1.,-1.])]
    tab=pd.concat([summarize(r,names,fields,tag) for r in group],ignore_index=True)
    return tab,group[0]


def main():
    a,y,h=inputs()
    record,first=run(a,y,'primary',all_groups=True)
    target=record[(record['sample']=='mixture')&(record.measure=='primary_avg')].iloc[0]
    p=pd.DataFrame([dict(term=k,estimate=target[k],se=target[k+'_se'],p=target[k+'_p'],
                         fraction_max=target[k+'_max'],sign_correct=target[k]*s>0.,blocks=target.blocks,
                         n=target.n,active=target.active)
                    for k,s in [('resid',1.),('logM',-1.),('S',-1.)]])
    p['holm_3']=holm(p.p)
    p.to_csv(OUT/'radial_primary.csv',index=False,float_format='%.12g')
    print(p.round(6).to_string(index=False),flush=True)
    record.to_csv(OUT/'radial_checks.csv',index=False,float_format='%.12g')
    print(record[record.measure.isin(EDGE)][['sample','measure','mean','mean_se','logM','logM_se','logN',
                                               'logN_se','resid','resid_se','S','S_se']].round(5).to_string(index=False),flush=True)
    Z=first['Z'][:,y.columns.get_indexer(EDGE),:].reshape(len(first['cells']),-1)
    label=[r+'_'+k for r in EDGE for k in ['mean','logM','logN','along','resid','S']]
    V=Z.T@Z*len(Z)/(len(Z)-1)
    pd.DataFrame(V,columns=label,index=label).to_csv(OUT/'radial_cov.csv',float_format='%.13g')
    cases=[]
    for name,mask,opt in [('i',a.source==1,{}),('no_i',a.source==2,{}),
                         ('lo_z',a.z<=.7,{}),('hi_z',a.z>.7,{}),('interior',a.z.between(.5,.99),{}),
                         ('north',a.dec>=20.,{}),('south',a.dec<20.,{}),
                         ('mass_lo',a.mass<1.,{}),('mass_hi',a.mass>=1.,{}),
                         ('N9',a.Ngal>=9,{}),('N14',a.Ngal>=14,{}),
                         ('strict',(a.guard8>=.8)&(a.guard30>=.85),{}),
                         ('one',a.z>0.,dict(parts=6)),('six',a.z>0.,dict(parts=1)),
                         ('blocks12',a.z>0.,dict(width=12.,parts=6)),
                         ('grid',a.z>0.,dict(offset=3.)),('bcg',a.z>0.,dict(extra=('bcg',)))]:
        choice=y.loc[mask,EDGE+['distant_avg']]
        cases.append(run(a[mask],choice,name,all_groups=True,**opt)[0])
    pd.concat(cases,ignore_index=True).to_csv(OUT/'radial_subgroups.csv',index=False,float_format='%.12g')
    curves=[]
    for k,f in h.items():
        table=pd.DataFrame(f,columns=.5*(EDGES[:-1]+EDGES[1:]))
        curves.append(run(a,table,k,all_groups=True)[0])
    pd.concat(curves,ignore_index=True).to_csv(OUT/'radial_profiles.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
