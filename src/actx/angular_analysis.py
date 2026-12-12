"""P3. Matched-band comparisons of two partial slopes using geographic covariance."""
import numpy as np
import pandas as pd
from scipy.stats import chi2
from .angular_fields import read,BANDS,PRESSURE
from .cap_mask import good_caps
from .fetch import ROOT,DERIVED
from .index_test import estimate,minimum
from .mark_stats import holm
from .member_maps import inputs
from .member_environment import read as environment

OUT=ROOT/'results'
CORE=['long','small']
CENTRAL=['cib4_'+b for b in CORE]+['baseline_'+b for b in CORE]
COMPARISONS=[(0,2),(1,3),(0,1),(2,3)]


def data(names=None):
    a,_,lens=inputs()
    fields=pd.DataFrame(read(a,names))
    with np.load(DERIVED/'member_primary.npz') as z:
        k=z['index']
        np.testing.assert_equal(z['ids'],a.id.values[k])
        assert (lens['baseline_mask'][k]>.99).all()
        for tag in ['curl','tonly','polonly','diff_f150_f090']:
            assert (lens[tag+'_mask'][k]>.99).all()
    act=environment(a)['act'][k]
    return (a.iloc[k].reset_index(drop=True),fields.iloc[k].reset_index(drop=True),
            lens['cibdeproj_mask'][k]>.99,lens['mask_60'][k]>.99,act)


def regress(a,f,**opt):
    return estimate(a,a[['logM','logN']].values,f.values,**opt)


def cut(est,indices):
    index=(2*np.array(indices)[:,None]+np.arange(2)).ravel()
    return est['B'][indices],est['cov'][np.ix_(index,index)]


def compare(est,fields,pairs,variant):
    cols=list(fields)
    out=[]
    for one,two in pairs:
        B,C=cut(est,[cols.index(one),cols.index(two)])
        r=minimum(B,C)
        out.append(dict(variant=variant,first=one,second=two,n=est['n'],blocks=est['blocks'],
                        **{'common_'+k:v for k,v in r.items()}))
    return pd.DataFrame(out)


def gradients(est,fields,variant):
    result=[]
    for j,key in enumerate(fields):
        B,C=cut(est,[j])
        x,y=B[0]
        u,v=np.sqrt(np.diag(C))
        d=B[0]@np.linalg.solve(C,B[0])
        result.append(dict(variant=variant,quantity=key,n=est['n'],active=est['used'],blocks=est['blocks'],
                           logM=x,logM_se=u,logN=y,logN_se=v,corr=C[0,1]/(u*v),
                           angle=np.rad2deg(np.arctan2(y,x)),gradient_q=d,gradient_p=chi2.sf(d,2)))
    return pd.DataFrame(result)


def pairs(y='cib4',k='baseline'):
    col=[m+'_'+b for m in [y,k] for b in CORE]
    return [(col[i],col[j]) for i,j in COMPARISONS]


def main():
    a,f,cib,guard,act=data()
    use=~f.columns.str.startswith('cibdeproj_')
    obs=f.loc[:,use].copy()
    for b in BANDS:
        for k in [t for t in PRESSURE if t not in ('cib4','tsznull')]:
            obs[k+'_minus_cib4_'+b]=obs[k+'_'+b]-obs['cib4_'+b]
        obs['tonly_minus_polonly_'+b]=obs['tonly_'+b]-obs['polonly_'+b]
    first=regress(a,obs)
    central=compare(first,obs,pairs(),'primary')
    central['holm_4']=holm(central.common_p)
    central.to_csv(OUT/'angular_primary.csv',index=False,float_format='%.12g')
    print(central.round(7).to_string(index=False),flush=True)
    coef=gradients(first,obs,'primary')
    print(coef.loc[coef.quantity.isin(CENTRAL)].round(8).to_string(index=False),flush=True)
    labels=[k+'_'+x for k in obs for x in ['M','N']]
    pd.DataFrame(first['cov'],columns=labels,index=labels).to_csv(DERIVED/'angular_cov.csv',float_format='%.14g')
    L=[k+'_'+x for k in CENTRAL for x in ['M','N']]
    pd.DataFrame(first['cov'],columns=labels,index=labels).loc[L,L].to_csv(OUT/'angular_cov.csv',float_format='%.13g')
    # These are cross-checks, before any subset or alternate tracer comparisons.
    original=pd.read_csv(OUT/'index_coefficients.csv')
    for key in ['baseline_long','baseline_small']:
        b=key.split('_')[1]
        x=original.loc[(original.variant==key)&(original.quantity==key),['logM','logN']].values[0]
        y=coef.loc[coef.quantity==key,['logM','logN']].values[0]
        print('beam shift',b,(y-x).round(8),flush=True)
    checks=pairs()
    for tracer in PRESSURE[1:]:
        checks.extend(pairs(tracer)[:3])
    for k in ['polonly','tonly','curl','diff_f150_f090']:
        aux=pairs(k=k)
        checks.extend(aux[:2]+aux[-1:])
    for b in ['main','low','wide']:
        checks.append(('cib4_'+b,'baseline_'+b))
    coeffs=[coef]
    direction=[compare(first,obs,checks,'primary')]
    keep=good_caps('mask4',a.ra.values,a.dec.values,np.full(len(a),60.))
    full=np.ones(len(a),bool)
    for tag,mask,opt in [('interior',guard&keep,{}),('legacy_clean',a.inpaint&a.sources,{}),
                         ('no_act10',act>10.,{}),('i',a.source==1,{}),('no_i',a.source==2,{}),
                         ('lo_z',a.z<=.9,{}),('hi_z',a.z>.9,{}),('north',a.dec>=0.,{}),
                         ('south',a.dec<0.,{}),('low_mass',a.mass<1.5,{}),('high_mass',a.mass>=1.5,{}),
                         ('N9',a.Ngal>=9,{}),('one',full,dict(parts=6)),
                         ('half',full,dict(parts=12)),('four',full,dict(width=12.,parts=3)),
                         ('big_blocks',full,dict(width=12.,parts=6)),('shifted',full,dict(offset=3.)),
                         ('no_area',full,dict(local=False)),('both',full,dict(extra=('bcg','S'))),
                         ('common_cib',cib,{})]:
        keys=CENTRAL+[x+'_'+b for x in ['polonly','triple','tsznull'] for b in CORE]
        tests=pairs()+pairs(k='polonly')[:2]+pairs(y='triple')[:3]
        if tag=='common_cib':
            keys.extend(['cibdeproj_'+b for b in CORE])
            tests.extend(pairs(k='cibdeproj')[:2])
        v=f.loc[mask,keys]
        est=regress(a.loc[mask],v,**opt)
        coeffs.append(gradients(est,v,tag))
        direction.append(compare(est,v,tests,tag))
    pd.concat(coeffs,ignore_index=True).to_csv(OUT/'angular_slopes.csv',index=False,float_format='%.12g')
    pd.concat(direction,ignore_index=True).to_csv(OUT/'angular_sensitivity.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
