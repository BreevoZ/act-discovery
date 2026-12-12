"""X2. Differences of filtered lensing contrasts on identical ACT and Planck centers."""
import numpy as np
import pandas as pd
from scipy.stats import t,chi2
from .planck_analysis import load,fields,designs,COHORTS,OUT,holm
from .scale_fields import inputs
from .conditional_checks import merge_blocks

MAPS={'MV':'baseline','TT':'tonly','PP':'polonly'}
BANDS=['long','low','middle','to400']
DRAWS=49999
GROUPS=[['long'],['low'],['middle'],['low','middle'],['to400']]
REGIONS=[(6.,0.),(12.,0.),(12.,6.),(18.,0.),(24.,0.),(24.,12.)]


def collect(a,g,to400=True):
    q=a.reset_index(drop=True)
    v=fields(q,g.reset_index(drop=True),True)
    for P,A in MAPS.items():
        h=inputs(q,A)
        low=h['band0']
        middle=h['band1']
        v[A+'_low']=low
        v[A+'_middle']=middle
        v[A+'_long']=v[A+'_long_beam']
        np.testing.assert_allclose(low+middle,v[A+'_long_beam'],atol=2.e-9)
        if to400:
            from .planck_maps import filters
            from .lensing import loc,synth,read_alm
            ell,f=read_alm(A,400)
            v[A+'_to400']=synth(f*filters()['to400'][ell],loc(q.ra.values,q.dec.values),400)
        for band in BANDS if to400 else BANDS[:3]:
            v[P+'_gap_'+band]=v[P+'_'+band]-v[A+'_'+band]
    np.testing.assert_allclose(v.gap,v.MV_gap_long,atol=1.e-13)
    return v


def component(f,p,b):
    a=MAPS[p]
    i,j,k=[f.names.index(x+'_'+b) for x in [p,a,p+'_gap']]
    r=f.mean[k]/f.se[k]
    return dict(planck=f.mean[i],planck_se=f.se[i],act=f.mean[j],act_se=f.se[j],
                diff=f.mean[k],diff_se=f.se[k],t=r,p=2.*t.sf(abs(r),len(f.block)-1),
                blocks=len(f.block),correlation=f.cov[i,j]/(f.se[i]*f.se[j]))


def union(fits,names,width=6.,offset=0.):
    raw=[]
    x=[]
    ids=[]
    for k,f in fits.items():
        cols=[f.names.index(h) for h in names]
        labels=merge_blocks(f.block,width,offset)
        u=pd.DataFrame(f.scores[:,cols],index=labels).groupby(level=0).sum()
        raw.append(u*np.sqrt(len(u)/(len(u)-1)))
        ids.extend([k+'_'+v for v in names])
        x.extend(f.mean[cols])
    scores=pd.concat(raw,axis=1).fillna(0.)
    scores.columns=ids
    return np.array(x),scores


def summarize(x,z,seed,draws=DRAWS):
    G,p=z.shape
    S=z.T@z
    se=np.sqrt(np.diag(S))
    R=S/np.outer(se,se)
    e,V=np.linalg.eigh(R)
    if e.min()<1.e-8:
        raise ValueError('Ill-conditioned score test')
    W=V/np.sqrt(e)
    d=x/se
    q=np.sum((d@W)**2)
    peak=np.max(abs(d))
    rng=np.random.default_rng(seed)
    qm=[]
    tm=[]
    h=z/se
    for start in range(0,draws,2000):
        b=rng.integers(0,2,size=(min(draws-start,2000),G))*2.-1.
        y=b@h
        qm.extend(np.sum((y@W)**2,axis=1))
        tm.extend(np.max(abs(y),axis=1))
    return dict(groups=G,df=p,minimum=e.min(),condition=e.max()/e.min(),value=q,p=chi2.sf(q,p),
                peak=peak,critical=np.quantile(tm,.95),p_max=(1+(np.array(tm)>=peak).sum())/(1+draws),
                p_q=(1+(np.array(qm)>=q).sum())/(1+draws),seed=seed,draws=draws)


def gaps():
    a,g=load()
    fits={}
    rows=[]
    scores=[]
    for key in COHORTS:
        k=(a.cohort==key)&a.joint
        q=a[k].reset_index(drop=True)
        y=collect(q,g[k])
        for label,d in designs(q):
            f=d.evaluate(y)
            fits[key+'_'+label]=f
            for p in MAPS:
                for b in BANDS:
                    rows.append(dict(sample=key,ordering=label,field=p,band=b,**component(f,p,b)))
            cols=[P+tag+'_'+b for P in MAPS for tag in ('','_gap') for b in BANDS]
            cols+=['cib4_core','tsznull_core','curl_long_beam','diff_f150_f090_long_beam']
            scores.append(pd.DataFrame(f.scores[:,[f.names.index(c) for c in cols]],columns=cols)
                       .assign(sample=key,ordering=label,block=f.block))
        print(key,len(q),flush=True)
    table=pd.DataFrame(rows)
    # Diagnostic correction over the instrument nulls looked at here.
    table['holm']=holm(table.p.values)
    table.to_csv(OUT/'pr4_gaps.csv',index=False,float_format='%.12g')
    pd.concat(scores,ignore_index=True).to_csv(OUT/'pr4_gap_scores.csv',index=False,float_format='%.12g')
    joint=[]
    cov=[]
    for p in MAPS:
        for group in GROUPS:
            v=[p+'_gap_'+b for b in group]
            for width,offset in REGIONS:
                x,h=union(fits,v,width,offset)
                if p=='MV' and width==6. and len(group)==2:
                    V=h.values.T@h.values
                    for i,label in enumerate(h.columns):
                        cov.append(dict(row=label,**dict(zip(h.columns,V[i]))))
                z=summarize(x,h.values,280174+len(joint),DRAWS if width==6. else 9999)
                joint.append(dict(field=p,band='+'.join(group),width=width,offset=offset,**z))
    u=pd.DataFrame(joint)
    u['holm_15']=np.nan
    primary=u.width==6.
    u.loc[primary,'holm_15']=holm(u.loc[primary,'p'].values)
    print(u[u.width==6.][['field','band','value','df','p','peak','p_max','p_q']].round(5).to_string(index=False))
    u.to_csv(OUT/'pr4_gap_joint.csv',index=False,float_format='%.12g')
    pd.DataFrame(cov).to_csv(OUT/'pr4_gap_cov.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    gaps()
