"""N. Two primary slopes and preplanned and exploratory stability checks."""
import numpy as np
import pandas as pd
from . import lensing,mark_pressure,mark_model
from .fetch import ROOT,DERIVED
from .mark_sample import sample
from .mark_stats import PRIMARY,observables,run,refit,covariance
from .bridge_measure import atomic

OUT=ROOT/'results'


def inputs():
    a=sample()
    lens=lensing.read(a)
    y=mark_pressure.read(a)
    model=mark_model.read(a)
    obs=observables(a,y,lens)
    for key in ['target','neighbors','redshift','projected']:
        obs[key]=model[key]
    obs['corrected']=obs.cib4_contrast-obs.neighbors
    obs['excess']=obs.corrected-obs.target
    obs['near_act']=(model['act']<5.).astype(float)
    obs['near_z']=(model['nearest_z']<5.).astype(float)
    for key in ['inpaint','sources']:
        obs[key]=a[key].astype(float)
    return a,lens,obs,model


def variants(a,lens,model):
    kc=lens['baseline_mask']>.99
    primary=a.primary.values&kc
    small=(a.spec.values==1)&(a.mass.values<.70)&kc
    phot=(a.spec.values==0)&kc
    cases=[('primary',primary,{}),('shifted',primary,dict(offset=3.)),
           ('wide_cells',primary,dict(width=12.)),('narrow',primary,dict(dz=.025,dm=.025,min_n=15)),
           ('coarse',primary,dict(dz=.1,dm=.1)),('rank_tails',primary,dict(top=True)),
           ('unranked',primary,dict(continuous=True)),('bcg',primary,dict(nuisance=('bcg',))),
           ('richness',primary,dict(nuisance=('bcg','logN'))),
           ('local',primary,dict(area=30.,dz=.1,dm=.1,min_n=15)),
           ('low_mass_spec',small,{}),('low_mass_photo',phot&(a.mass.values<.7),{}),
           ('middle_photo',phot&(a.mass.values>=.7),{})]
    tests=[('mask15',lens['mask_15']>.99),('mask30',lens['mask_30']>.99),('mask60',lens['mask_60']>.99),
           ('cib_lens',lens['cibdeproj_mask']>.99),('sources',a.sources),('inpaint',a.inpaint),
           ('strict',a.sources&a.inpaint),('low_z',a.z<.4),('high_z',a.z>=.4),
           ('mass_07_1',a.mass<1.),('mass_1_15',a.mass.between(1.,1.5,inclusive='left')),
           ('mass_15_2',a.mass.between(1.5,2.,inclusive='left')),('mass_2_3',a.mass>=2.),
           ('north',a.dec>0.),('south',a.dec<=0.),('with_i',a.source==1),('without_i',a.source==2),
           ('no_act5',model['act']>=5.),('no_act10',model['act']>=10.),
           ('iso3',model['nearest']>=3.),('iso4',model['nearest']>=4.),
           ('iso5',model['nearest']>=5.),('iso6',model['nearest']>=6.),
           ('iso5_z',model['nearest_z']>=5.),('iso10_z',model['nearest_z']>=10.),
           ('neighbor5_z',model['nearest_z']<5.)]
    for tag,q in tests:
        cases.append((tag,primary&np.asarray(q),{}))
    # The original 8 arcmin test retained no strata with 30 members.
    cases.append(('iso8_coarse',primary&(model['nearest']>=8.),dict(dz=.1,dm=.1,min_n=15)))
    return cases


def extra(tag,p,meta,obs,a):
    k,g,X,Z,pct,blocks=meta
    fields=['cib4_contrast','baseline_main','corrected','excess','tsznull_contrast','curl_main']
    Y=obs[fields].values[k]
    names=list(obs)
    j=[names.index(field) for field in fields]
    full=p['slope'][j]
    rows=[]
    for rank in [False,True]:
        leave=refit(g,X,Z,Y,blocks,recompute_rank=rank,ranks=a.S.values[k])
        se=np.sqrt(np.diag(covariance(np.vstack([full,leave]))))
        for l,field in enumerate(fields):
            rows.append(dict(variant=tag,quantity=field,rerank=rank,estimate=full[l],delete_se=se[l],
                             leave_min=leave[:,l].min(),leave_max=leave[:,l].max()))
    return pd.DataFrame(rows)


def joint(p,obs,labels):
    n=len(obs.columns)
    u=np.r_[p['slope'],p['mean']]
    cov=p['cov']
    names=list(obs.columns)+['mean_'+key for key in obs.columns]
    rows=[]
    for tag,a,b in labels:
        i,j=names.index(a),names.index(b)
        w=np.zeros_like(u)
        w[i]=1.
        w[j]=-1.
        for kind in ['raw','fraction']:
            if kind=='fraction':
                w[i]=1/u[i+n]
                w[j]=-1/u[j+n]
                w[i+n]=-u[i]/u[i+n]**2
                w[j+n]=u[j]/u[j+n]**2
            x=w[:n]@u[:n]
            se=np.sqrt(w@cov@w)
            rows.append(dict(comparison=tag,kind=kind,a=a,b=b,estimate=x,se=se,lo=x-1.96*se,hi=x+1.96*se))
    return pd.DataFrame(rows)


def main():
    a,lens,obs,model=inputs()
    rows=[]
    extras=[]
    comparisons=[]
    for tag,mask,opts in variants(a,lens,model):
        data=obs if tag=='cib_lens' else obs.drop(columns='cibdeproj_main')
        df,p,meta=run(a,data,mask,tag,**opts)
        rows.append(df)
        high=df.quantity.isin(PRIMARY+['corrected'])
        print(tag,df.n.iloc[0],df.loc[high,['estimate','se']].values.round(7).tolist(),flush=True)
        if tag=='primary':
            k,g,X,Z,pct,block=meta
            labels=list(data)+['mean_'+c for c in data]
            pd.DataFrame(p['cov'],index=labels,columns=labels).to_csv(OUT/'mark_cov.csv',float_format='%.12g')
            atomic(DERIVED/'mark_primary.npz',index=k,ids=a.id.values[k],weight=p['w'],s=g,Z=Z,X=X,
                   cells=p['cells'],pct=pct,blocks=block,scores=p['score'],labels=np.array(labels))
            check=[('pressure_lensing','cib4_contrast','baseline_main'),('ordinary_clean','y4_contrast','cib4_contrast'),
                   ('older_clean','cib_contrast','cib4_contrast'),('temp_pol','tonly_main','polonly_main'),
                   ('small_large','baseline_wide','baseline_low'),('observed_model','cib4_contrast','target'),
                   ('corrected_model','corrected','target')]
            comparisons.append(joint(p,data,check))
            print(df[high].to_string(index=False),flush=True)
        if tag=='cib_lens':
            comparisons.append(joint(p,data,[('cib_baseline','cibdeproj_main','baseline_main')]))
        if tag in ['primary','wide_cells','shifted']:
            extras.append(extra(tag,p,meta,data,a))
    all_stats=pd.concat(rows,ignore_index=True)
    all_stats.to_csv(OUT/'mark_stats.csv',index=False,float_format='%.11g')
    pd.concat(extras,ignore_index=True).to_csv(OUT/'mark_deletes.csv',index=False,float_format='%.11g')
    both=pd.concat(comparisons,ignore_index=True)
    both=both[~((both.comparison=='pressure_lensing')&(both.kind=='raw'))]
    both.to_csv(OUT/'mark_joint.csv',index=False,float_format='%.11g')


if __name__=='__main__':
    main()
