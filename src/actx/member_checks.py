"""Screen selection, angular scale and foreground sensitivities in O."""
import numpy as np
import pandas as pd
from .member_maps import inputs
from .member_environment import read
from .mark_stats import PRIMARY,run,observables,refit,covariance,sums,local_residual
from .mark_analysis import joint
from .member_risk import risk
from .member_local import slope
from .fetch import ROOT
from .inference import random_sign_p

OUT=ROOT/'results'


def variants(a,lens,model):
    use=lens['baseline_mask']>.99
    cases=[('primary',use,{}),('shifted',use,dict(offset=3.)),('wide',use,dict(width=12.)),
           ('narrow',use,dict(dz=.025,dm=.025,min_n=15)),('coarse',use,dict(dz=.1,dm=.1)),
           ('tails',use,dict(top=True)),('logN',use,dict(continuous=True)),
           ('control_S',use,dict(nuisance=('S',))),('control_bcg',use,dict(nuisance=('bcg',))),
           ('control_both',use,dict(nuisance=('S','bcg'))),
           ('local',use,dict(area=15.,dz=.1,dm=.1,min_n=15))]
    tests=[('with_i',a.source==1),('without_i',a.source==2),('north',a.dec>=0.),('south',a.dec<0.),
           ('dec30',a.dec< -30.),('low_z',a.z<=.9),('high_z',a.z>.9),
           ('low_mass',a.mass<1.5),('middle_mass',a.mass.between(1.5,2.,inclusive='left')),
           ('high_mass',a.mass>=2.),('N7',a.Ngal>=7),('N9',a.Ngal>=9),('N12',a.Ngal>=12),
           ('mask30',lens['mask_30']>.99),('mask60',lens['mask_60']>.99),
           ('cib_lens',lens['cibdeproj_mask']>.99),('source',a.sources),('inpaint',a.inpaint),
           ('all_clean',a.sources&a.inpaint),('no_act5',model['act']>=5.),('no_act10',model['act']>=10.),
           ('iso3',model['nearest']>=3.),('iso5',model['nearest']>=5.),
           ('iso5_z',model['nearest_z']>=5.),('iso10_z',model['nearest_z']>=10.),
           ('near5_z',model['nearest_z']<5.)]
    for name,mask in tests:
        cases.append((name,use&np.asarray(mask),{}))
    return cases


def measures(a,lens,y,model):
    obs=observables(a,y,lens)
    for k in ['neighbors','target','projected','redshift']:
        obs[k]=model[k]
    obs['corrected']=obs.cib4_contrast-obs.neighbors
    obs['near_act']=(model['act']<5.).astype(float)
    obs['near_z']=(model['nearest_z']<5.).astype(float)
    obs['near_sky']=(model['nearest']<5.).astype(float)
    for k in ['sources','inpaint']:
        obs[k]=a[k].astype(float)
    obs['dust_diff']=obs.cib4_contrast-obs.y4_contrast
    obs['beta_diff']=obs.cib4_contrast-obs.cib2_contrast
    obs['broad_sub']=obs.cib4_broad-obs.cib4_a5
    obs['core_sub']=obs.cib4_core-obs.cib4_a5
    for v in [3.,5.,10.]:
        obs[f'clip_{v:.0f}']=obs.cib4_contrast.clip(-v,v)
    obs['clip_lens']=obs.baseline_main.clip(-.5,.5)
    return obs


def checks(a,lens,obs,model):
    tests=[]
    contrasts=[]
    stat=[]
    for tag,mask,opt in variants(a,lens,model):
        fs=obs if tag=='cib_lens' else obs.drop(columns='cibdeproj_main')
        df,p,meta=run(a,fs,mask,tag,score='logN',**opt)
        tests.append(df)
        k,g,X,Z,pct,blocks=meta
        if tag=='primary':
            cols=PRIMARY+['y4_contrast','tsznull_contrast','curl_main','polonly_main','cib2_contrast','corrected']
            Y=fs[cols].values[k]
            y=local_residual(g,X,Y)
            _,b=np.unique(blocks,return_inverse=True)
            u=sums(b.ravel(),p['w'][:,None]*y)
            signs=random_sign_p(u,199999,871917)
            ld=refit(g,X,Z,Y,blocks,True,a.logN.values[k])
            for j,col in enumerate(cols):
                stat.append(dict(quantity=col,sign_p=signs[j],refit=np.sqrt(covariance(np.vstack([p['w']@Y,ld]))[j,j]),
                                 leave_min=ld[:,j].min(),leave_max=ld[:,j].max()))
            compare=[('pressure_lensing','cib4_contrast','baseline_main'),
                     ('temperature_polarization','tonly_main','polonly_main'),
                     ('wide_low','baseline_wide','baseline_low'),('old_new','cib_contrast','cib4_contrast'),
                     ('variant_beta','cib4_contrast','cib2_contrast'),('ordinary_clean','y4_contrast','cib4_contrast')]
            c=joint(p,fs,compare)
            contrasts.append(c[~((c.comparison=='pressure_lensing')&(c.kind=='raw'))])
        if tag=='cib_lens':
            contrasts.append(joint(p,fs,[('cib_baseline','cibdeproj_main','baseline_main')]))
    results=pd.concat(tests,ignore_index=True)
    results.to_csv(OUT/'member_checks.csv',index=False,float_format='%.11g')
    pd.concat(contrasts,ignore_index=True).to_csv(OUT/'member_joint.csv',index=False,float_format='%.11g')
    pd.DataFrame(stat).to_csv(OUT/'member_deletes.csv',index=False,float_format='%.11g')
    print('Association slopes',results[results.quantity=='cib4_contrast'][['variant','n','estimate','se']].round(6).to_string(index=False),flush=True)


def prediction(a,lens,obs,model):
    table=[]
    for tag,mask,opt in variants(a,lens,model):
        if tag not in ['primary','with_i','without_i','N9','low_z','high_z','all_clean','no_act10','wide','shifted']:
            continue
        _,_,meta=run(a,obs[PRIMARY],mask,tag,score='logN')
        k=meta[0]
        out,_=risk(a.iloc[k],obs[PRIMARY+['y4_contrast','polonly_main','tsznull_contrast','corrected']].iloc[k],
                   tag,**opt)
        table.append(out)
    pd.concat(table,ignore_index=True).to_csv(OUT/'member_risk_checks.csv',index=False,float_format='%.11g')


def local(a,lens,obs,model):
    keys=PRIMARY+['cib4_a5','y4_contrast','cib2_contrast','cib_contrast','tsznull_contrast','corrected',
                  'dust_diff','beta_diff','baseline_long','curl_main','polonly_main','diff_f150_f090_main']
    planes=[]
    for tag,mask,opts in variants(a,lens,model):
        if tag in ['primary','with_i','without_i','inpaint','all_clean','no_act10','N9','iso5_z','cib_lens']:
            cols=keys+['cibdeproj_main'] if tag=='cib_lens' else keys
            part=slope(a,obs[cols],mask,tag,interaction=True)
            planes.append(part)
    pd.concat(planes,ignore_index=True).to_csv(OUT/'member_foregrounds.csv',index=False,float_format='%.11g')


if __name__=='__main__':
    a,y,lens=inputs()
    model=read(a)
    data=measures(a,lens,y,model)
    checks(a,lens,data,model)
    local(a,lens,data,model)
    prediction(a,lens,data,model)
