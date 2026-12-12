"""Y1. Survey and sky sensitivity of the matched-sample cross-instrument forecast."""
from time import monotonic
import numpy as np
import pandas as pd
from .transfer_score import (load,training,build,sample,describe,LABELS,OUT,pair_risk,check)
from .tomo_checks import variants
from .tomo_analysis import prepared,calibrations
from .tomo_fit import gain,folds


def setup(a,b,u,r):
    """Return a calibration, a tracer matrix and a Planck label column for each check."""
    keep=r.valid.values
    for name,config in variants(a,b):
        if name in ['deep_both','good_both']:
            continue
        inputs={k:config[k] for k in ['choice','band','train','split','name'] if k in config}
        X,y,good,fit,diff=prepared(a,u,**inputs)
        args={k:config[k] for k in ['in_sample','buffer'] if k in config}
        cal=calibrations(u,X,y,config.get('correct',False),fit,diff,**args)
        band=config.get('band','long')
        if band=='both':
            band='long'
        key='MV_'+band
        yield name,X,y,fit,cal,key
    X,y,fit,diff,cal=training(a,u)
    for key,t in [('ACT_valid',y),('PR4',r.MV_long.values),('difference',r.MV_long.values-y)]:
        c=calibrations(u,X,t,False,fit&keep,diff)
        yield key,X,t,fit&keep,c,'MV_long'
    for label in ['TT_long','PP_long','MV_sub','MV_add','MV_to400','MV_mf']:
        yield label,X,y,fit,cal,label


def fit(a,X,k,z,cal,meta,name='M_at_B',style='spline'):
    q=a[k].reset_index(drop=True)
    order='logM' if name.startswith('M') else 'bcg'
    d=build(q,order,style=style if '_at_' in name else 'raw',retain=True)
    x=X[:len(a)][k]
    truth=z[k]
    f=pair_risk(cal,d,q,x,truth)
    check(cal,d,q,x,truth,f)
    return [dict(**meta,ordering=name,**r) for r in describe(d,f)]


def cuts(a,r):
    return dict(clear30=r.clearance>30.,clear60=r.clearance>60.,
                more3=r.guard>3.,more5=r.guard>5.,more10=r.guard>10.,
                depth=(a.guard8>.8)&(a.guard30>.85),small=a.Ngal<=7,big=a.Ngal>=8,
                source1=a.source==1,source2=a.source==2,
                latitude=a.dec>20.,equator=a.dec<=20.,
                central=a.ref.notna(),coincident=(abs(a.z-a.ref)/(1.+a.ref)<.005))


def run():
    start=monotonic()
    a,b,u,r=load()
    n=len(a)
    r['MV_sub']=r.MV_long-r.MV_mf
    r['MV_add']=r.MV_long+r.MV_mf
    e=r.iloc[:n]
    rows=[]
    risks=[]
    exclusions=[]
    for name,X,y,fitmask,cal,key in setup(a,b,u,r):
        q=fitmask&r.valid.values
        risks.append(dict(variant=name,footprint='train',**gain(cal,u.block.values[fitmask],X[fitmask],y[fitmask])))
        risks.append(dict(variant=name,footprint='common',**gain(cal,u.block.values[q],X[q],r[key].values[q])))
        for label in LABELS:
            k=sample(a,e,label)
            meta=dict(cohort=label,area='distant',variant=name)
            rows.extend(fit(a,X,k,e[key].values,cal,meta))
            if name=='base':
                for code,g in cuts(a,e).items():
                    z=k&g.values
                    if z.sum()<1500 or z.sum()==k.sum():
                        exclusions.append(dict(cohort=label,variant=code,n=z.sum(),
                            reason='low count' if z.sum()<1500 else 'identical targets'))
                        continue
                    try:
                        rows.extend(fit(a,X,z,e[key].values,cal,dict(meta,variant=code)))
                    except ValueError as error:
                        if str(error)!='Tilt reached zero':
                            raise
                        exclusions.append(dict(cohort=label,variant=code,n=z.sum(),reason=str(error)))
                        rows.extend(fit(a,X,z,e[key].values,cal,dict(meta,variant=code+'_linear'),style='linear'))
                for rank in ['M','B','B_at_M']:
                    rows.extend(fit(a,X,k,e[key].values,cal,meta,rank))
                for region in ['joint','all']:
                    z=sample(a,e,label,region)
                    rows.extend(fit(a,X,z,e[key].values,cal,dict(meta,area=region)))
                    if region=='joint':
                        rows.extend(fit(a,X,z,y[:n],cal,dict(meta,area=region,variant='act')))
                        rows.extend(fit(a,X,z,e[key].values-y[:n],cal,dict(meta,area=region,variant='gap')))
        if name in ('base','PR4'):
            print(name,round(monotonic()-start,1),flush=True)
    df=pd.DataFrame(rows)
    primary=pd.read_csv(OUT/'transfer_primary.csv')
    h=df.query('area=="distant" & variant=="base" & ordering=="M_at_B"')
    np.testing.assert_allclose(h[['value','se']],primary[['value','se']],atol=1.e-11)
    df.to_csv(OUT/'transfer_checks.csv',index=False,float_format='%.12g')
    pd.DataFrame(risks).to_csv(OUT/'transfer_risk.csv',index=False,float_format='%.12g')
    pd.DataFrame(exclusions).to_csv(OUT/'transfer_exclusions.csv',index=False)
    s=df.query('ordering=="M_at_B" & quantity=="gain"')
    print(s[s.variant.isin(['base','PR4','cross_gram','difference','TT_long','PP_long','act','gap',
                            'band_low','band_middle','band_both','clear60','more5','depth'])][[
        'cohort','area','variant','support','value','se','t']].round(6).to_string(index=False))


if __name__=='__main__':
    run()
