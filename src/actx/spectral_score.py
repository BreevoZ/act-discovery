"""Changed y maps, angular passbands and local controls for the frozen score."""
import numpy as np
import pandas as pd
from .external_stats import learn,Experiment,OUT,test_sample,terms
from .spectral_maps import read,inputs,PRESSURE,BANDS


def covariances(a,field,k,coef,variant,options):
    out=[]
    for name,v in field.items():
        # Joint contrasts are linear, so carry the exact difference per object.
        stats=test_sample(a,v,k,**options)
        value=terms(stats,coef)[0]
        out.append(dict(variant=variant,field=name,n=stats.N,blocks=stats.G,strata=len(stats.strata),
                        **{j:value[j] for j in ['value','se','p','joint_se','effective','sd']}))
    return pd.DataFrame(out)


def run():
    coef=learn(Experiment())[0]
    a,g=inputs()
    k=a.external.values
    area=k&(g['baseline_mask']>.99)
    f=read(a)
    out=[]
    maps={}
    for name in PRESSURE:
        if name=='triple':
            continue
        y=g[name]
        for j,key in enumerate(['core','mid','broad','R0_1.5','R1.5_3','R3_5','R5_8','R8_12','R12_16.5']):
            v=y[:,j]-y[:,2] if j<2 else y[:,j]
            maps[name+'_'+key]=v
            if name not in ['cib4','tsznull']:
                maps['delta_'+name+'_'+key]=v-maps['cib4_'+key]
    harmonic={}
    for band in BANDS:
        for name in PRESSURE+['baseline','tonly','polonly','curl','diff_f150_f090']:
            key=name+'_'+band
            harmonic[key]=f[key].values
            if name in PRESSURE and name not in ['cib4','tsznull']:
                harmonic['delta_'+key]=harmonic[key]-harmonic['cib4_'+band]
    for tag,opt in [('base',{}),('local',dict(local=2.)),('local6',dict(local=6.))]:
        # Reuse the residual of the same optical mark across all outputs through its matrix.
        # Geographic score of covariance per standardized optical unit.
        for name,values,keep in [('angular',harmonic,area),('aperture',maps,k)]:
            q=fast(a,values,keep,coef,tag+'_'+name,**opt)
            sample={key:values[key] for key in list(values)[::13]}
            direct=covariances(a,sample,keep,coef,tag,opt)
            for key in ['value','se','p','joint_se','sd']:
                np.testing.assert_allclose(direct[key],q[::13][key],atol=1.e-10)
            out.append(q)
            print(tag,name,len(values),flush=True)
    pd.concat(out).to_csv(OUT/'spectral_score.csv',index=False,float_format='%.12g')


def fast(a,obs,k,coef,variant,local=False):
    from .external_stats import strata,sky_blocks,OPTICAL,term
    from .response_stats import add
    x=a[k]
    h=strata(x)
    if local:
        h=h+100000*sky_blocks(x.ra.values,x.dec.values,float(local))
    _,g=np.unique(h,return_inverse=True)
    _,b=np.unique(sky_blocks(x.ra.values,x.dec.values),return_inverse=True)
    n=len(x)
    B=b.max()+1
    sp=g.max()+1
    opt=x[OPTICAL].values
    X=opt-add(g,opt,sp)[g]/np.bincount(g)[g,None]
    C=X.T@X/n
    weights=coef[:,0,:]
    sd=np.sqrt(np.einsum('bi,ij,bj->b',weights,C,weights))
    z=X@weights[0]/sd[0]
    correction=add(b,.5*(z*z+1.)/n,B)
    records=[]
    keys=list(obs)
    for i in range(0,len(keys),10):
        names=keys[i:i+10]
        vals=np.column_stack([obs[key][k] for key in names])
        v=vals-add(g,vals,sp)[g]/np.bincount(g)[g,None]
        mu=(weights/sd[:,None])@(X.T@v/n)
        scores=add(b,v*z[:,None]/n,B)-correction[:,None]*mu[0]
        for j,key in enumerate(names):
            value=term(mu[0,j],scores[:,j],mu[:,j])
            records.append(dict(variant=variant,field=key,n=n,blocks=B,strata=sp,sd=sd[0],**value))
    return pd.DataFrame(records)


if __name__=='__main__':
    run()

