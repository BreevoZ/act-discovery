"""V4. Does a point response predict the second aperture or band of each field?"""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t
from .scale_fields import KEYS,PROFILES,EDGES,NATIVE_EDGES,BINS,BEAM,bands,beam_response,inputs
from .matched_maps import load,COHORTS,Y
from .matched_analysis import basic,OUT,holm
from .trace_analysis import fit,RANKS
from .balance import joint
from .bridge_measure import atomic
from .scale_fields import FOLDER


def aperture_ratio(sigma=BEAM):
    h=1./(np.array([.75,1.5,3.])**2+sigma**2)
    return (h[1]-h[2])/(h[0]-h[2])


def band_ratio(sigma=BEAM):
    h=beam_response(bands(),sigma)
    return h[:2].sum()/h[3:].sum()


def support(g):
    return g['cibdeproj_mask']>.99


def fields(a,g,keys=KEYS,include_native=True):
    values={}
    errors=[]
    if include_native:
        for key in Y:
            p=g[key]
            v={f'ann{i}':p[:,i+3] for i in range(6)}
            v.update(core=p[:,0]-p[:,2],mid=p[:,1]-p[:,2])
            v['resolved']=v['mid']-aperture_ratio()*v['core']
            values.update({key+'_'+k:q for k,q in v.items()})
    eta=band_ratio()
    for key in keys:
        v=inputs(a,key)
        w=np.array([v[k] for k in BINS])
        v['long']=w[:2].sum(axis=0)
        v['short']=w[3:].sum(axis=0)
        v['broad']=w.sum(axis=0)
        v['extended']=v['long']-eta*v['short']
        previous=g[key+'_long_beam']
        delta=abs(previous-v['long'])
        error=delta.max()
        np.testing.assert_allclose(v['long'],previous,atol=max(1.e-11,2.e-8*np.std(previous)))
        errors.append(dict(key=key,max_error=error,rms=np.std(delta),dispersion=np.std(previous)))
        values.update({key+'_'+k:q for k,q in v.items()})
    return pd.DataFrame(values),errors


def envelope(scores,seed,draws=19999):
    s=scores/np.linalg.norm(scores,axis=0)
    rng=np.random.default_rng(seed)
    t=[]
    for i in range(0,draws,1000):
        v=rng.integers(0,2,size=(min(draws-i,1000),len(s)))*2.-1.
        t.append(np.abs(v@s).max(axis=1))
    return np.quantile(np.concatenate(t),.95)


def profile(f,cohort,order,key,kind,seed):
    edges=NATIVE_EDGES if kind=='ann' else EDGES
    j=[f.names.index(key+'_'+kind+str(i)) for i in range(len(edges)-1)]
    m,se=f.mean[j],f.se[j]
    s=f.scores[:,j]
    crit=envelope(s,seed)
    return pd.DataFrame(dict(cohort=cohort,ordering=order,field=key,window=kind,
                    inner=edges[:-1],outer=edges[1:],value=m,se=se,
                    lo=m-crit*se,hi=m+crit*se,critical=crit,draws=19999,seed=seed))


def analyze(name,a,y,variant,seed):
    res,info=fit(a,y)
    prim=[]
    plots=[]
    tabs=[]
    for label,f in res.items():
        if variant=='base':
            tests=[]
            if label in ['M','M_at_B']:
                tests.append(('baseline_extended',-1.))
            if label=='M':
                tests.append(('cib4_resolved',1.))
            for field,sign in tests:
                j=f.names.index(field)
                v=f.mean[j]/f.se[j]
                prim.append(dict(cohort=name,ordering=label,field=field,n=len(a),blocks=len(f.block),
                                 estimate=f.mean[j],se=f.se[j],t=v,p=t.sf(sign*v,len(f.block)-1)))
            for key in PROFILES:
                for kind in ['long','full']:
                    plots.append(profile(f,name,label,key,kind,seed))
            for key in Y:
                plots.append(profile(f,name,label,key,'ann',seed))
        z=f.table()
        subset=~z.field.str.contains(r'(?:ann|full|long)[0-9]+$')
        tabs.append(z.loc[subset,['field','estimate','se','t','p','lo','hi','frac_max','effective']]
                    .assign(cohort=name,ordering=label,sample=variant,n=len(a)))
    matrix,score,block=joint(list(res.values()),list(y))
    atomic(FOLDER/f'contrast_{name}_{variant}.npz',names=np.asarray(list(y)),orders=np.array(list(res)),
           block=block,mean=matrix,scores=score)
    return prim,plots,tabs


def run():
    start=monotonic()
    prim=[]
    repro=[]
    profiles=[]
    diagnostics=[]
    print('eta_y',aperture_ratio(),'eta_k',band_ratio(),flush=True)
    for i,name in enumerate(COHORTS):
        a,g=load(name)
        k=basic(a)
        q=a[k].reset_index(drop=True)
        v={key:h[k] for key,h in g.items()}
        names=[key for key in KEYS if key!='cibdeproj']
        data,errs=fields(q,v,keys=names)
        repro.extend(dict(cohort=name,**e) for e in errs)
        for tag,mask in [('base',np.ones(len(q),bool)),('deep',v['mask_60']>.99),
                         ('clean',q.sources.values&q.inpaint.values),('cib',support(v))]:
            u=q[mask].reset_index(drop=True)
            y=data if tag=='base' else data[[key for key in data if key.endswith(
                ('_extended','_resolved','_core','_mid','_short','_long','_broad'))]][mask].reset_index(drop=True)
            if tag=='cib':
                z,errs=fields(u,{key:h[mask] for key,h in v.items()},['cibdeproj'],False)
                y=pd.concat([y,z],axis=1)
                repro.extend(dict(cohort=name,**e) for e in errs)
            t0,p0,d0=analyze(name,u,y,tag,391071+i)
            prim+=t0
            profiles+=p0
            diagnostics+=d0
            print(name,tag,len(y),round(monotonic()-start,1),flush=True)
    result=pd.DataFrame(prim)
    assert len(result)==12
    result['holm12']=holm(result.p)
    print(result.round(7).to_string(index=False))
    for key,r in [('primary',result),('profiles',pd.concat(profiles)),('contrast',pd.concat(diagnostics)),
                  ('verify',pd.DataFrame(repro))]:
        r.to_csv(OUT/('scale_'+key+'.csv'),index=False,float_format='%.12g')


if __name__=='__main__':
    run()
