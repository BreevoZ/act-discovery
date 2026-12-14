"""Z100. Test whether the fitted width narrows held-out ACT event forecasts."""
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import t
from . import racs_boundary as r,radio_act_phase as check

MODELS=['base','flag','size','both']
GAINS=[('size','base'),('flag','base'),('both','size'),('both','flag'),('size','flag')]
BANDS=['all','flat','steep']


def features(w,alpha,case,add_nv=True):
    """Use fixed scales. No outcome, training moment, or evaluation moment sets a basis."""
    f=np.log(w.F.values/50.)
    c=np.clip(alpha,-1.8,.9)+.7
    hinge=np.maximum(c-.2,0.)
    u=np.clip(w.D.values,-r.r.b.CAP,r.r.b.CAP)/.1
    a=np.abs(u)
    early=np.log(w.wide.values)/.05
    code=w.code.values
    noise1=np.log(w.noise.values/.25)
    noise2=np.log(w.p_noise.values/.25)
    main=[np.ones(len(f)),f,f**2,c,c*c,f*c,hinge,f*hinge,c*hinge,u,a,
          f*u,f*a,c*u,c*a,early,early**2,early*c,code,code*c,
          noise1,noise2,w.sep.values/2.,w.radius.values/2.,w.p_radius.values/2.,
          (w.p_beam1.values-13.)/3.,(w.p_beam2.values-12.)/3.]
    if add_nv:
        main.extend([w.n_compact.values,w.n_sep.values/4.])
    if case=='flex':
        main.extend([f**3,c**3,f*f*c,c*c*f,u*u,u*u*c,a*hinge,c*code*f,early*f,code*early])
        for j in [-.5,-.2,.05,.35,.65,.95]:
            h=np.maximum(c-j,0.)
            main.extend([h,h*f,h*a])
        for j in [-.6,0.,.7,1.3]:
            main.append(np.maximum(f-j,0.))
    z=w.resolved.values
    m=np.clip(w.metric.values/.05,-3.,3.)
    flag=[z,z*c,z*f,z*hinge]
    size=[m,m*c,m*f,m*hinge,m*m,m*m*c]
    if case=='linear':
        size=size[:4]
    if case=='flex':
        for j in [-1.,-.5,0.,.5,1.,2.]:
            q=np.maximum(m-j,0.)
            size.extend([q,q*c])
    x=[np.column_stack(main+more) for more in [[],flag,size,size+flag]]
    if not all(np.isfinite(h).all() for h in x):
        raise ValueError('predictors')
    return x


def fit(x,y,warm=None):
    if y.min()!=0. or y.max()!=1.:
        raise ValueError('binary label support')
    if warm is None:
        return check.fit(x,y)
    coef=warm.copy()
    ridge=np.eye(x.shape[1])
    ridge[0,0]=0.
    for _ in range(20):
        eta=x@coef
        p=expit(eta)
        u=x.T@(y-p)-ridge@coef
        if abs(u).max()<5.e-8:
            return coef
        h=x.T@((p*(1.-p))[:,None]*x)+ridge
        step=np.linalg.solve(h,u)
        if np.max(abs(step))>2.:
            break
        coef+=step
    return check.fit(x,y)


def predict(designs,y,fold,keep,warm=None):
    """Re-optimize from the model for the same holdout fold. Recheck the score."""
    pred=np.full((len(y),len(designs)),np.nan)
    models={}
    for g in np.unique(fold[keep]):
        test=keep&(fold==g)
        train=keep&(fold!=g)
        for j,x in enumerate(designs):
            key=(g,j)
            beta=fit(x[train],y[train],None if warm is None else warm[key])
            pred[test,j]=x[test]@beta
            models[key]=beta
    if not np.isfinite(pred[keep]).all():
        raise ArithmeticError('prediction')
    return pred[keep],models


def losses(pred,y):
    prob=expit(pred)
    nll=np.logaddexp(0.,pred)-pred*y[:,None]
    return np.stack([nll,(prob-y[:,None])**2,prob],axis=-1)


def average(v,flat):
    return np.stack([v.mean(axis=0),v[flat].mean(axis=0),v[~flat].mean(axis=0)])


def score(pred,y,flat):
    mean=average(losses(pred,y),flat)
    return 1000.*np.stack([mean[:,MODELS.index(base),:2]-mean[:,MODELS.index(model),:2]
                          for model,base in GAINS],axis=1)


def analyze(w,case):
    out={k:[] for k in ['main','fold','grid','delete']}
    alpha=w.A.values
    flat=alpha>=-.5
    y=w.site_on.values
    ra=w.ra.values
    fold=r.s.s.region(ra,72) if case=='contiguous' else r.s.s.region(ra,18)%5
    designs=features(w,alpha,case)
    pred,warm=predict(designs,y,fold,np.ones(len(y),bool))
    point=score(pred,y,flat)
    for j in [-1,*np.unique(fold)]:
        use=np.ones(len(fold),bool) if j==-1 else fold==j
        risk=average(losses(pred[use],y[use]),flat[use])
        for h,band in enumerate(BANDS):
            sel=use&[np.ones(len(flat),bool),flat,~flat][h]
            for k,name in enumerate(MODELS):
                log,brier,prob=risk[h,k]
                out['fold'].append(dict(case=case,band=band,model=name,fold=j,n=sel.sum(),
                     events=y[sel].sum(),log=log,brier=brier,prediction=prob,bias=prob-y[sel].mean()))
    print(case,'full',point[1,:,0],flush=True)
    cache={}
    rows=[]
    for width,phase in r.s.GRID:
        region=r.s.s.region(ra,width,phase)
        ids=np.unique(region)
        samples=[]
        for code in ids:
            keep=region!=code
            key=keep.tobytes()
            if key not in cache:
                p,_=predict(designs,y,fold,keep,warm)
                if not cache:
                    ref,_=predict(designs,y,fold,keep)
                    np.testing.assert_allclose(p,ref,atol=1.e-6,rtol=1.e-7)
                cache[key]=score(p,y[keep],flat[keep])
            samples.append(cache[key])
        v=np.stack(samples)
        se=v.std(axis=0)*np.sqrt(len(ids)-1.)
        crit=t.isf(.0125,len(ids)-1)
        for h,band in enumerate(BANDS):
            for g,(model,base) in enumerate(GAINS):
                for j,rule in enumerate(['log','brier']):
                    primary=int(case=='main' and band=='flat' and g==0 and j==0)
                    info=dict(case=case,band=band,model=model,base=base,rule=rule,primary=primary,
                              width=width,phase=phase,regions=len(ids))
                    x=point[h,g,j]
                    error=se[h,g,j]
                    rows.append(dict(**info,value=x,se=error,low=x-crit*error,high=x+crit*error,
                             min_delete=v[:,h,g,j].min(),max_delete=v[:,h,g,j].max()))
                    if primary:
                        out['delete'].extend(dict(**info,region=k,value=val)
                              for k,val in zip(ids,v[:,h,g,j],strict=True))
    for keys,u in pd.DataFrame(rows).groupby(['band','model','base','rule'],sort=False):
        v=u.iloc[0]
        band,model,base,rule=keys
        out['main'].append(dict(case=case,band=band,model=model,base=base,rule=rule,
            primary=v.primary,minimum=u.regions.min(),value=v.value,se=v.se,max_se=u.se.max(),
            low=u.low.min(),high=u.high.max(),min_delete=u.min_delete.min(),max_delete=u.max_delete.max()))
    out['grid'].extend(rows)
    print(case,len(cache),'refits complete',flush=True)
    return out


def run():
    from concurrent.futures import ThreadPoolExecutor
    w,ok=r.collect()
    cases=['main','contiguous','flex','linear']
    with ThreadPoolExecutor(max_workers=3) as pool:
        batches=list(pool.map(lambda k:analyze(w,k),cases))
    for name in batches[0]:
        rows=[rec for batch in batches for rec in batch[name]]
        r.e.write('forecast_'+name,rows)
        if name=='main':
            print(pd.DataFrame(rows).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
