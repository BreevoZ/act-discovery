"""Z95b. Does the second radio frequency reduce squared errors in other directions?"""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_survivor_pivot as p
from .scatter_regression import grouped

b=p.b
CASES=['main','contiguous','linear','ols','ridge25','controls','clear10','no_cluster','ref24']
NAMES=['base','low','high','both']
COMPARISONS=[('both','low'),('both','high'),('both','base'),('low','base'),('high','base')]


def features(w,tag,case):
    if case not in CASES:
        raise ValueError('specification')
    lo,hi,_,_=p.spectrum(w,tag,'main')
    a,c=np.log(lo/80.),np.log(hi/80.)
    base=[np.ones(len(w))]
    if case=='controls':
        u=np.clip(w.D.values,-b.CAP,b.CAP)/.10
        s=b.b.shape(w)
        base.extend([s[k] for k in ['M','size','p_size','rms','p_rms','sep','p_radius']])
        base.extend([u,abs(u),w.n_compact.values])
    x=np.column_stack([*base,a,c,a*a,c*c,a*c])
    l=list(range(len(base)))
    i=len(base)
    columns=[l,l+[i],l+[i+1],l+[i,i+1]]
    if case!='linear':
        columns[1].append(i+2)
        columns[2].append(i+3)
        columns[3].extend([i+2,i+3,i+4])
    if not np.isfinite(x).all():
        raise ValueError('bad features')
    f=b.s.s.region(w.ra.values,72) if case=='contiguous' else b.s.s.region(w.ra.values)%5
    return x,columns,f,dict(ols=0.,ridge25=25.).get(case,1.)


def solve(train,cols,penalty):
    """Batched ridge fits from independent directional cross-products."""
    g=train[...,cols,:]
    gram=g[...,cols].copy()
    ridge=np.eye(len(cols))*penalty
    ridge[0,0]=0.
    if np.min(gram[...,0,0])<=len(cols):
        raise ValueError('no training support')
    if np.min(np.linalg.eigvalsh(gram+ridge))<=1.e-10:
        raise ValueError('rank')
    return np.linalg.solve(gram+ridge,g)


def blocks(x,y,fold,region):
    """Retain separate sums by fold and region, including for the validation losses."""
    folds,i=np.unique(fold,return_inverse=True)
    groups,j=np.unique(region,return_inverse=True)
    nf,nr=len(folds),len(groups)
    if nf<2 or nr<3 or x.ndim!=2 or y.ndim!=2 or len(x)!=len(y):
        raise ValueError('insufficient folds or sky')
    n,p0=x.shape
    a=np.c_[x,y]
    if not np.all(x[:,0]==1.) or not np.isfinite(a).all():
        raise ValueError('intercept or data')
    # The scores use only the diagonal of the outcome block.
    products=np.c_[(x[:,:,None]*a[:,None,:]).reshape(n,-1),y*y]
    rows=grouped(products,i*nr+j,nf*nr).reshape(nf,nr,-1).transpose(1,0,2)
    total=rows.sum(axis=0,keepdims=True)
    held=np.concatenate([total,total-rows])
    obs=held[:,:,0].sum(axis=1)
    test=held[:,:,:p0*a.shape[1]].reshape(nr+1,nf,p0,a.shape[1])
    square=held[:,:,p0*a.shape[1]:].sum(axis=1)
    train=(1.-np.eye(nf))@test.reshape(nr+1,nf,-1)
    train=train.reshape(test.shape)
    if (obs<=0.).any():
        raise ValueError('empty evaluation')
    return test,train,square,obs,groups


def losses(x,y,columns,penalty,fold,region):
    test,train,square,obs,groups=blocks(x,y,fold,region)
    risk=[]
    for cols in columns:
        beta=solve(train,cols,penalty)[...,x.shape[1]:]
        v=test[...,cols,:]
        inner=v[...,cols]@beta-2.*v[...,x.shape[1]:]
        err=square+(inner*beta).sum(axis=(1,2))
        if np.any(err< -1.e-7):
            raise ArithmeticError('negative SSE')
        risk.append(err/obs[:,None])
    return np.stack(risk),groups


def direct(x,y,columns,penalty,fold,clip=False):
    """Independent design-level check with an augmented least squares solver."""
    pred=np.full((len(columns),*y.shape),np.nan)
    for g in np.unique(fold):
        tr=fold!=g
        if not tr.any():
            raise ValueError('empty training')
        for i,cols in enumerate(columns):
            tx=x[tr][:,cols]
            tz=x[~tr][:,cols].copy()
            if clip:
                tz=np.clip(tz,tx.min(axis=0),tx.max(axis=0))
            reg=np.eye(len(cols))[1:]*np.sqrt(penalty)
            u=np.vstack([tx,reg])
            v=np.vstack([y[tr],np.zeros((len(reg),y.shape[1]))])
            coef=np.linalg.lstsq(u,v,rcond=None)[0]
            out=tz@coef
            if clip:
                out=np.clip(out,y[tr].min(axis=0),y[tr].max(axis=0))
            pred[i,~tr]=out
    if not np.isfinite(pred).all():
        raise ValueError('invalid prediction')
    return pred


def diagnostic(out,meta,y,fold,pred,clip):
    t0=y[:,1]
    guess=pred[:,:,1]
    for g in [None,*np.unique(fold)]:
        use=fold==g if g is not None else np.ones(len(t0),bool)
        truth=t0[use]
        err=truth-guess[:,use]
        loss=(err**2).mean(axis=1)
        for i,name in enumerate(NAMES):
            score=guess[i,use]
            out['risk'].append(dict(**meta,fold=-1 if g is None else g,n=len(truth),model=name,
                    mse=loss[i],mae=np.mean(abs(err[i])),bias=err[i].mean(),
                    r2=1.-loss[i]/loss[0],mean=score.mean(),sd=score.std(),
                    minimum=score.min(),maximum=score.max(),
                    clipped=np.mean((truth-clip[i,use,1])**2)))
    for i,model in enumerate(NAMES[:-1]):
        benefit=(t0-guess[i])**2-(t0-guess[-1])**2
        idx=np.argsort(-abs(benefit))
        out['influence'].append(dict(**meta,reference=model,n=len(t0),value=benefit.mean(),
                  positive=np.mean(benefit>0.),largest=benefit.max(),smallest=benefit.min(),
                  omit1=benefit[idx[1:]].mean(),omit10=benefit[idx[10:]].mean(),
                  omit100=benefit[idx[100:]].mean(),
                  top10=np.sum(abs(benefit[idx[:10]]))/np.sum(abs(benefit))))


def estimate(w,z,tag,case,out):
    a,y,labels=p.sample(w,z,tag,case if case in p.CASES else 'main')
    x,cols,fold,ridge=features(a,tag,case)
    pred=direct(x,y,cols,ridge,fold)
    np.testing.assert_allclose(pred[:,:,1],pred[:,:,-2]-pred[:,:,-1],atol=1.e-9)
    meta=dict(sample=tag,case=case)
    diagnostic(out,meta,y,fold,pred,direct(x,y,cols,ridge,fold,True))
    blind=((y-pred)**2).mean(axis=1)
    grid=[]
    for width,offset in b.s.GRID:
        region=b.s.s.region(a.ra.values,width,offset)
        risk,groups=losses(x,y,cols,ridge,fold,region)
        np.testing.assert_allclose(risk[:,0],blind,atol=1.e-9,rtol=1.e-9)
        k=len(groups)
        crit=t.isf(.0125,k-1)
        for model,base in COMPARISONS:
            r=risk[NAMES.index(base)]
            delta=r-risk[NAMES.index(model)]
            se=delta[1:].std(axis=0)*np.sqrt(k-1.)
            for j,(layer,radius,slot) in enumerate(labels):
                if j!=1 and not (tag=='north' and case=='main' and
                                 model=='both' and base!='base'):
                    continue
                d=delta[0,j]
                record=dict(**meta,model=model,reference=base,layer=layer,radius=radius,
                            slot=slot,n=len(a),width=width,offset=offset,regions=k)
                grid.append(dict(**record,value=d,se=se[j],fraction=d/r[0,j],
                              low=d-crit*se[j],high=d+crit*se[j],
                              min_delete=delta[1:,j].min(),max_delete=delta[1:,j].max()))
                if j==1 and case=='main' and tag=='north' and model=='both' and base!='base':
                    out['delete'].extend(dict(**record,region=g,value=h) for g,h in
                                         zip(groups,delta[1:,j],strict=True))
    out['grid'].extend(r for r in grid if r['layer']=='y4' and r['radius']==2.1 and r['slot']=='pair')
    for keys,v in pd.DataFrame(grid).groupby(['model','reference','layer','radius','slot'],sort=False):
        model,ref,layer,rad,slot=keys
        primary=int(tag=='north' and case=='main' and model=='both' and ref!='base' and
                    layer=='y4' and rad==2.1 and slot=='pair')
        t0=v.iloc[0]
        out['main'].append(dict(**meta,model=model,reference=ref,layer=layer,radius=rad,slot=slot,
                   n=len(a),primary=primary,value=t0.value,fraction=t0.fraction,se=t0.se,
                   max_se=v.se.max(),minimum=v.regions.min(),low=v.low.min(),high=v.high.max(),
                   min_delete=v.min_delete.min(),max_delete=v.max_delete.max()))


def run():
    w,z=b.d.collect()
    w=b.enrich(w)
    out={k:[] for k in ['risk','main','influence','grid','delete']}
    for tag in p.SAMPLES:
        for case in CASES if tag=='north' else ['main','linear','contiguous']:
            estimate(w,z,tag,case,out)
        print(tag,'complete',flush=True)
    for k,rows in out.items():
        b.d.write('predict_'+k,rows)
    print(pd.DataFrame(out['main']).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
