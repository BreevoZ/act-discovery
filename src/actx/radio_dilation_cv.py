"""Z73c. Out-of-region conditional forecasts for flux composition and calibration."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import radio_dilation as a

q,s,d=a.q,a.s,a.d
CASES=['main','cubic','quartic','curve']


def held(model,names,test,free=None):
    """No held-out labels enter the fit, including its initialization."""
    train=~test
    w,_,_=model.fit(train,free=free)
    nr=sum(k.startswith('row') for k in names)
    # A row wholly missing on the training side gets the common slope
    # of a separate pooled training fit. Record every extrapolation.
    mass=(model.k*train)@model.design[:,0,:nr]
    miss=mass==0.
    if miss.any():
        common=model.design.copy()
        common[:,0,0]=1.
        reduced=np.r_[0,nr:len(names)]
        if not hasattr(model,'pooled'):
            model.pooled=q.Profile(model.keys[model.ids],model.u,model.y,common[:,:,reduced])
        pooled=model.pooled
        mask=None if free is None else free[reduced]
        w[:nr][miss]=pooled.fit(train,free=mask)[0][0]
    unseen=(model.design[:,0,:nr]@miss)>0.
    if np.any(unseen&train&(model.k>0)):
        raise ArithmeticError('untrained region')
    return w,unseen


def errors(model,theta,index):
    """Direct evaluation at validation components. No flux quadrature."""
    use=index[model.ids]
    f=(model.design@theta)[model.ids[use]]
    z=(q.powers(model.u[use],model.d)*f).sum(axis=1)
    key=model.ids[use]
    local=np.unique(key,return_inverse=True)[1]
    n=np.bincount(local)
    prob=np.exp(z)
    count=np.bincount(local,prob)
    y=model.y[use]
    k=np.bincount(local,y)
    pred=prob*(k/count)[local]
    if not np.isfinite(pred).all():
        raise ArithmeticError('validation normalization')
    score=np.bincount(local,y*z)-k*np.log(count/n)
    return use,pred,score


def folds(model,names,group,free):
    """Leave out each test region, and refit those predictions in every deletion.

    A double holdout is used in both directions. For the two predictions the
    training complement is identical. Compute that fit just once.
    """
    keys,idx=np.unique(group,return_inverse=True)
    m=len(keys)
    score=np.zeros(m)
    dropped=np.zeros((m,m))
    predicted=np.empty(len(model.y))
    missing=np.zeros(m)
    for j in range(m):
        test=idx==j
        w,unseen=held(model,names,test,free)
        missing[j]=np.sum(model.n[unseen&test])
        valid,y,z=errors(model,w,test)
        predicted[valid]=y
        direct=model.evaluate(w,np.ones(len(idx))).scores[test]
        np.testing.assert_allclose(z,direct,rtol=1.e-9,atol=1.e-8)
        score[j]=z.sum()
        for k in range(j):
            omit=(idx==k)|test
            both,_=held(model,names,omit,free)
            v=model.evaluate(both,np.ones(len(idx))).scores
            dropped[k,j]=v[test].sum()
            dropped[j,k]=v[idx==k].sum()
    return keys,score,dropped.sum(axis=1),predicted,missing


def interval(value,deleted,alpha=.05):
    err=np.std(deleted)*np.sqrt(len(deleted)-1.)
    width=err*t.isf(alpha/2.,len(deleted)-1)
    return dict(value=value,se=err,low=value-width,high=value+width,
             min_delete=deleted.min(),max_delete=deleted.max())


def bins(area,name,sample,y,parents,out):
    blocks,ids=np.unique(parents[sample.index],return_inverse=True)
    for l,h in zip(a.FLUX[:-1],a.FLUX[1:],strict=True):
        ok=(sample.flux>=l)&(sample.flux<h)
        dx=sample.response[ok]-y[ok]
        counts=np.bincount(ids[ok],minlength=len(blocks))
        val=np.bincount(ids[ok],dx,minlength=len(blocks))
        if counts.max()==ok.sum():
            raise ValueError('single parent')
        # Fixed out-of-fold predictions, descriptive only.
        err=np.std((dx.sum()-val)/(ok.sum()-counts))*np.sqrt(len(blocks)-1.)
        out['cv_bins'].append(dict(area=area,model=name,left=l,right=h,n=ok.sum(),
                    observed=sample.response[ok].mean(),predicted=y[ok].mean(),
                    error=dx.mean(),fixed_se=err,above=(y[ok]>1.+1.e-10).sum()))


def assess(area,sample,out):
    parent=s.p.group(sample.cells,(18,0))
    summary={}
    for case in CASES:
        names,model=a.problem(sample,case)
        for base in [True,False] if case!='curve' else [False]:
            name=case+'_base' if base else case
            free=np.ones(len(names),bool)
            if base:
                free[names.index('b')]=False
            key,z,l,y,miss=folds(model,names,parent,free)
            count=np.bincount(np.searchsorted(key,parent),model.k)
            value=1.e3*z.sum()/count.sum()
            deleted=1.e3*l/(count.sum()-count)
            summary[name]=(value,deleted,z)
            out['cv_score'].append(dict(area=area,model=name,n=len(y),groups=len(z),
                total=count.sum(),fallback=miss.sum(),max_pred=y.max(),above=(y>1.+1.e-10).sum(),
                **interval(value,deleted)))
            for j,k in enumerate(key):
                out['cv_fold'].append(dict(area=area,model=name,parent=k,passed=count[j],
                              score=z[j],fallback=miss[j],deleted=deleted[j]))
            bins(area,name,sample,y,parent,out)
            print(area,name,len(z),miss.sum(),value,flush=True)
    pairs=[('main','main_base'),('cubic','cubic_base'),('quartic','quartic_base'),
           ('curve','quartic_base'),('cubic','main'),('quartic','cubic'),('curve','quartic')]
    for target,ref in pairs:
        y,dy,scores=summary[target]
        x,dx,null=summary[ref]
        out['cv_gain'].append(dict(area=area,model=target,reference=ref,
              wins=(scores>null+1.e-10).sum(),tested=(scores!=null).sum(),groups=len(scores),
              **interval(y-x,dy-dx,.05/2. if target=='main' else .05)))


def run():
    out={key:[] for key in ['cv_score','cv_fold','cv_bins','cv_gain']}
    for area in a.m.u.AREAS:
        v,g=a.inputs(area)
        assess(area,a.data(v,g,'main'),out)
    print(pd.DataFrame(out['cv_gain']).to_string(index=False),flush=True)
    for key,rows in out.items():
        d.write(key,rows)


if __name__=='__main__':
    run()
