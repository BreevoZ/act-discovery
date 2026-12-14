"""Z73d. Enforce per-component capacity at known cell totals in validation."""
import numpy as np
import pandas as pd
from . import radio_dilation_cv as v

a,d=v.a,v.d


def project(raw):
    """Project onto the capped simplex in relative entropy, preserving total mass."""
    x=np.asarray(raw,float)
    if x.ndim!=1 or len(x)==0 or np.any(x<0.) or not np.isfinite(x).all():
        raise ValueError('intensity')
    if x.max()<=1.:
        return x.copy()
    mass=x.sum()
    n=(x>0.).sum()
    if mass>n+1.e-10:
        raise ValueError('insufficient support')
    if mass>=n-1.e-12:
        return (x>0.).astype(float)
    result=x.copy()
    eligible=x>0.
    while True:
        result[eligible]=x[eligible]*mass/x[eligible].sum()
        full=result>1.
        if not full.any():
            break
        result[full]=1.
        eligible&=~full
        mass-=full.sum()
    np.testing.assert_allclose(result.sum(),x.sum(),rtol=1.e-12)
    return result


def divergence(p,x):
    use=p>0.
    return p[use]@np.log(p[use]/x[use])


def constrain(ids,y,raw):
    """Return scores and the guaranteed minimum log-score improvement per cell."""
    order=np.argsort(ids,kind='stable')
    limits=np.r_[0,np.cumsum(np.bincount(ids))]
    pred=raw.copy()
    scores=[]
    for j,(lo,hi) in enumerate(zip(limits[:-1],limits[1:],strict=True)):
        i=order[lo:hi]
        x=raw[i]
        z=y[i]
        if np.max(z)>1. or np.min(z)<0. or abs(z.sum()-x.sum())>1.e-8:
            raise ValueError('infeasible validation label')
        if x.max()<=1.:
            scores.append((0.,0.,0.))
            continue
        p=project(x)
        gain=divergence(z,x)-divergence(z,p)
        bound=divergence(p,x)
        if gain<bound-1.e-9:
            raise ArithmeticError('loss inequality')
        pred[i]=p
        scores.append((gain,bound,np.maximum(x-1.,0.).sum()))
    return pred,np.array(scores)


def validate(area,sample,out):
    parent=v.s.p.group(sample.cells,(18,0))
    for case in v.CASES:
        names,m=a.problem(sample,case)
        for null in [True,False] if case!='curve' else [False]:
            name=case+'_base' if null else case
            free=np.ones(len(names),bool)
            if null:
                free[names.index('b')]=False
            raw=np.zeros(len(sample.index))
            for k in np.unique(parent):
                h=parent==k
                w,_=v.held(m,names,h,free)
                use,x,_=v.errors(m,w,h)
                raw[use]=x
            pred,g=constrain(m.ids,m.y,raw)
            np.testing.assert_allclose(np.bincount(m.ids,pred),m.k,atol=1.e-10)
            correction,lower,mass=g.sum(axis=0)
            if (pred>1.).any() or (pred<0.).any():
                raise ArithmeticError('capacity')
            point=dict(area=area,model=name)
            out['bounded'].append(dict(**point,count=len(raw),affected=(raw>1.).sum(),
                    cells=(g[:,2]>0.).sum(),raw_max=raw.max(),bounded_max=pred.max(),
                    moved=mass,log_gain=correction,guarantee=lower,gain_per_1000=1.e3*correction/m.k.sum()))
            for lo,hi in zip(a.FLUX[:-1],a.FLUX[1:],strict=True):
                h=(sample.flux>=lo)&(sample.flux<hi)
                out['bounded_bins'].append(dict(**point,low=lo,high=hi,n=h.sum(),
                         observed=m.y[h].mean(),raw=raw[h].mean(),bounded=pred[h].mean()))


def run():
    out={'bounded':[],'bounded_bins':[]}
    for area in a.m.u.AREAS:
        data=a.data(*a.inputs(area),'main')
        validate(area,data,out)
    ref=pd.read_csv(a.m.o.ROOT/'results/radio_dilation_cv_score.csv')
    for row in out['bounded']:
        h=ref[(ref.area==row['area'])&(ref.model==row['model'])].iloc[0]
        if row['affected']!=h.above or abs(row['raw_max']-h.max_pred)>1.e-9:
            raise ValueError('validation comparison')
    print(pd.DataFrame(out['bounded']).to_string(index=False))
    for key,rows in out.items():
        d.write(key,rows)


if __name__=='__main__':
    run()
