"""V. Analytic within-stratum randomization and geographic resampling diagnostics."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .matched_analysis import basic,frame,OUT
from .matched_maps import COHORTS,load
from .matched_rank import Contrast,add
from .matched_literal import MAIN


def permutation(a,w,g):
    """Conditional covariance if optical ranks permute uniformly inside each group."""
    n=np.bincount(g)
    z=a-add(g,a,len(n))[g]/n[g,None]
    coef=np.bincount(g,weights=w*w)/np.maximum(n-1,1)
    return z.T@(coef[g,None]*z)


def resample(a,y,seed,draws=199999):
    q=Contrast(a)
    est=q.evaluate(y)
    v=permutation(y.values,q.w/q.norm,q.stratum)
    analytic=np.sqrt(np.diag(v))
    gen=np.random.default_rng(seed)
    B=len(est.block)
    wins=np.zeros(len(est.mean))
    obs=est.scores+est.totals[:,None]*est.mean
    partial=[]
    for lo in range(0,draws,2000):
        m=min(2000,draws-lo)
        # Symmetry check on uncentered numerator sums. Geographic symmetry is an assumption.
        z=(2.*gen.integers(0,2,size=(m,B))-1.)@obs
        wins+=(abs(z)>=abs(est.mean)).sum(axis=0)
        if lo<20000:
            w=gen.multinomial(B,np.ones(B)/B,size=m)
            partial.append((w@obs)/(w@est.totals)[:,None])
    values=np.concatenate(partial)
    p=(1.+wins)/(draws+1.)
    ci=np.quantile(values,[.025,.975],axis=0)
    out=pd.DataFrame(dict(field=y.columns,value=est.mean,se=est.se,conditional_se=analytic,
                     sign_p=p,sign_draws=draws,boot_se=values.std(axis=0,ddof=1),
                     boot_draws=len(values),boot_lo=ci[0],boot_hi=ci[1]))
    return out,obs,est


def pooled(groups):
    keys=groups[0][1].names
    b=np.unique(np.concatenate([t.block for _,t in groups]))
    rows=[]
    for label,ix in [('both',[0,2]),('other',[1,2,3]),('every',[0,1,2,3])]:
        for weighting in ['pairs','equal']:
            num=np.zeros((len(b),len(keys)))
            den=np.zeros(len(b))
            for i in ix:
                n,t0=groups[i]
                idx=np.searchsorted(b,t0.block)
                scale=n if weighting=='pairs' else 1.
                num[idx]+=scale*(t0.scores+t0.mean*t0.totals[:,None])
                den[idx]+=scale*t0.totals
            n=(den>0.).sum()
            mu=num.sum(axis=0)/den.sum()
            u=(num-mu*den[:,None])/den.sum()
            se=np.sqrt((u*u).sum(axis=0)*n/(n-1))
            for k,name in enumerate(keys):
                rows.append(dict(group=label,weight=weighting,field=name,blocks=n,estimate=mu[k],se=se[k],
                    t=mu[k]/se[k],p=2*t.sf(abs(mu[k]/se[k]),n-1)))
    return pd.DataFrame(rows)


def main():
    tables=[]
    groups=[]
    for number,name in enumerate(COHORTS):
        a,g=load(name)
        k=basic(a)
        y=frame(a,g)[MAIN[:9]]
        t1,obs,est=resample(a[k],y[k],80871+number)
        t1.insert(0,'cohort',name)
        tables.append(t1)
        groups.append((Contrast(a[k]).norm,est))
        print(name,t1.iloc[:2].round(7).to_string(index=False),flush=True)
    r=pd.concat(tables)
    r.to_csv(OUT/'matched_resampling.csv',index=False,float_format='%.12g')
    z=pooled(groups)
    z.to_csv(OUT/'matched_pooled.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()

