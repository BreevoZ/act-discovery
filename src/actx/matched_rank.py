"""V. Within-stratum high-minus-low comparisons, with exact tie handling."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.stats import t
from .measure import sky_blocks


def rank_weights(groups,x):
    """Return signed numerators and denominator contributions, plus the unordered count.

    Pair (i,j) in stratum of size n has weight 2/n if x_i differs from x_j.
    Thus every object contributes once per unequal partner, with either sign,
    and receives one half the denominator contribution of each such pair.
    """
    x=np.asarray(x)
    if x.ndim!=1 or len(x)!=len(groups) or not np.isfinite(x).all():
        raise ValueError('Need complete one-dimensional matching variable')
    order=np.lexsort((x,groups))
    g,v=groups[order],x[order]
    split=g[1:]!=g[:-1]
    start=np.r_[0,np.flatnonzero(split)+1]
    tie=np.r_[0,np.flatnonzero(split|(v[1:]!=v[:-1]))+1]
    n=np.diff(np.r_[start,len(x)])
    m=np.diff(np.r_[tie,len(x)])
    i=np.searchsorted(start,tie,side='right')-1
    high=tie-start[i]  # number smaller
    low=n[i]-high-m
    w=np.zeros(len(x))
    d=w.copy()
    w[order]=np.repeat(2.*(high-low)/n[i],m)
    d[order]=np.repeat((n[i]-m)/n[i],m)
    pairs=m@high
    return w,d,int(pairs)


def groups(a,width=6.,offset=0.,dz=.02,shift=0.,count='exact',parts=1,extra=None):
    parent=sky_blocks(a.ra.values,a.dec.values,width,offset)
    if parts==1:
        location=parent
    else:
        from .member_local import locality
        location,_=locality(a.ra.values,a.dec.values,parts,width,offset)
    attr=[location,a.source.values,np.floor((a.z.values-shift)/dz+1.e-8).astype(int)]
    if count=='exact':
        attr.append(a.Ngal.values)
    elif count=='none':
        pass
    elif count=='pair':
        attr.append(a.Ngal.values//2)
    else:
        raise ValueError('Bad match')
    if extra is not None:
        attr.extend(extra)
    index=pd.MultiIndex.from_arrays(attr)
    g=index.factorize(sort=False)[0]
    return parent,g


def add(ix,x,n):
    out=np.zeros((n,)+x.shape[1:])
    np.add.at(out,ix,x)
    return out


@dataclass
class Estimate:
    mean: np.ndarray
    scores: np.ndarray
    cov: np.ndarray
    se: np.ndarray
    block: np.ndarray
    names: list
    totals: np.ndarray
    concentration: np.ndarray
    def table(self):
        c=self.se
        n=len(self.block)
        stat=np.divide(self.mean,c,out=np.full(len(c),np.nan),where=c>0.)
        ci=t.ppf(.975,n-1)*c
        p=2.*t.sf(abs(stat),n-1)
        var=self.scores**2
        v=np.divide(var,var.sum(axis=0),out=np.full_like(var,np.nan),where=var.sum(axis=0)>0.)
        loo=self.mean[None,:]-self.scores/(1.-self.totals[:,None])
        return pd.DataFrame(dict(field=self.names,estimate=self.mean,se=c,t=stat,p=p,lo=self.mean-ci,
                                 hi=self.mean+ci,frac_max=v.max(axis=0),effective=1./(v*v).sum(axis=0),
                                 loo_low=loo.min(axis=0),loo_high=loo.max(axis=0),
                                 max_entry=self.concentration))


class Contrast:
    def __init__(self,a,key='mass',custom=None,**kwargs):
        b,g=groups(a,**kwargs)
        self.stratum=g
        self.x=a[key].values
        if custom is None:
            w,d,npairs=rank_weights(g,self.x)
        else:
            w,d,npairs=custom(g,self.x)
        B,cell=np.unique(b,return_inverse=True)
        use=np.bincount(cell,weights=d)>0
        if use.sum()<2:
            raise ValueError('Need multiple supported cells')
        self.block=B[use]
        self.cells=cell
        self.use=use
        self.w=w
        self.d=d
        self.norm=d.sum()
        self.totals=np.bincount(cell,weights=d)[use]/self.norm
        self.meta=dict(n=len(a),supported=(d>0.).sum(),pairs=npairs,normalizer=self.norm,
                       strata=len(np.unique(g[d>0.])),blocks=len(self.block),
                       max_weight=abs(w).max()/self.norm,weight_ess=self.norm**2/(w@w))
        if abs(w.sum())>1.e-6 or (abs(w)>2.+1.e-10).any():
            raise ValueError('Unbalanced pair weights')

    def evaluate(self,Y):
        y=Y.to_numpy(dtype=float)
        if not np.isfinite(y).all():
            raise ValueError('Missing values in observables')
        # Subtract a constant for numerical stability in large-mean predictors.
        t=(y-y.mean(axis=0))*(self.w/self.norm)[:,None]
        per=add(self.cells,t,len(self.use))[self.use]
        m=per.sum(axis=0)
        s=per-m[None,:]*self.totals[:,None]
        k=len(per)
        cov=s.T@s*(k/(k-1))
        return Estimate(m,s,cov,np.sqrt(cov.diagonal()),self.block,list(Y.columns),
                        self.totals,abs(t).max(axis=0))


def paired(est,first='cib4_core',second='baseline_long_beam'):
    i,j=[est.names.index(name) for name in (first,second)]
    x,y=est.mean[[i,j]]
    u,v=est.se[[i,j]]
    n=len(est.block)
    p=t.sf(x/u,n-1)
    q=t.cdf(y/v,n-1)
    return dict(positive=first,negative=second,y=x,y_se=u,k=y,k_se=v,
                corr=est.cov[i,j]/(u*v),p_positive=p,p_negative=q,p=max(p,q))

