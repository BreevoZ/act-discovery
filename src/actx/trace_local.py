"""V3b. Compensate the DESI contrast in angle and compare separated and remote counts."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .lrg_catalog import area
from .trace_analysis import table,mask,load,units,RINGS,SAMPLES,OUT
from .measure import sky_blocks
from .matched_rank import add
from .balance import build

WINDOWS=['separated','remote','near','tail']
CASES=[('field','far'),('first','second'),('first','far'),('outer','first'),('outer','far')]


def products(x,ratio,cases=CASES,windows=WINDOWS):
    num={}
    den={}
    for r,s in cases:
        a,b=RINGS[r]
        c,d=RINGS[s]
        f=(area(b)-area(a))/(area(d)-area(c))
        for window in windows:
            g,k=units(x,ratio,r,window)
            h,l=units(x,ratio,s,window)
            num[(r,s,window)]=(g-k)-f*(h-l)
            den[(r,s,window)]=k
    return pd.DataFrame(num),pd.DataFrame(den)


def compensated(d,a,M,N):
    """Return normalized mark contrast, numerator, denominator and their geographic scores."""
    q=d.evaluate(M)
    cells,g=np.unique(sky_blocks(a.ra.values,a.dec.values),return_inverse=True)
    mu=N.values.mean(axis=0)
    if (mu<=0.).any():
        raise ValueError('No random support')
    x=np.zeros((len(cells),len(mu)))
    x[np.searchsorted(cells,q.block)]=q.scores
    y=add(g,N.values-mu,len(cells))/len(a)
    v=q.mean/mu
    s=(x-y*v)/mu
    return v,s,q.mean,x,mu,y,cells


def cluster_se(scores):
    B=len(scores)
    return np.sqrt((scores*scores).sum(axis=0)*B/(B-1.))


def assess(a,p,ratio,**meta):
    M,N=products(p,ratio)
    d=build(a,'logM')
    f,u,h,t0,mu,S,cells=compensated(d,a,M,N)
    v=cluster_se(u)
    n=len(cells)
    se=cluster_se(t0)
    den_se=cluster_se(S)
    data=[]
    for r,s in CASES:
        j=M.columns.get_loc((r,s,'remote'))
        for win in WINDOWS:
            k=M.columns.get_loc((r,s,win))
            ds=cluster_se(u[:,k]-u[:,j])
            dz=f[k]-f[j]
            pvalue=2*t.sf(abs(dz/ds),n-1) if ds>0 else np.nan
            data.append(dict(**meta,n=len(a),cells=n,supported=len(d.blocks),ring=r,background=s,
                       window=win,num=h[k],num_se=se[k],denom=mu[k],denom_se=den_se[k],
                       normalized=f[k],se=v[k],delta=dz,delta_se=ds,p=pvalue))
    return data


def main():
    a=table()
    rows=[]
    for w in [1,0,3,4]:
        p,ratio=load(a,'best',w)
        for tag in SAMPLES:
            for check in ['base','good','exact'] if w==1 else ['base']:
                k=mask(a,tag)
                if check=='good':
                    k&=((a.guard8>=.8)&(a.guard30>=.85)).values
                if check=='exact':
                    k&=(a.d1<.25).values
                q=a[k].reset_index(drop=True)
                rows+=assess(q,p[k],ratio,cohort=tag,variation=check,weight=w)
        del p
    r=pd.DataFrame(rows)
    r.to_csv(OUT/'trace_local.csv',index=False,float_format='%.12g')
    print(r[(r.ring=='field')&(r.window=='separated')][[
        'cohort','variation','weight','normalized','se','delta','delta_se','p']].round(7).to_string(index=False))


if __name__=='__main__':
    main()
