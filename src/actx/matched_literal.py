"""Independent direct pair comparisons with angular and redshift gaps."""
import numpy as np
import pandas as pd
from astropy.coordinates import angular_separation
from .matched_rank import Contrast,paired,Estimate,add
from .matched_maps import COHORTS,load
from .matched_analysis import basic,frame,OUT
from .measure import sky_blocks


MAIN=['cib4_core','baseline_long_beam','polonly_long_beam','tonly_long_beam',
      'curl_long_beam','diff_f150_f090_long_beam','cib4_long_beam','baseline_small_beam',
      'tsznull_core','logM','z','bcg','logR']


def direct_pairs(a,condition=True):
    """All within-parent pairs, omitting ties. No rank variables or factorized tuple IDs."""
    b=sky_blocks(a.ra.values,a.dec.values)
    ids=a.Ngal.values if condition else np.zeros(len(a),int)
    bins=np.round(10000*a.z.values).astype(int)//200
    x=a.mass.values
    v=np.vstack([b,a.source.values,ids,bins])
    s=np.lexsort(v)
    start=np.r_[0,np.flatnonzero((np.diff(v[:,s],axis=1)!=0).any(axis=0))+1]
    size=np.diff(np.r_[start,len(s)])
    N=np.sum(size*(size-1)//2)
    if N>20_000_000:
        raise ValueError('Literal expansion too large')
    h=[]
    for n in np.unique(size[size>1]):
        j,l=np.triu_indices(n,k=1)
        q=start[size==n,None]
        i=s[(q+j).ravel()]
        k=s[(q+l).ravel()]
        keep=x[i]!=x[k]
        first=np.where(x[i]>x[k],i,k)[keep]
        last=np.where(x[i]>x[k],k,i)[keep]
        h.append((first,last,np.full(len(first),2./n)))
    return tuple(np.concatenate(item) for item in zip(*h))


def aggregate(a,y,i,j,w):
    b=sky_blocks(a.ra.values,a.dec.values)
    np.testing.assert_equal(b[i],b[j])
    blocks,g=np.unique(b[i],return_inverse=True)
    cells=len(blocks)
    z=y.values
    diff=z[i]-z[j]
    values=w[:,None]*diff
    t=add(g,values,cells)
    total=np.bincount(g,weights=w)
    mean=values.sum(axis=0)/w.sum()
    score=(t-total[:,None]*mean)/w.sum()
    cov=score.T@score*cells/(cells-1)
    return Estimate(mean,score,cov,np.sqrt(cov.diagonal()),blocks,list(y.columns),total/w.sum(),
                    abs(values).max(axis=0)/w.sum())


def check(name,a,y):
    i,j,w=direct_pairs(a)
    simple=Contrast(a)
    est=simple.evaluate(y)
    test=aggregate(a,y,i,j,w)
    np.testing.assert_equal(len(i),simple.meta['pairs'])
    np.testing.assert_array_equal(est.block,test.block)
    np.testing.assert_allclose(est.scores,test.scores,atol=1.e-12)
    np.testing.assert_allclose(est.mean,test.mean,atol=1.e-11)
    x,z,s,r,d=[a[k].values for k in ['mass','z','bcg','ra','dec']]
    theta=angular_separation(np.deg2rad(r[i]),np.deg2rad(d[i]),np.deg2rad(r[j]),np.deg2rad(d[j]))*10800./np.pi
    h=abs(z[i]-z[j])
    dl=np.log10(x[i]/x[j])
    near=np.abs(s[i]-s[j])
    # A disjoint comparison avoids shared optical centers within each stratum.
    order=np.random.default_rng(913).permutation(len(i))
    include=np.zeros(len(i),bool)
    used=np.zeros(len(a),bool)
    for t in order:
        if used[i[t]] or used[j[t]]:
            continue
        used[i[t]]=used[j[t]]=True
        include[t]=True
    assert len(np.unique(np.r_[i[include],j[include]]))==2*include.sum()
    info=dict(cohort=name,n=len(a),pairs=len(i),weight=w.sum(),separation=np.average(theta,weights=w),
              max_error=abs(est.mean-test.mean).max(),max_score_error=abs(est.scores-test.scores).max(),
              max_cov_error=abs(est.cov-test.cov).max(),z_mean=np.average(h,weights=w))
    masks={'basic':np.ones(len(i),bool),'disjoint':include,'delta_z_01':h<.01,'delta_z_005':h<.005,
           'delta_z_002':h<.002,'delta_z_001':h<.001,'delta_z_0005':h<.0005,
           'above':z[i]>=z[j],'below':z[i]<z[j],'bcg_close':near<=.05,'bcg_far':near>.3,
           'other_bcg':s[i]<=s[j],'m_10':dl>=.1,'m_20':dl>=.2,'m_30':dl>=.3,
           'm_small':dl<.05,'outside10':theta>10.,'outside30':theta>30.,'outside60':theta>60.,
           'inside60':theta<60.,'inside120':theta<120.,'intermediate':(theta>30.)&(theta<120.)}
    rows=[]
    for key,ok in masks.items():
        if ok.sum()<100:
            continue
        weight=np.ones(ok.sum()) if key=='disjoint' else w[ok]
        fit=aggregate(a,y,i[ok],j[ok],weight)
        row=dict(cohort=name,variant=key,pairs=ok.sum(),blocks=len(fit.block),**paired(fit))
        for label in MAIN[2:]:
            u=y.columns.get_loc(label)
            row[label]=fit.mean[u]
            row[label+'_se']=fit.se[u]
        rows.append(row)
    return info,rows


if __name__=='__main__':
    table=[]
    statistics=[]
    for name in COHORTS:
        a,g=load(name)
        keep=basic(a)
        info,rows=check(name,a[keep],frame(a,g)[MAIN][keep])
        table.append(info)
        statistics+=rows
        print(info,flush=True)
    pd.DataFrame(table).to_csv(OUT/'matched_verify.csv',index=False,float_format='%.12g')
    pd.DataFrame(statistics).to_csv(OUT/'matched_pairs.csv',index=False,float_format='%.12g')

