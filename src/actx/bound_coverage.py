"""Stress-test Z13b limits after merging sky regions and resampling common scores."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import quartet_bound as b

DRAWS=65535
SEED=731894


def check(e):
    count=len(e.block)
    if count<6:
        raise ValueError('few cells')
    np.testing.assert_allclose(e.score.sum(axis=0),0.,atol=1.e-10)
    v,g,df=b.cm.covariance(e)
    assert df==g-1==count-1
    return np.sqrt(np.diag(v))


def simultaneous(data,place):
    from .cmass_moments import Estimate,covariance,GEO
    keys=['tag','variant']
    index=data[keys].drop_duplicates().sort_values(keys)
    count=len(index)*len(b.PRIMARY)
    if count!=30:
        raise ValueError('family')
    dirs=[]
    samples=[]
    for row in index.itertuples():
        a=data[(data.tag==row.tag)&(data.variant==row.variant)]
        names=b.PRIMARY
        values=lambda name:a[[name+'_'+k for k in names]].to_numpy()
        block=a.block.to_numpy()
        mass=a.mass.to_numpy()[:,None]
        total=values('total')
        mean=total.sum(axis=0)/mass.sum()
        h=(total-mean*mass)/mass.sum()
        delete=(total.sum(axis=0)-total)/(mass.sum()-mass)
        np.testing.assert_allclose(h,values('score'),atol=1.e-11)
        np.testing.assert_allclose(delete,values('deleted'),atol=1.e-10)
        e=Estimate(block,block>=0,block>=0,names,mean,h,delete)
        se=check(e)
        allse=[]
        for width,offset in GEO:
            cov,n,df=covariance(e,width,offset)
            err=np.sqrt(np.diag(cov))
            allse.append((width,offset,n,err,mean-err*student.ppf(1.-.05/count,df)))
        for j,k in enumerate(names):
            low=[item[-1][j] for item in allse]
            worst=np.argmin(low)
            w,o,n,err,_=allse[worst]
            dirs.append(dict(place=place,tag=row.tag,variant=row.variant,quantity=k,
                 value=mean[j],se=se[j],registered=low[0],wide=min(low),width=w,offset=o,
                 regions=n,wide_se=err[j],max_delete=abs(delete[:,j]-mean[j]).max()))
        samples.append((block,h/se))
    # A single sign for a given 6 degree cell across all samples, bands and scores.
    union=np.unique(np.concatenate([s[0] for s in samples]))
    table=np.zeros((len(union),count))
    for j,(block,normalized) in enumerate(samples):
        table[np.searchsorted(union,block),j*5:j*5+5]=normalized
    rng=np.random.default_rng(SEED)
    peak=[]
    for start in range(0,DRAWS,1024):
        s=rng.integers(0,2,(min(1024,DRAWS-start),len(union)),dtype=np.int8)
        peak.extend(((2*s-1)@table).max(axis=1))
    critical=np.quantile(peak,.95,method='higher')
    z=pd.DataFrame(dirs)
    z['critical']=critical
    z['wild']=z.value-z.se*critical
    z['draws']=DRAWS
    z['seed']=SEED
    return z


def run():
    regions=pd.read_csv(b.d.OUT/'bound_regions.csv')
    values=pd.read_csv(b.d.OUT/'bound_values.csv')
    result=pd.concat([simultaneous(regions[regions.place==k],k) for k in ['act','north']],ignore_index=True)
    joined=result.merge(values,on=['tag','place','variant','quantity'],validate='one_to_one')
    if len(joined)!=60:
        raise ValueError('lost results')
    np.testing.assert_allclose(joined.registered,joined.low30,atol=1.e-10)
    b.write_csv(b.d.OUT/'bound_coverage.csv',result)
    print(result.groupby(['place','tag','variant'])[['registered','wide','wild']].max())


if __name__=='__main__':
    run()
