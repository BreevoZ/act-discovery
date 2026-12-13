"""Z23. Split 6-degree regions by typical sky density without temperature input."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import angular_pair_stats as s
from .compact import write_csv


def parts(n,pairs):
    """Split on average degree at the median over targets, counting isolates."""
    n=np.asarray(n)
    pairs=np.asarray(pairs)
    if n.shape!=pairs.shape or n.ndim!=1 or not (n>0).all() or (pairs<0).any():
        raise ValueError('degree data')
    degree=2.*pairs/n
    order=np.argsort(degree,kind='stable')
    cut=degree[order[np.searchsorted(np.cumsum(n[order]),n.sum()/2.)]]
    high=degree>=cut
    if min(high.sum(),(~high).sum())<3:
        raise ValueError('too few regions')
    return high,cut


def split(x,t,high):
    vals=[]
    for use in [~high,high]:
        a,r=s.estimate(x[use],t[use])
        m=use.sum()
        variance=(r*r).sum(axis=0)*m/(m-1)
        vals.append((a,variance,np.full_like(a,float(m-1))))
    lo,hi=vals
    var=lo[1]+hi[1]
    df=var**2/(lo[1]**2/lo[2]+hi[1]**2/hi[2])
    vals.append((hi[0]-lo[0],var,df))
    return vals


def run():
    z=s.d.collect()
    info=dict(zip(s.d.MOMENTS,z['info'][:,0].transpose(2,0,1)))
    n=info['n'][:,0]
    pairs=info['pairs'][:,0]
    high,cut=parts(n,pairs)
    rows=[]
    for i,key in enumerate(s.d.METHODS):
        den=info['exposure'][:,i]
        val=z['total'][:,0,i,:4]
        outcomes=split(den,val,high)
        for name,(a,v,df),use in zip(['sparse','dense','difference'],outcomes,[~high,high,high|~high]):
            for j,field in enumerate(['B','T']):
                k=j*2
                rows.append(dict(method=key,group=name,field=field,degree_cut=cut,regions=use.sum(),
                           n=int(n[use].sum()),pairs=int(pairs[use].sum()),mean_degree=2*pairs[use].sum()/n[use].sum(),
                           exposure=den[use].sum(),value=a[k],se=np.sqrt(v[k]),df=df[k],
                           p=2*student.sf(abs(a[k])/np.sqrt(v[k]),df[k])))
        np.testing.assert_allclose(den[high].sum()*outcomes[1][0]+den[~high].sum()*outcomes[0][0],
                                   val.sum(axis=0),atol=1.e-7)
    t=pd.DataFrame(rows)
    write_csv(s.OUT/'angular_pair_density.csv',t)
    print(t.round(5).to_string(index=False))


if __name__=='__main__':
    run()
