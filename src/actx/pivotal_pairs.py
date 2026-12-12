"""S. Assign central spectroscopic references and compact R2 pairs around the optical aperture."""
from time import monotonic
import numpy as np
import pandas as pd
from .physical_pairs import read,DERIVED
from .los_sample import sample,E
from .lrg_center import Matches,catalog
from .bridge_measure import atomic

INFO=DERIVED/'pivotal_centers.csv'
FILE=DERIVED/'pivotal_pairs.npz'
LIMIT=3.


def centers(a,rows):
    m=Matches(rows)
    matched=m.nearest(a)
    np.testing.assert_equal(matched.id.values,a.id.values)
    out=a.copy()
    for key in ['d1','d2','zs']:
        out[key]=matched[key].values
    out['match']=m.inside(matched,1.)
    out['ref']=np.where(a.spec==1,a.z,np.where(out.match,out.zs,np.nan))
    out['ratio']=out.r500*E(out.z)**(1./3.)
    out['selected']=out.ratio<=.8
    return out


def compact(a):
    out=[]
    for b,q in read(a):
        i=q['i']
        x=q['r']/b.r500.values[i]
        take=x<LIMIT
        j=b.index.values[i[take]]
        assert j.max()<2**31
        z=b.z.values[i[take]]
        v=z+q['u'][take]*(1.+z)
        out.append(dict(i=j.astype(np.int32),x=x[take],u=q['u'][take],z=v,
                        **{k:q[k][take] for k in ['g','w','unweighted_sys','high']}))
    result={k:np.concatenate([p[k] for p in out]) for k in out[0]}
    result['totals']=q['totals']
    assert (np.diff(result['i'])>=0).all()
    assert np.all((result['z']>.4)&(result['z']<1.1))
    return result


def inputs():
    a=pd.read_csv(INFO,float_precision='round_trip')
    with np.load(FILE) as z:
        np.testing.assert_equal(z['ids'],a.id.values)
        assert z['limit']==LIMIT
        p={k:z[k] for k in z.files if k not in ['ids','limit']}
    p['n']=len(a)
    return a,p


def main():
    start=monotonic()
    b=centers(sample(),catalog())
    print(b.groupby(['spec','selected']).match.agg(['size','sum']),flush=True)
    p=compact(b)
    b.to_csv(INFO,index=False)
    atomic(FILE,ids=b.id.values,limit=LIMIT,**p)
    print('pairs',len(p['i']),'seconds',round(monotonic()-start,1))


if __name__=='__main__':
    main()
