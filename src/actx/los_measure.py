"""R1. Paired-redshift annuli on the northern validation sample and Q2 sample."""
from time import monotonic
import numpy as np
import pandas as pd
from .los_sample import sample
from .lrg_catalog import Sky,catalog,coverage,keep,DERIVED
from .lrg_center import Matches
from .bridge_measure import atomic

ANGULAR=np.array([.2,2.,3.,8.,24.,30.])
NAMES=['central','core','edge','in','out','around']
CUTS=np.array([.005,.01,.05,.08])
BANDS=['tight','adjacent','separated','distant','far']
FILE=DERIVED/'los_fields.npz'
INFO=DERIVED/'los_matched.csv'


def select(a,finder):
    # Match all independently imaged northern candidates before applying spectral cuts.
    b=a[(a.spec==0)&(a.z>.7)&(a.dec>=20.)].copy()
    m=finder.nearest(b)
    b['zs']=m.zs.values
    b['d1']=m.d1.values
    b=b[finder.inside(m,1.)].assign(north=True)
    with np.load(DERIVED/'center_primary.npz') as z:
        c=a.set_index('id',drop=False).loc[z['ids']].copy()
        m=finder.nearest(c)
        assert finder.inside(m,1.).all()
        np.testing.assert_allclose(m.zs.values,z['zs'],atol=1.e-13)
        c['zs']=m.zs.values
        c['d1']=m.d1.values
    assert c.dec.max()<15. and b.dec.min()>=20.
    result=pd.concat([b,c.assign(north=False)],ignore_index=True)
    result['disp']=(result.z-result.zs)/(1.+result.zs)
    result['disp_abs']=abs(result.disp)
    assert result.id.is_unique
    return result


def measure(sky,b,shift=0.):
    return sky.counts(b.assign(z=b.zs),delta=shift,edges=ANGULAR,cuts=CUTS)


def fields(x,t,weight=1,back=1,signed=True):
    alpha=t[0,weight]/t[back,weight]
    terms={}
    for l,ring in enumerate(NAMES):
        for j,tag in enumerate(BANDS):
            key=ring+'_'+tag
            s=x[:,0,l,j,:,weight]
            r=alpha*x[:,back,l,j,:,weight]
            terms[key]=(s-r).sum(axis=-1)
            if signed:
                terms['bg_'+key]=r.sum(axis=-1)
                terms[key+'_front']=s[:,0]-r[:,0]
                terms[key+'_back']=s[:,1]-r[:,1]
    return pd.DataFrame(terms)


def read():
    b=pd.read_csv(INFO,float_precision='round_trip')
    with np.load(FILE) as z:
        np.testing.assert_equal(z['ids'],b.id.values)
        np.testing.assert_equal(z['cuts'],CUTS)
        np.testing.assert_equal(z['angles'],ANGULAR)
        return b,z['x'],z['totals']


def main():
    start=monotonic()
    rows=catalog()
    a=sample()
    b=select(a,Matches(rows))
    print(b.groupby(['north','source']).id.size(),flush=True)
    sky=Sky(rows)
    x=measure(sky,b)
    np.testing.assert_allclose(coverage(x,ANGULAR),b[['guard8','guard30']].values,atol=1.e-12)
    atomic(FILE,ids=b.id.values,x=x,totals=sky.totals,cuts=CUTS,angles=ANGULAR)
    b.to_csv(INFO,index=False)
    print('measured',len(b),round(monotonic()-start,1))


if __name__=='__main__':
    main()
