import numpy as np
import pandas as pd
from actx import member_marks as m


def test_close_spectra():
    rng=np.random.default_rng(881)
    tab=pd.DataFrame(dict(ra=rng.uniform(358.,362.,240)%360.,dec=rng.uniform(-.05,.05,240),
        chi=rng.uniform(1300.,2400.,240)))
    tab.iloc[:7]=np.array([[359.991,0.,1400.],[.013,.01,1410.],[359.991,0.,1424.],
        [.02,0.,1484.],[.02,0.,1508.],[359.991,0.,1400.],[.044,0.,1401.]])
    v=m.c.points(tab.ra.values,tab.dec.values)
    raw=m.counts(v,tab.chi.values,chunk=23)
    np.testing.assert_array_equal(raw,m.direct(tab,np.arange(len(tab))))
    np.testing.assert_array_equal(m.counts(v[:7],tab.chi.values[:7],chunk=3)[0],[2,1,1])
    z=m.companion(raw,np.ones(len(tab)))
    np.testing.assert_array_equal(z['N'],z['product'])
    assert z['N'].max()<=3 and z['H'].max()==3 and z['binary'].max()==1


def test_factorization():
    rng=np.random.default_rng(2026)
    n=211
    tab=pd.DataFrame(dict(ra=np.zeros(n),dec=np.ones(n),north=rng.integers(0,2,n),
          z=rng.uniform(.68,.72,n),ntile=rng.integers(1,3,n),fraction=rng.choice([.6,.9],n),
          C=rng.integers(1,6,n),I=rng.uniform(.9,1.1,n),Z=rng.uniform(.95,1.05,n)))
    tab['R']=.9+.1*tab.ntile
    tab['weight']=tab.R*tab.C*tab.I*tab.Z
    group=m.labels(tab)
    v=m.factors(tab,group)
    np.testing.assert_allclose(sum(v[k] for k in m.COMPONENTS),tab.weight-1.,atol=1.e-12)
    assert not np.all(v['shuffle']==v['U'])
    for label in np.unique(group):
        t=group==label
        x=tab[t]
        np.testing.assert_allclose(v['U'][t],x.C/x.C.mean()-1.)
        np.testing.assert_allclose(np.sort(v['U'][t]),np.sort(v['shuffle'][t]))
        np.testing.assert_allclose(v['cap'][t].sum(),0.,atol=2.e-13)
        np.testing.assert_allclose(tab.weight[t]-v['L'][t],x.R*x.C.mean()*x.I*x.Z)
