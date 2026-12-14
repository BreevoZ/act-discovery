import numpy as np
import pandas as pd
import pytest
from actx import racs_peak_bands as b


def test_ordering_and_mixed_spectra():
    v=pd.DataFrame(dict(flux=[54.,76.],mid_flux=[53.,61.],wide=[.98,1.06],mid_wide=[1.17,1.02]))
    for key,(x,y) in b.STATES.items():
        low=v.flux if key[0]=='T' else v.flux/v.wide
        mid=v.mid_flux if key[1]=='T' else v.mid_flux/v.mid_wide
        np.testing.assert_allclose(b.mixed(v,x,y),b.a.base(low,np.log(mid/low)/b.a.L),atol=1.e-12)


def test_averaging_over_both_orders():
    loss=np.array([8.,7.,4.,2.])
    m=b.weights(list(b.STATES),b.TERMS)
    q=dict(zip(b.TERMS,m@loss,strict=True))
    b.identities(q)
    assert q['net']==6 and q['mid']==4.5 and q['low']==1.5
    assert q['diff']==3 and q['interaction']==1
    with pytest.raises(ValueError):
        b.weights(list(b.STATES),{'oops':{'TT':1.,'PT':-.2}})


def test_compare_to_full_cold_deletion():
    rng=np.random.default_rng(171807)
    v=pd.DataFrame(dict(ra=np.arange(360)))
    y=rng.integers(2,size=len(v)).astype(float)
    t=np.c_[np.ones(len(y)),rng.normal(size=(len(y),2))]
    m=dict(first=t,second=np.c_[t,rng.normal(size=len(y))])
    out=b.analyze(v,y,dict(area='unit'),m,dict(change=dict(first=1.,second=-1.)),['change'])
    for row in out['delete'][::35]:
        keep=b.d.s.s.region(v.ra.values,row['width'],row['phase'])!=row['block']
        fold=b.d.s.s.region(v.ra.values,18)%5
        z,_=b.f.predict(list(m.values()),y,fold,keep)
        want=b.f.losses(z,y[keep])[:,:,0].mean(axis=0)
        np.testing.assert_allclose(row['change'],1000.*(want[0]-want[1]),atol=1.e-6)
