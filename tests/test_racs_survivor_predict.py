import numpy as np
import pytest
import pandas as pd
from actx import racs_survivor_predict as d


def toy():
    rng=np.random.default_rng(954)
    n=510
    lo=rng.uniform(-1.,1.,n)
    hi=lo+rng.normal(-.3,.2,n)
    w=pd.DataFrame(dict(F=80.*np.exp(lo),n_flux=80.*np.exp(hi),ra=rng.uniform(0.,360.,n)))
    y=np.c_[lo+hi,lo-hi,hi*lo]+rng.normal(0.,.3,(n,3))
    return w,y


@pytest.mark.parametrize('case',['main','ols','contiguous','linear','ridge25'])
def test_batched_holdout_matches_explicit_training(case):
    w,y=toy()
    x,col,fold,ridge=d.features(w,'north',case)
    group=d.b.s.s.region(w.ra.values,24,12)
    risks,groups=d.losses(x,y,col,ridge,fold,group)
    for i,g in enumerate([-1,*groups]):
        use=group!=g
        pred=d.direct(x[use],y[use],col,ridge,fold[use])
        np.testing.assert_allclose(((pred-y[use])**2).mean(axis=1),risks[:,i],atol=1.e-10)
    assert risks[-1,0,1]<min(risks[1:3,0,1])


def test_holdout_never_reads_test_outcomes():
    w,y=toy()
    x,col,fold,ridge=d.features(w,'north','main')
    a=d.direct(x,y,col,ridge,fold)
    y[fold==0]*=400.
    b=d.direct(x,y,col,ridge,fold)
    np.testing.assert_array_equal(a[:,fold==0],b[:,fold==0])
    assert np.max(abs(a[:,fold!=0]-b[:,fold!=0]))>1.
    with pytest.raises(ValueError):
        d.losses(x,y,col,ridge,fold,fold*0)


def test_single_frequency_is_invariant_to_other_band():
    w,y=toy()
    x,col,fold,ridge=d.features(w,'north','main')
    a=d.direct(x,y,col,ridge,fold)
    w.n_flux=w.n_flux**.5
    x,col,fold,ridge=d.features(w,'north','main')
    b=d.direct(x,y,col,ridge,fold)
    np.testing.assert_array_equal(a[:2],b[:2])
    assert np.max(abs(a[2:]-b[2:]))>1.e-4
