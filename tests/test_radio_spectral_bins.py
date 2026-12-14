import numpy as np
from actx.radio_spectral_bins import deletion


def test_delete_means_include_empty_regions():
    x=np.random.default_rng(33).normal(size=(50,4))
    key=np.arange(50)//5
    good=(key!=2)&(np.arange(50)%2==0)
    a=[x[(key!=i)&good].mean(axis=0) for i in range(10)]
    np.testing.assert_allclose(deletion(key,good,x),np.std(a,axis=0)*3.)
    assert np.isnan(deletion(key,key==0,x)).all()
