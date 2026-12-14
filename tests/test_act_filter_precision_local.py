import numpy as np
import pytest
from actx import act_filter_precision_local as l, act_filter_rowcheck as r


def test_binomial_and_lagrange_agree():
    w=np.asarray(l.STENCIL)
    assert w[12]==l.CENTER and abs(w).sum()==l.L1
    np.testing.assert_allclose(r.hold_weights(r.GAPS['gap24']),
                               -np.delete(w,12)/l.CENTER,atol=2.e-15)
    x=np.arange(-12,13,dtype=object)
    for power in range(24):
        assert (w@(x**power))==0


def test_exact_holdout_and_trig_bound():
    j=np.arange(-12,13)
    arg=np.arange(4001)[:,None]*(np.pi/21600.)*j
    y=np.sin(arg+.37)*.00099
    v,e=l.contributions(y.astype('f4'))
    assert max(v-e)<=l.budget(4000,1000)
    z=(y+(-1.)**j*1.e-8).astype('f4')
    v,e=l.contributions(z)
    assert min(v-e)>l.budget(4000,1)
    assert max(v-e-l.budget(4000,1000))/l.SCALE<=1.e-8
    with pytest.raises(ValueError):
        l.contributions(z[:,:24])
