import numpy as np
import pytest
from actx import racs_prediction_noise as n


def test_conditional_derivative_identity():
    m=n.a.analytic([.3,.7])/100.
    for z in [-1.,1.]:
        for w in [1.,.5]:
            a=n.risk(m,w,3.,z,0.)
            b=n.risk(m,w,3.,z,1.)
            assert abs(a['slope']-a['stein'])<1.e-11
            assert abs(b['slope']-a['slope'])<1.e-11
    assert abs(n.risk(m,n.a.summary(m)['weight'],3.,.5,.3)['slope'])<1.e-13


def test_all_spectra_majorant_is_attained():
    for w in [1.,1.3,3.,10.]:
        s,lim=n.effect_limit(w)
        v,h=n.e.line(s)
        assert h-(w-1.)*v==pytest.approx(lim)
        assert n.bound(w,w+.7,True)<=n.bound(w,w+.7)
        assert n.bound(w,w)==0.
    with pytest.raises(ValueError):
        n.effect_limit(.7)


def test_selection_can_reverse_the_sign():
    cases=n.failures()
    a,b=[r for r in cases if r['snr']==25.]
    assert abs(a['reference'])<1.e-12 and 0<a['slope']<a['bound']
    assert abs(b['reference'])<1.e-12 and b['slope']>b['bound']
