import numpy as np
from actx import radio_parent_calibration as h


def test_simulated_covariance_bounds_match_direct_regression():
    rng=np.random.default_rng(91)
    load=1.+rng.random(28)
    r=rng.normal(size=(16,len(load),10))
    m,e=h.fit(load,r)
    for i,row in enumerate(r):
        direct=h.p.dif(np.column_stack([np.zeros(len(row)),row]))
        coef,_,a,b=h.d.fit(load,direct,.05/h.p.P)
        np.testing.assert_allclose(m[i],coef,atol=1.e-12)
        np.testing.assert_allclose(e[i],.5*(b-a),atol=1.e-12)


def test_depth_injection_normalization_and_alert():
    i,j=h.p.I,h.p.J
    r=h.p.z.features(11,i,j,h.SIGNAL,-h.SIGNAL)
    assert np.isclose(r['depth'],1.) and r['dip']==2
    v=np.zeros((8,len(i)))
    sim=h.injections(v,v+.2,[0.,.01,1.])
    assert not sim[:,:2].any()
    assert sim[:,2].all()
