import numpy as np
from actx import even_sign_direct as e


def test_two_ways_of_enumerating_a_missing_support():
    rng=np.random.default_rng(1092)
    y=rng.normal(size=(9,12))
    x=rng.random(size=y.shape)
    x[:3,0]=y[:3,0]=0.
    scores,n,first,top,peak=e.direct(y,x)
    fam=e.a.s.Family(y,x)
    v=e.a.s.orbit(fam)
    np.testing.assert_allclose(np.sort(v['t']),np.sort(scores),atol=1.e-11)
    assert n.sum()==peak.sum() and top.sum()==256
    assert np.isclose(first.max(),scores[0])
