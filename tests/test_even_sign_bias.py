import numpy as np
from actx import even_sign_bias as s


def test_monotone_families_and_multiplier_cap():
    rng=np.random.default_rng(112)
    x=rng.normal(size=(10,4))
    p,h=s.outcomes(x)
    assert np.allclose(p[0],p[1])
    assert (np.diff(h,axis=1)>=-1.e-12).all()
    z,k=s.outcomes(x-.05)
    assert np.all(z+1.e-10>=p) and np.all(k+1.e-10>=h)
    for j in range(4):
        actual=s.l.exact(x[:,j],[.5])[0]
        assert np.isclose(actual,p[0,0,j])
