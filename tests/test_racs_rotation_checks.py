import numpy as np
from actx import racs_rotation_checks as r


def test_eliminate_only_redundant_adjustments():
    g=np.arange(80)%12
    rng=np.random.default_rng(2841)
    x=rng.normal(size=(len(g),10))
    x[:,7]=g**2
    x[:,8]=2.*x[:,5]-x[:,2]+g
    y=rng.normal(size=(len(g),2))
    v,dropped=r.reduce_nuisance(g,x)
    assert v.shape[1]==8 and 'psf1' in dropped.split()
    z=r.p.fit(g,v,y)
    np.testing.assert_allclose(r.direct(g,x,y),z.value,atol=1.e-11)
