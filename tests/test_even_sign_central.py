from itertools import product
import numpy as np
from actx import even_sign_central as c


def test_one_sided_counts_include_both_halves():
    rng=np.random.default_rng(7853)
    y=rng.normal(size=(8,4))
    x=rng.uniform(.1,1.,y.shape)
    f=c.S.Family(y,x)
    actual,p,exact,n=c.directional(f,31,4)
    assert exact and n==256
    a=np.array(list(product([1.,-1.],repeat=8)))
    v=np.stack(f.stats(a),axis=1)
    np.testing.assert_allclose(v[0],actual)
    np.testing.assert_allclose(np.mean(v>=v[0]-1.e-10,axis=0),p)
    assert (p>=1./n).all()
    f=c.S.Family(np.tile(y,(3,1)),np.tile(x,(3,1)))
    _,p,exact,n=c.directional(f,117,21)
    assert not exact and n==117 and (p>=1./118.).all()
