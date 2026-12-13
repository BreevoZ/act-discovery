import numpy as np
from actx import angular_pair_stats as p


def test_reuse_variance():
    rng=np.random.default_rng(3701)
    e=rng.normal(size=97)
    v=rng.normal(size=len(e))
    y=rng.normal(size=(len(e),4))
    fit=rng.normal(size=4)
    m=p.d.error_sums(e,v,y)
    k=p.optimistic(np.stack([m,4.*m]),fit,1.)
    direct=np.linalg.norm(e[:,None]*(y-v[:,None]*fit),axis=0)
    np.testing.assert_allclose(k[0],direct)
    np.testing.assert_allclose(k[1],2.*direct)


def test_ratio_influence():
    rng=np.random.default_rng(670)
    x=rng.uniform(.1,1.,27)
    y=rng.normal(size=(27,7))
    f,u=p.estimate(x,y)
    for j in range(len(x)):
        a=(np.arange(len(x))==j)
        v=p.estimate(x*(1.-a),y*(1.-a[:,None]))[0]
        np.testing.assert_allclose(f-u[j]/(1.-x[j]/x.sum()),v,atol=1.e-13)
