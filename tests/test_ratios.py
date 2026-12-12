import numpy as np
from actx.inference import ratio_se
from actx.ratios import solve_quadratic,estimate


def test_unbounded_cases():
    assert solve_quadratic(-1,0,-1)[0]=='all'
    assert solve_quadratic(-1,0,4)==('outside',-2,2)
    assert solve_quadratic(1,0,4)[0]=='empty'
    assert solve_quadratic(1,0,-4)==('bounded',-2,2)
    assert solve_quadratic(0,-2,6)==('upper',3,np.inf)


def test_ratio_estimates():
    rng=np.random.default_rng(20261212)
    n=1800
    b=rng.integers(210,size=n)
    w=rng.random(n)
    x=rng.normal(size=n)+.5
    y=rng.normal(size=n)+1
    out=estimate(x,y,w,b)
    assert out['set95']=='bounded'
    np.testing.assert_allclose([out['alpha'],out['se']],ratio_se(w*x,w*y,b))
    assert out['left']<out['alpha']<out['right']
    out=estimate(x,y-np.average(y,weights=w)+1e-6,w,b)
    assert out['set95']=='outside'
