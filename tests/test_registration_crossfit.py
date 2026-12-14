import numpy as np
from actx import registration_crossfit as c


def fixture():
    n=1500
    rng=np.random.default_rng(3809)
    block=np.arange(n)%24
    fold=block%3
    band=block//12
    ra=rng.uniform(0.,360.,n)
    dec=rng.uniform(-52.,15.,n)
    x=rng.normal(size=n)+15.
    y=rng.normal(size=n)+12.+band*5.
    args=(ra,dec,np.zeros(n,int),ra-x/3600.,dec+y/3600.)
    return c.Input(block,fold,band,rng.random(n)<.8,np.arange(n),np.ones(n),
                   args,rng.random(n)<.3)


def test_propagation_through_all_training_fits():
    a=fixture()
    w=np.ones(24)
    mean,direct,extra,*_=c.differential(a,w)
    assert mean[0,0]>.01 and mean[0,2]>mean[0,1]
    assert abs(extra).max()>1.e-8
    diff=np.linspace(-.2,.7,len(w))
    step=1.e-3
    numeric=(c.differential(a,w+step*diff)[0]-c.differential(a,w-step*diff)[0])/(2.*step)
    expected=np.tensordot(diff,direct+extra,axes=1)
    np.testing.assert_allclose(numeric,expected,atol=1.e-8)
    np.testing.assert_allclose(mean[3]+mean[4],mean[0],atol=1.e-12)
