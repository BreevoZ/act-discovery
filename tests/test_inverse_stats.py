import numpy as np
from actx import inverse_stats as s


def test_pair_units_and_precision():
    rng=np.random.default_rng(3182)
    x=rng.normal(size=(16,2))
    w=rng.multinomial(16,np.full(16,1/16),size=s.RESAMPLES)
    unit=s.summarize(x)
    assert unit['pairs']==16
    np.testing.assert_allclose(unit['mcse'],x.mean(axis=1).std(ddof=1)/4.)
    check=s.precision(x,x/2,w)
    np.testing.assert_allclose([check[k] for k in ['ratio','lower','upper']],2.)
    assert s.primary(dict(**unit,truth=1.e5))['inside']==1
    assert s.primary(dict(**unit,truth=1.))['inside']==0


def test_indefinite_fit_reported():
    from types import SimpleNamespace
    v=SimpleNamespace(train=np.ones((3,3)))
    bad=np.tile([[1.,2.],[2.,1.]],(3,1,1))
    fit,status=s.e.solve(v,bad,np.ones((3,2,1)))
    assert fit is None and status['status']=='rank' and status['bad_sets']==1
    bad[:,0,0]=0.
    fit,status=s.e.solve(v,bad,np.ones((3,2,1)))
    assert fit is None and status['status']=='diagonal'
