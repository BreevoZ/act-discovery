import numpy as np
import pandas as pd
import pytest
from actx import radio_act_inverse as a


def test_components_distinguish_multiple_empty_and_truncated():
    x=np.arange(5.)
    lo=np.array([-2.,2.,2.,-2.,-2.])
    hi=lo+1.
    np.testing.assert_allclose(a.components(x,lo,hi),[(.25,.5),(2.5,2.75)])
    assert a.components(x,lo*0.+1.,hi*0.+1.)==[]
    assert a.components(x,lo*0.,hi*0.+1.)==[(0.,4.)]
    assert a.combine([(1.,2.),(3.,4.),(1.9,3.)])==[(1.,4.)]
    with pytest.raises(ValueError):
        a.components(x,hi,lo)
    assert a.roots(a.G-.01)==(1,.01)
    assert a.roots(a.G**2-.01)[0]==2
    assert np.isnan(a.roots(a.G*0.)[1])


def example(n=620):
    rng=np.random.default_rng(803083)
    v=pd.DataFrame(dict(flux=rng.uniform(30.,50.,n),odd=rng.normal(size=n),
               even=rng.normal(size=n),alpha=rng.normal(-.5,.38,n),
               ra=rng.uniform(0.,36.,n),area=rng.choice(['north','south'],n)))
    return v


@pytest.mark.parametrize('shift,direct',[(-.054,0.),(0.,0.),(0.,-.021),(-.054,.021)])
def test_known_photometric_shift_and_direct_confounder(shift,direct):
    """Direct outcome response mimics a nonzero inferred calibration."""
    v=example()
    y=(.20+.2*(v.alpha+.5)+direct*v.odd).values[:,None]
    v.alpha-=shift*v.odd/a.d.RATIO
    pred=shift+direct*a.d.RATIO/.2
    z=np.array([a.direct(v,'linear',y,g)[0] for g in a.G])
    np.testing.assert_allclose(z,(pred-a.G)*.2/a.d.RATIO,atol=1.e-12)
    n,grid,truth=a.solve(v,'linear',y,0,z)
    assert n==1
    np.testing.assert_allclose([grid,truth],pred,atol=1.e-12)


def test_independent_deletion_fits_and_peak_hinge():
    v=example()
    rng=np.random.default_rng(853)
    v['alternate']=v.alpha+.2*v.odd
    y=rng.integers(0,2,size=(len(v),2)).astype(float)
    region=a.s.region(v.ra.values,6)
    for case in ['all','linear','racs','uncapped']:
        g=-.043
        x=a.design(v,g,case)
        z=a.q.regression(x,y,a.cells(v),region)
        for key,res in zip(z.parent,z.delete,strict=True):
            keep=region!=key
            np.testing.assert_allclose(a.direct(v[keep],case,y[keep],g),res,atol=1.e-10)
    expected=a.m.features(v.flux.values,v.alternate.values+g*v.odd.values/a.RATIO)
    np.testing.assert_allclose(a.design(v,g,'racs')[:,2:],expected[:,1:])
