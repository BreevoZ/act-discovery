import numpy as np
import pytest
from actx import radio_pointing as z


@pytest.mark.parametrize('metric',z.TRANSFORM)
def test_pointing_positions_and_angle_check(metric):
    u,v=z.grid()
    assert len(u)==2713-1082+1
    assert v[0]==pytest.approx(-51.69)
    assert v[-1]==pytest.approx(-29.99)
    # 2138 is the first on its row.
    assert v[2138-1082]==pytest.approx(-36.35)
    assert u[2138-1082]==0.
    keep=(v>=-48.)&(v< -30.)
    x,id=z.distance(u[keep],v[keep],metric)
    np.testing.assert_allclose(x,0.,atol=1.e-12)
    np.testing.assert_equal(id,np.flatnonzero(keep))
    r=np.array([0.,359.998,4.,220.])
    d=np.array([-37.,-46.,-47.99,-30.04])
    y=z.distance(r,d,metric)[0]
    assert z.check(r,d,metric,y)[0]==4
    with pytest.raises(ValueError):
        z.distance(r,d+19.,metric)


def test_sweep_against_each_full_fit():
    rng=np.random.default_rng(388)
    n=424
    values=rng.normal(size=(n,12))
    label=rng.integers(0,20,n)
    cov=rng.normal(size=(n,2))
    y=values[:,:3]+label[:,None]*.45+rng.normal(size=(n,3))
    slopes=z.sweep(values,y,cov,label)
    for i,x in enumerate(values.T):
        a=np.column_stack([x,cov,np.eye(20)[label]])
        np.testing.assert_allclose(slopes[i],np.linalg.lstsq(a,y,rcond=None)[0][0],atol=1.e-10)


def test_rounded_uncertainty():
    np.testing.assert_allclose(z.excess(np.array([100.,100.,100.]),np.array([2.9,3.,5.])),[0.,0.,4.])
