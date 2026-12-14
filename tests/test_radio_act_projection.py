import numpy as np
import pytest
from actx import radio_act_projection as p


def test_signed_gain_rectangle_near_zero_and_large_shift():
    rng=np.random.default_rng(8252)
    for _ in range(35):
        x,y=np.sort(rng.normal(size=(2,2)),axis=1)
        xx,yy=np.meshgrid(np.linspace(*x,61),np.linspace(*y,61))
        z=p.gain(xx,yy)
        np.testing.assert_allclose(p.rectangle(x,y),[z.min(),z.max()],atol=1.e-12)
    assert p.rectangle([.5,.8],[-2.,-1.])==(-.8,-.5)
    assert p.rectangle([.5,.8],[0.,1.])==(0.,.8)
    with pytest.raises(ValueError):
        p.rectangle([1.,0.],[0.,1.])
