import numpy as np
import pytest
from actx import microwave_corner_pixel as m


def test_all_four_choices_give_same_image_for_arbitrary_gradients():
    x=np.array([0,43199,21599,21600,20511])
    y=np.array([8121,185,2184,6068,10011])
    p=m.a.box(x,y)
    z=np.random.default_rng(3734).normal(size=len(p['u']))
    def raw(u,v):
        g=m.a.location(p,u,v)
        return np.array([np.bincount(p['j'],weights=h*z)
                        for h in m.a.kernel(p['j'],p['area'],2.,g)])
    pos=[raw(dx,dy) for dx,dy in m.alternate(x,y)]
    assert len(pos)==4
    for q in pos:
        np.testing.assert_array_equal(q,pos[0])
    assert np.min(abs(pos[0]-raw(np.zeros(5),np.zeros(5))))>0.
    with pytest.raises(ValueError):
        m.anchor(np.array([1,3]))
