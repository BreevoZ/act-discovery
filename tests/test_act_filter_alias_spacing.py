import numpy as np
from actx import act_filter_alias_spacing as t


def test_remainder_order():
    rng=np.random.default_rng(11903)
    g0=np.diag(np.arange(1,7,dtype=float))
    y0=rng.normal(size=(6,3))
    v=rng.normal(size=(3,6))
    h=rng.normal(size=(1,6,6))
    dy=rng.normal(size=(1,6,3))
    eps=np.array([.001,.0001,.00001])[:,None,None]
    o=t.perturb(g0,y0,g0+(h+h.swapaxes(1,2))*eps,y0+dy*eps,v)
    for tag,power in [('linear',1),('error',2),('higher',3)]:
        n=np.linalg.norm(o[tag],axis=1)
        np.testing.assert_allclose(n[1:]/n[:-1],.1**power,rtol=.01)


def test_square_symmetry():
    x,y,r=t.layout(.63,1.,16,16)
    np.testing.assert_allclose(np.sort(r.reshape(16,16,-1),axis=2),
                              np.sort(r.reshape(16,16,-1).transpose(1,0,2),axis=2))
