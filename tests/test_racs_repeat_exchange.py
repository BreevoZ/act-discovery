import numpy as np
from actx import racs_repeat_exchange as m


def test_nonoverlapping_and_local_exchange():
    p=m.a.t.d.Pairs(np.array([0,1,2,3]),np.array([1,2,3,4]),np.array([3.,2.,4.,5.]),
                    np.arange(4)*.29,np.arange(4)*.47)
    q=m.pairing(p,np.ones(4,bool),5)
    np.testing.assert_array_equal(q.i,[1,3])
    rng=np.random.default_rng(19)
    x,y=rng.normal(size=(2,5))+1.j*rng.normal(size=(2,5))
    s,n,v=m.exchange(x,y,q)
    np.testing.assert_allclose(s-n,v)
    h=m.flips(np.stack([v.real,v.imag],axis=1),rng,2048)
    possible=np.array([a*v[0]+b*v[1] for a in [-.5,.5] for b in [-.5,.5]])
    z=h[:,0]+1.j*h[:,1]
    assert np.all(np.min(abs(z[:,None]-possible),axis=1)<1.e-10)
    assert all(np.any(abs(z-val)<1.e-10) for val in possible)
