import numpy as np
from actx import registration_synthetic as s


def test_angular_alias_and_block_null():
    x=np.arange(120)
    block=x//20
    b=s.amplitudes(x,block,np.array([2,5]))
    np.testing.assert_allclose(b,0.,atol=1.e-10)
    a=s.amplitudes(x,block,np.array([2]),x%2==0)
    np.testing.assert_allclose(a,10.)
    q=s.null(a,np.array([10.]),n=160,period=np.array([2]))
    np.testing.assert_allclose(q,np.rint(q),atol=1.e-10)
    assert q.max()<=6.+1.e-10 and q.min()<1.


def test_null_and_angular_control():
    rng=np.random.default_rng(694)
    lat=rng.uniform(-48.,15.,30000)
    null=s.phase(s.unrelated(lat,rng,4.,'uniform'))
    assert abs(null['effect'])<.04
    a=s.phase(s.sim.render(lat,4.,'floor',rng))
    b=s.phase(s.sim.render(lat,4.,'round',rng))
    assert a['effect']>.2 and b['effect']<-.2
