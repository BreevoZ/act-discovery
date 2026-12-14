import numpy as np
from actx import act_filter_signed as z


def test_crossed_design():
    w=np.arange(1,11,dtype=float)
    w/=w.sum()
    k=np.arange(10)%3
    g=np.arange(10.)[:,None]
    h=np.array([-.2,0.,1.])
    t=z.crossed(g+h,w,k)
    np.testing.assert_allclose(t['position_sd']**2,w@(g[:,0]-w@g[:,0])**2)
    np.testing.assert_allclose(t['interaction_sd'],0.,atol=1.e-11)
    assert t['weight_sd']>.1
    m=z.crossed(np.broadcast_to(h,(len(k),len(h))),w,k)
    np.testing.assert_allclose(m['between_sd'],m['cross_sd'])


def test_negative_response():
    a=dict(measured=np.array([-.00003,.4]),aperture=np.array([.3,.5]),
           log=np.log(np.array([1.e8,1.5625])),ratio=np.ones(2))
    np.testing.assert_allclose(z.sensitivity(a),[-.0001,.8])
