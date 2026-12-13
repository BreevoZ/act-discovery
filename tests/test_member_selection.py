import numpy as np
from actx import member_selection as m


def test_skewness_and_thinning():
    for law in m.LAWS:
        for p in m.DEPTH:
            idx,t=m.moments(law,p)
            np.testing.assert_allclose(t['unit'][0,0],m.VAR+m.third(law))
            if p<1.:
                assert (t['unit'][0,2]<0.)==(law=='symmetric')
                assert t['all'][0,3]>=t['joint'][0,3]>=t['unit'][0,3]-1.e-12
            else:
                np.testing.assert_allclose(t['unit'][0],t['unit'][1],atol=1.e-12)


def test_area_batches():
    law='gamma'
    p=.45
    idx,t=m.moments(law,p)
    v=m.sample(law,p,np.random.default_rng(713821),idx,17)
    for key,q in v.items():
        assert q.shape==(17,2,4) and np.isfinite(q).all()
        np.testing.assert_allclose(q[:,:,0]-q[:,:,1],q[:,:,2],atol=1.e-11)
        assert np.max(abs(q.mean(axis=0)-t[key]))<.26
