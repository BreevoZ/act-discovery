import numpy as np
from actx import moving_sign_sim as s


def test_mean():
    w=np.arange(1.,25.)
    w=w/w.sum()
    for name in s.MODELS:
        mu=s.drifts(w,name)
        if name in ('mixed','two'):
            np.testing.assert_allclose(mu.sum(axis=0),[4.,4.,0.])
        if name=='mixed':
            np.testing.assert_array_equal(mu[:,0]*mu[:,1],0.)
        if name in ('single','skew','paired'):
            np.testing.assert_allclose(mu.sum(axis=0),[20.,0.,0.])


def test_all():
    rng=np.random.default_rng(134)
    w=np.arange(1.,13.)
    w=w/w.sum()
    for name in s.MODELS:
        m=s.drifts(w,name)
        for _ in range(12):
            c=s.generate(rng,m,w,name)
            val=np.empty((len(w),2,2))
            val[:,0,0]=c[:,0]+c[:,1]
            val[:,1,1]=c[:,0]-c[:,1]
            val[:,0,1]=val[:,1,0]=c[:,2]
            z=s.rs.al.Q@val@s.rs.al.Q.T
            b=z.sum(axis=0)
            denom=z-w[:,None,None]*b
            t=s.rs.al.directions(b,denom)
            p=s.all_t(c,w,s.student.ppf(.95,len(w)-1))
            assert p[1]==(t['one']<.05)


def test_bounds():
    for name in s.MODELS:
        n=s.one_model(np.ones(14)/14.,name,18823,rounds=22,draws=32)
        assert n[0]>=n[1] and n[3]>=n[4]
