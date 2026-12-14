import numpy as np
from actx import direction_stats as a


def test_mode_recovery():
    rng=np.random.default_rng(1352)
    w=rng.normal(size=(11,a.x.K))
    y=a.split(w)
    np.testing.assert_allclose(y[...,0]+y[...,1],y[...,2],atol=1.e-14)
    np.testing.assert_allclose(y[...,0]-y[...,1],y[...,3],atol=1.e-14)
    np.testing.assert_array_equal(y[:,*a.FOCUS,2],w[:,a.x.ORIGINAL[a.b.J]])
    np.testing.assert_array_equal(y[:,*a.FOCUS,3],w[:,a.x.ORIGINAL[a.b.I]])
    avg=a.averages(w)
    np.testing.assert_allclose(avg[:,:,0],y[...,:1].mean(axis=(2,3)),atol=1.e-14)
    np.testing.assert_allclose(avg[:,:,1],y[:,:,3:-2,0].mean(axis=2),atol=1.e-14)


def test_pair_design():
    rng=np.random.default_rng(11326)
    c=9
    z=dict(q=rng.uniform(.1,1.,(c,3)),h=rng.normal(size=(c,3,2,3)),
        table=rng.normal(size=(c,3,5,21,3)))
    y,u=a.estimate(z)
    np.testing.assert_allclose(y.sum(axis=0)[a.L],y.sum(axis=0)[2]-y.sum(axis=0)[1],atol=1.e-13)
    np.testing.assert_allclose(u.sum(axis=0),0.,atol=1.e-13)
    h=z['h'].sum(axis=0)
    q=z['q'].sum(axis=0)
    t=z['table'].sum(axis=0)
    X=t[:,3]-t[:,4]
    correction=np.einsum('bi,bijp->bjp',(h[:,0]-h[:,1])@a.b.d.t.al.TRACE,t[:,:3])
    ty=(X-correction/q[:,None,None])/q[:,None,None]
    np.testing.assert_allclose(ty[:,:,0]-ty[:,:,1],y.sum(axis=0)[:3,:,2],atol=1.e-13)
    v,info=a.scan(y[:,a.L,:,2],714)
    assert info['tests']==21 and info['draws']==2**(c-1)
    assert (v[-1]>=v[-2]).all()
