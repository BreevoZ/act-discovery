import numpy as np
from actx import even_curve as c


def test_recover_and_separate_odd_and_even():
    rng=np.random.default_rng(601)
    q=rng.uniform(-5.,5.,320)
    z=np.column_stack([np.ones(len(q)),q>0.,rng.normal(size=len(q))])
    x=np.column_stack([q,c.ramps(abs(q))])
    w=x[:,:2]-z@np.linalg.lstsq(z,x[:,:2],rcond=None)[0]
    b=rng.normal(size=(len(c.KNOT),4))
    y=x@b+z@rng.normal(size=(3,4))
    m=c.moments(q,z,y,w)
    np.testing.assert_allclose(m['response']@b,m['actual'],atol=1.e-10)
    np.testing.assert_allclose(np.linalg.solve(m['gram'],m['rhs']),b,atol=1.e-10)
    np.testing.assert_allclose(x[:,1:].sum(axis=1),np.minimum(4.,abs(q)))


def test_held_out_training_influence():
    rng=np.random.default_rng(207)
    x=rng.normal(size=(7,13,4))
    g=x.transpose(0,2,1)@x
    y=rng.normal(size=(7,4,2))
    a=rng.normal(size=(7,2,4))
    a[:,:,0]=0.
    same,held=c.transfer(g,y,a)
    right=0.
    for i in range(len(g)):
        j=np.arange(len(g))!=i
        right+=a[i]@np.linalg.solve(g[j].sum(axis=0),y[j].sum(axis=0))
    np.testing.assert_allclose(right,held[0])
    np.testing.assert_allclose(same[0],a.sum(axis=0)@np.linalg.solve(g.sum(axis=0),y.sum(axis=0)))
    for k,(v,infl) in enumerate([same,held]):
        delta=1.e-6
        g1=g.copy()
        y1=y.copy()
        g1[4]*=1.+delta
        y1[4]*=1.+delta
        pert=c.transfer(g1,y1,a)[k][0]
        np.testing.assert_allclose((pert-v)/delta,infl[4],atol=1.e-7)
