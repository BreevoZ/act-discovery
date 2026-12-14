import numpy as np
from scipy.optimize import brentq
from actx import radio_mirror_checks as r

c=r.c


def test_link_wrap_and_transitive():
    ra=np.array([0.,359.999,.001,270.,210.,270.001])
    x=c.links(ra,np.full(len(ra),-35.),4.)
    np.testing.assert_equal(x[:,None]==x[None,:],np.array([
        [1,1,1,0,0,0],[1,1,1,0,0,0],[1,1,1,0,0,0],[0,0,0,1,0,1],
        [0,0,0,0,1,0],[0,0,0,1,0,1]],bool))


def test_covariance_and_identical_patterns_cancel():
    x=np.array([[.4,0.],[0.,.4],[-.2,0.],[0.,-.2],[-.2,0.],[0.,-.2]])
    v=c.sandwich(np.repeat([0,1,2],2),x)
    np.testing.assert_allclose([v['se'],v['corr'],v['cov']],[0.,1.,.24])
    x[1,1]=.3
    v=c.sandwich(np.repeat([0,1,2],2),x)
    np.testing.assert_allclose(v['se'],.1)


def test_score_derivative_by_direct_perturbation():
    rng=np.random.default_rng(1338)
    q=rng.uniform(-.8,.8,500)
    tags=np.arange(500)%2
    v=c.Count(tags,None,None,None,q)
    influence,beta=c.influence(v)
    for j in [0,3,25,234]:
        use=tags==tags[j]
        def fit(x):
            w=np.ones(len(q))
            w[j]+=x
            return brentq(lambda z: (q[use]*w[use])@(1.-np.tanh(z*q[use])),-3.,3.)
        np.testing.assert_allclose((fit(1.e-4)-fit(-1.e-4))/2.e-4,influence[j,tags[j]],
                                 atol=1.e-8)
        np.testing.assert_allclose(fit(0.),beta[tags[j]],atol=1.e-10)


def test_sign_tail_exhaustive_and_reproducible():
    z=c.sign_test(np.array([1.,1.,1.,1.]),19)
    assert z['p']==.125 and z['exact']==1
    x=np.arange(-5,14)
    assert c.sign_test(x,9)==c.sign_test(x,9)


def test_full_threshold_covariance():
    q=np.array([1.,.2,3.])
    a=r.m.Model(q,np.array([1,2,3]),q+np.arange(3)[:,None],None)
    d=r.m.Model(q,np.array([2,3,5]),q-np.arange(3)[:,None],None)
    p,y,z=r.combine([a,d])
    np.testing.assert_equal(p,[1,2,3,5])
    np.testing.assert_allclose(z.mean(axis=1),[q,q+.5,q+.5,q-1.])
