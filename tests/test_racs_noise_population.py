import numpy as np
from actx import racs_noise_population as u


def sample():
    rng=np.random.default_rng(113)
    x=np.log(rng.uniform(19.,60.,(200,2)))
    p=u.expit(u.affine(*x.T)@np.array([-1.,.6,.9]))
    return u.Sample(x,np.full(200,.27),np.full(200,22.),p,np.arange(200)%5)


def test_zero_noise_and_input_immutability():
    v=sample()
    x=v.x.copy()
    for key in u.CASES:
        z,_,_,_=u.data(v,np.zeros((len(v.x),6)),key)
        np.testing.assert_array_equal(z[:,:2],v.x)
        if key!='shifted':
            np.testing.assert_array_equal(z[:,2:],v.x)
    np.testing.assert_array_equal(v.x,x)


def test_joint_errors_have_correct_covariance():
    for cov in [u.n.a.analytic([1.,1.]),u.n.a.ring(.63)]:
        x=np.array(u.errors(np.eye(2),cov))
        np.testing.assert_allclose(x@x.T,cov)


def test_against_direct_loss():
    v=sample()
    beta=u.fixed(v)
    np.testing.assert_allclose(beta,[-1.,.6,.9])
    pair=u.draw(v,14)
    row=u.probe(beta,v,pair,14,'cut25')
    vals,g,_,_=u.data(v,pair[1],'cut25')
    a,b,c,d=vals.T
    old=u.expit(u.affine(a,b)@beta)
    new=u.expit(u.affine(1.5*a-.5*c,b)@beta)
    direct=v.prob*np.log(new/old)+(1.-v.prob)*np.log((1.-new)/(1.-old))
    np.testing.assert_allclose(row['gain_prob'],1000.*direct[g].mean())
    np.testing.assert_array_equal(g,c-a<np.log(1.12))
