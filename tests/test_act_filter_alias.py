import numpy as np
from actx import act_filter_alias as z


def test_gaussian_products_on_plane():
    x,w=z.roots_legendre(256)
    r=(x+1.)*7.
    h=z.a.basis(r)
    for k in [0.,1.,8.,4.*np.pi,8.*np.pi]:
        gram=(h.T*(7.*w*2.*np.pi*r*z.j0(k*r)))@h
        np.testing.assert_allclose(gram[:5],z.analytic(k)[:5],atol=1.e-11,rtol=2.e-11)


def test_linear_response():
    coeff=np.random.default_rng(119).normal(size=(4,5))
    v=np.c_[coeff,np.zeros(4)]
    freq=z.integral(.5)
    g,r=freq(0.)
    g1,r1=freq(4.*np.pi)
    b=z.prediction(coeff,freq)[0]
    def output(q):
        return np.diag(v@np.linalg.solve(g+q*g1,r+q*r1))
    eps=.0005
    numeric=(output(eps)-output(-eps))/eps
    np.testing.assert_allclose(b['predicted'],numeric,atol=1.e-10,rtol=1.e-7)
