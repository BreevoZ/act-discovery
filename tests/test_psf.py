import numpy as np
from actx.psf_response import GRID,gaussian_check,make_kernel
from actx.aperture import radial,poisson_terms
from actx.empirical import split_values


def test_transfer_reduces_to_gaussian():
    theta=np.array([3.,9.])
    s=np.array([14.])
    beam=make_kernel(theta,s,np.array([1.]),maximum=120,nk=150,nr=100)
    np.testing.assert_allclose(beam,radial(GRID)[2]*(s[0]/(theta[:,None]*60))**2,atol=1.e-12)


def test_mixture_response_matches_analytic_elliptical_blur():
    theta=np.array([3.,6.])
    sigma=np.array([7.,18.,37.])
    w=np.array([.42,.38,.2])
    beam=make_kernel(theta,sigma,w,maximum=390,nk=560,nr=360)
    table=gaussian_check(theta,sigma,w,beam)
    assert table.loc[table.model=='empirical','error'].abs().max()<.001


def test_random_thinning_converges_to_factorial_pair():
    n=np.array([3,1,4,5])
    x=np.array([.1+.3j,-.1,.1j,.2j])
    u=np.array([.4,-.1,.2,.1])
    A,B=split_values(11,n,x,u,40000)
    _,_,exact_a,exact_b=poisson_terms(n,x,u)
    for rep,exact in ((A,exact_a),(B,exact_b)):
        assert abs(rep.mean()-exact)<5*np.std(rep)/np.sqrt(len(rep))
