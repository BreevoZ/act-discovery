import numpy as np
from numpy.polynomial.legendre import leggauss
from actx.locate import Population,Fit,model,window,TRANSFORM,PIVOT


def test_gaussian_step_response():
    x,w=leggauss(140)
    for sign in [-1.,1.]:
        u=(x+1.)*6.
        for v in [-.3,0.,.9]:
            shifted=window(sign*u-v)
            expected=-sign*(1.-v*v)*np.exp(-.5*v*v)
            np.testing.assert_allclose(6.*w@shifted,expected,atol=5.e-13)
        np.testing.assert_allclose((w*u)@window(sign*u),0.,atol=5.e-13)
    np.testing.assert_allclose(TRANSFORM@model(),[0.,2./3.],atol=1.e-15)


def test_location_gradient_and_grid():
    g=np.random.default_rng(571)
    n,m=1270,5680
    p=Population(np.repeat(np.arange(127),10),g.normal(size=n))
    f=Fit(p,g.integers(n,size=m),g.uniform(-.8,.3,m),g.uniform(.2,.6,m),g.uniform(.3,2.,m))
    r=model()
    h=.04
    y,se,z=f.compute(r)
    value,gradient=f.objective(r,h)
    np.testing.assert_allclose(-value,y[0])
    np.testing.assert_allclose(-gradient,y[1:3])
    for j in range(2):
        opt1=r+np.eye(2)[j]*1.e-6
        opt2=r-np.eye(2)[j]*1.e-6
        v1=f.compute(opt1)[0]
        v2=f.compute(opt2)[0]
        np.testing.assert_allclose((v1[:3]-v2[:3])/2.e-6,y[[1+j,3+j,4+j]],rtol=1.e-6)
    tab=f.grid(h=.04,gamma=np.array([2./3.]),b=np.array([r[0]]))
    np.testing.assert_allclose(tab[0][0],y[0],atol=se[0]*.03)
    np.testing.assert_allclose(tab[1][0],se[0],rtol=.01)
    np.testing.assert_allclose(z.sum(axis=0),0.,atol=1.e-11)


def test_known_radius():
    x,w=leggauss(50)
    i=np.repeat(np.arange(80),len(x))
    inside=i%2==0
    z=np.linspace(.21,.61,40)[i//2]
    r=np.log(1.03)-.51*z+np.where(inside,-1.,1.)*(1.+np.tile(x,80))*.24
    pop=Population(np.arange(80)//8,np.tile([1.,-1.],40))
    # Small deterministic asymmetries avoid a singular variance on the quadrature data.
    fit=Fit(pop,i,r,z,np.tile(w,80)*(1.+(i%7)*1.e-4))
    q,peak,_=fit.optimum(model(np.log(1.03)-.51*PIVOT+.004,.54))
    np.testing.assert_allclose(peak,model(np.log(1.03)-.51*PIVOT,.51),atol=2.e-6)
    assert q['ok']
