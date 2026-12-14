import numpy as np
import pytest
from scipy.optimize import minimize
from actx import flux_tilt as q


@pytest.mark.parametrize('order',[1,3,6,12,24])
def test_quadrature_preserves_polynomial_moments(order):
    rng=np.random.default_rng(4478)
    t=np.r_[rng.uniform(-1.,1.,size=1024),np.ones(220),-np.ones(180)]
    nodes,w=q.quadrature(t,order)
    assert nodes.min()>=-1.-1.e-12 and nodes.max()<=1.+1.e-12 and np.all(w>=0.)
    for i in range(order*2):
        np.testing.assert_allclose(w@nodes**i,np.mean(t**i),atol=1.e-12)
    z,p=q.quadrature(np.ones(17),order)
    np.testing.assert_equal([z,p],np.ones((2,1)))


def example(degree=2):
    rng=np.random.default_rng(24819)
    n=36
    cells=rng.integers(0,n,size=13000)
    u=rng.uniform(-1.55,2.29,len(cells))
    x=rng.normal(size=n)*.17
    a=np.zeros((n,degree,degree+3))
    a[np.arange(n),0,np.arange(n)%3]=1.
    a[:,0,3]=x
    for j in range(1,degree):
        a[:,j,j+3]=-.5
    shift=.7
    r=u-shift*x[cells]
    h=np.array([-.13,-.16,-.24])[cells%3]*r-.5*.17*r*r
    p=rng.uniform(.35,.79,n)[cells]*np.exp(h)
    assert p.max()<1.
    return cells,u,p,a


@pytest.mark.parametrize('degree',[2,4])
def test_response_scale_and_gradient(degree):
    c,u,y,d=example(degree)
    v=q.Profile(c,u,y,d)
    keep=np.ones(36)
    keep[::6]=0.
    truth=np.r_[[-.13,-.16,-.24,.7*.17,.17],np.zeros(degree-2)]
    for h in [keep,np.ones_like(keep)]:
        w,fit,_=v.fit(h)
        np.testing.assert_allclose(w,truth,atol=1.e-10)
        f=w+np.linspace(-.03,.03,len(w))
        c0=v.evaluate(f,h)
        z,p,n=v.direct(f)
        np.testing.assert_allclose(z,c0.scores,atol=1.e-11)
        np.testing.assert_allclose(np.bincount(c,n),v.k,atol=1.e-10)
        if h.all():
            np.testing.assert_allclose(p,c0.gradient,atol=1.e-10)
        for j in range(len(w)):
            step=np.eye(len(w))[j]*1.e-5
            plus,minus=v.evaluate(f+step,h),v.evaluate(f-step,h)
            derivative=((plus.scores-minus.scores)@h)/2.e-5
            np.testing.assert_allclose(c0.gradient[j],derivative,atol=1.e-5,rtol=1.e-7)
            np.testing.assert_allclose(c0.info[j],(minus.gradient-plus.gradient)/2.e-5,
                                       atol=1.e-4,rtol=1.e-6)


def test_poisson_fixed_effect_direct_comparison():
    c,u,y,d=example()
    obs=np.random.default_rng(67109).binomial(1,y)
    v=q.Profile(c,u,obs,d)
    theta,fit,_=v.fit()
    x=(q.powers(u,2)[:,None,:]@d[c]).squeeze(1)
    design=np.column_stack([x,np.eye(36)[c]])
    def poisson(t):
        f=design@t
        return np.exp(f).sum()-obs@f,(np.exp(f)-obs)@design
    full=minimize(poisson,np.zeros(design.shape[1]),jac=True,method='BFGS',options={'gtol':1.e-7})
    assert np.max(abs(full.jac))<1.e-4
    np.testing.assert_allclose(full.x[:len(theta)],theta,atol=1.e-6)
    np.testing.assert_allclose(np.exp(design@full.x),v.direct(theta)[2],atol=1.e-6)


def test_fieller_pieces_against_direct_inversion():
    gen=np.random.default_rng(7507)
    z=np.linspace(-100.,100.,12001)
    for b,k in [*gen.normal(size=(30,2)),(0.,0.),(5.,0.),(0.,4.)]:
        h=gen.normal(size=(2,2))
        v=h@h.T
        pieces=q.fieller(b,k,v,2.8)
        ok=np.zeros(len(z),bool)
        for lo,hi in pieces:
            ok|=(z>=lo)&(z<=hi)
        np.testing.assert_equal(ok,(b-z*k)**2<=2.8**2*(v[0,0]-2*z*v[1,0]+z*z*v[1,1]))
    assert q.fieller(5.,0.,np.eye(2),1.)[0][0]==-np.inf
    assert q.fieller(1.,1.,np.eye(2),1.)==[(0.,np.inf)]
    assert q.combine([(2,3),(-3,-2),(1,2)])==[(-3,-2),(1,3)]
