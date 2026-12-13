import numpy as np
from scipy.optimize import minimize
import pytest
from actx import square_gain as c


def example(seed=52):
    rng=np.random.default_rng(seed)
    X=rng.normal(size=(21,60,2))
    y=rng.normal(size=(21,60,3))
    X[:,:,1]+=rng.normal(size=21)[:,None]*X[:,:,0]
    G=X.transpose(0,2,1)@X
    S=X.transpose(0,2,1)@y
    return G,S,X,y


def test_nuisance_removal_and_derivative():
    g,s,x,y=example()
    t,u=c.pieces(g,s)
    # Compare to one nuisance column per group.
    w,b,h,d=c.context(g)
    design=np.column_stack([x[:,:,1].ravel(),np.eye(len(g)).repeat(x.shape[1],axis=0)*x[:,:,0].reshape(-1,1)])
    numbers=np.linalg.lstsq(design,y.reshape(-1,3),rcond=None)[0][0]
    np.testing.assert_allclose(numbers,t['local'],atol=1.e-10)
    for j in [0,4,10]:
        weight=np.ones(len(g))
        weight[j]+=1.e-5
        q,_=c.pieces(weight[:,None,None]*g,weight[:,None,None]*s)
        np.testing.assert_allclose((q['delta']-t['delta'])/1.e-5,u[j],atol=3.e-7)
    full,_,_=c.a.joint(g,s)
    np.testing.assert_allclose(t['pool'],full[1])
    np.testing.assert_allclose(t['delta'],full[1]-numbers)


def test_rms_witness():
    g,s,x,y=example()
    w,b,h,d=c.context(g)
    t,u=c.pieces(g,s)
    H=w@h**2
    tilted=t['gain_mean'][None,:]+h[:,None]*(t['pool']*(d.sum()+H)/H)
    np.testing.assert_allclose(np.sqrt(w@(tilted-t['gain_mean'])**2/w.sum()),t['free_rms'])
    witness=g[:,:,0,None]*tilted[:,None,:]
    np.testing.assert_allclose(witness.sum(axis=0),s.sum(axis=0),atol=1.e-10)
    alt,_=c.pieces(g,witness)
    np.testing.assert_allclose(alt['local'],0.,atol=1.e-10)
    np.testing.assert_allclose(alt['pool'],t['pool'],atol=1.e-10)


@pytest.mark.parametrize('seed',range(4))
def test_gain_minimum(seed):
    rng=np.random.default_rng(seed)
    w=np.exp(rng.normal(size=13))
    p=w/w.sum()
    b=rng.normal(size=len(w))
    for t in [p@b,.95*b.min()+.05*b.max(),.01*b.min()+.99*b.max(),np.median(b)]:
        r=c.gain(w,b,t)
        assert r.min()>=0.
        eq=np.stack([p,p*b])
        rhs=np.array([1.,t])
        cost=lambda f:p@(f-1.)**2
        # Solve independently with generic constrained optimization.
        ref=minimize(cost,np.ones(len(w)),method='SLSQP',jac=lambda f:2.*p*(f-1.),
             constraints=dict(type='eq',fun=lambda f:eq@f-rhs,jac=lambda f:eq),
             bounds=[(0.,None)]*len(w),options=dict(maxiter=1000,ftol=1.e-10))
        assert ref.success
        np.testing.assert_allclose(eq@r,rhs,atol=1.e-10)
        np.testing.assert_allclose(cost(r),ref.fun,atol=1.e-7)


def test_gain_infeasible_boundary_and_ties():
    w=np.array([2.,1.,2.,4.])
    b=np.array([1.,0.,1.,-1.])
    assert c.gain(w,b,1.1) is None
    np.testing.assert_allclose(c.gain(w,b,1.),[2.25,0.,2.25,0.])
    np.testing.assert_allclose(c.gain(w,np.zeros(4),0.),np.ones(4))
    with pytest.raises(ValueError):
        c.gain(w*0.,b,0.)
    with pytest.raises(ValueError):
        c.context(np.zeros((6,2,2)))
    with pytest.raises(ValueError):
        c.context(np.repeat(np.eye(2)[None],6,axis=0))


def test_injection_and_truncated_tilt():
    from actx import square_gain_mock as sim
    g,s,x,y=example()
    w,b,h,r=c.context(g)
    z=h/np.sqrt(w@h**2/w.sum())
    f=sim.nonnegative(w,z)
    assert f.min()>=0.
    np.testing.assert_allclose(w@f/w.sum(),1.)
    np.testing.assert_allclose(w@(f-1.)**2/w.sum(),.25)
    result=sim.inject(g,n=170).set_index(['case','term'])
    assert result.loc['positive','pool'].expected>0.
    np.testing.assert_allclose(result.loc['adverse','pool'].expected,
                               .060*np.sqrt(w.sum()*(w@h**2))/(r.sum()+w@h**2))
    np.testing.assert_allclose(result.loc['both','pool'].expected,.004)
    np.testing.assert_allclose(result.loc['gradient_X','area'].expected,.004)
