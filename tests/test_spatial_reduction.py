import numpy as np
import pytest
from scipy.optimize import minimize
from scipy.stats import t
from actx import spatial_reduction as d


def test_linear_loading_against_dense_optimization():
    rng=np.random.default_rng(81874)
    for n in [5,9,14]:
        for q in [1,2,4,n]:
            for x in [np.arange(1.,n+1),np.ones(n),np.sqrt(rng.integers(1,80,n)),
                      np.r_[np.ones(n-1),2.]]:
                w=d.weights(x,q)
                assert (w>=0.).all()
                np.testing.assert_allclose(w@w,1.,atol=1.e-10)
                np.testing.assert_allclose(w.sum(),np.sqrt(q),atol=1.e-10)
                assert w@x+1.e-10>=d.weights(x,q,'top')@x
                if q==n or q==1 or x.max()==x.min():
                    continue
                opt=minimize(lambda u:-x@u,np.full(n,np.sqrt(q)/n),jac=lambda u:-x,
                    method='SLSQP',bounds=[(0.,1.)]*n,options=dict(ftol=1.e-10,maxiter=200),
                    constraints=[dict(type='eq',fun=lambda u:u.sum()-np.sqrt(q),jac=lambda u:np.ones(n)),
                        dict(type='ineq',fun=lambda u:1.-u@u,jac=lambda u:-2.*u)])
                assert opt.success or abs(opt.fun+x@w)<1.e-6
                np.testing.assert_allclose(-opt.fun,x@w,rtol=2.e-7,atol=1.e-8)
    with pytest.raises(ValueError):
        d.weights(np.ones(4),5)


def test_equal_variance_unequal_observations():
    p=np.repeat(np.arange(6),[2,3,4,5,8,11])
    n=np.arange(1.,len(p)+1)
    for q in [1,2,4]:
        a=d.design(p,n,q)
        assert len(a.load)==(6 if q<4 else 4)
        h=(p[:,None]==p[None,:]).astype(float)
        np.testing.assert_allclose(a.weight@h@a.weight.T,np.eye(len(a.load))*q,atol=1.e-10)
        for u in [0.,.15,.8,.99]:
            c=(1.-u)*np.eye(len(p))+u*h
            np.testing.assert_allclose(a.weight@c@a.weight.T,np.eye(len(a.load))*(1.-u+q*u))
        y=np.outer(n,[2.,-5.,4.])
        np.testing.assert_allclose(a.response(y),np.outer(a.load,[2.,-5.,4.]))
        np.testing.assert_allclose(d.fit(a.load,a.response(y))[0],[2.,-5.,4.])
        np.testing.assert_allclose(a.shares.sum(),1.)
        rec=a.record()
        assert rec['kept']<=n.sum()
        np.testing.assert_allclose(rec['conditional_mass'],rec['effective'])


def test_pivot_against_dense_orthogonal_projections():
    rng=np.random.default_rng(71)
    p=np.repeat(np.arange(8),[1,2,4,4,3,6,5,10])
    mass=rng.integers(1,30,len(p)).astype(float)
    v=rng.normal(size=(len(p),7))
    h=(p[:,None]==p[None,:]).astype(float)
    for a in [.5, .75,1.]:
        c=d.Coherence(p,mass,v,a)
        assert c.n==len(p)-8-int(a!=1.)
        x=v/mass[:,None]**a
        z=mass**(1.-a)
        def rss(M):
            A=M@z
            W=M@x
            fit=np.linalg.lstsq(A[:,None],W,rcond=None)[0] if np.linalg.norm(A)>1.e-8 else np.zeros((1,7))
            return ((W-np.outer(A,fit))**2).sum(axis=0)
        b=np.linalg.qr((p[:,None]==np.arange(8)).astype(float),mode='complete')[0].T
        prev=np.inf
        for rho in [0.,.1,.3,.6,.98]:
            cov=(1.-rho)*np.eye(len(p))+rho*h
            vals,u=np.linalg.eigh(cov)
            inv=u@np.diag(vals**-.5)@u.T
            test=rss(b[:8]@inv)/c.g/(rss(b[8:]@inv)/c.n)
            np.testing.assert_allclose(test,c.statistic(rho))
            assert np.all(test<prev)
            prev=test
        upper=c.inverse(.05)
        ok=upper>0.
        np.testing.assert_allclose(c.probability(upper)[ok],.05,atol=1.e-9)
        assert np.all(c.probability(0.)[~ok]<=.05)


def test_student_interval_independent_fit_matches_mean():
    rng=np.random.default_rng(169)
    y=rng.normal(size=(10,8))
    v,se,l,u=d.fit(np.ones(len(y)),y,.1)
    np.testing.assert_allclose(v,y.mean(axis=0))
    np.testing.assert_allclose(se,y.std(axis=0,ddof=1)/np.sqrt(10.))
    np.testing.assert_allclose(u-l,2*t.ppf(.95,9)*se)
