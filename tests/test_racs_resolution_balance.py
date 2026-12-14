import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
import pytest
from actx import racs_resolution_balance as m


def test_logistic_overlap_balances_and_matches_independent_solver():
    rng=np.random.default_rng(990)
    n=1500
    x=np.c_[np.ones(n),rng.normal(size=(n,6))]
    f=(rng.random(n)<expit(x[:,1]*1.9-.5*x[:,3]+.5)).astype(int)
    beta,w,_,gap,mass=m.overlap(x,f)
    def fit(b):
        z=x@b
        return np.sum(np.logaddexp(0.,z)-f*z),x.T@(expit(z)-f)
    ref=minimize(fit,np.zeros(x.shape[1]),jac=True,method='BFGS',tol=1.e-8)
    np.testing.assert_allclose(beta,ref.x,atol=5.e-7)
    np.testing.assert_allclose(abs(w[f==0]).sum(),1.)
    np.testing.assert_allclose(abs(w[f==1]).sum(),1.)
    assert 0.<mass<n and np.all(w[f==0]<0.) and np.all(w[f==1]>0.)
    np.testing.assert_allclose(w@x,0.,atol=1.e-8)
    np.testing.assert_allclose(w@(x@beta+7.*f),7.,atol=1.e-8)
    v,_,_,_,_=m.overlap(x,1-f)
    np.testing.assert_allclose(beta,-v,atol=1.e-8)


def test_deleted_outcomes_and_features_cannot_change_result():
    rng=np.random.default_rng(991)
    n=600
    f=rng.integers(0,2,n)
    x=np.c_[np.ones(n),rng.normal(size=(n,4))]
    y=rng.normal(size=(n,5))
    keep=np.arange(n)%2==1
    score,_=m.score(x,f,y,keep)
    x[~keep]=200.
    f[~keep]=3
    y[~keep]=np.nan
    ref,_=m.score(x,f,y,keep)
    np.testing.assert_array_equal(score,ref)
    with pytest.raises(ValueError):
        m.overlap(x,f)


def test_separation_does_not_create_fake_support():
    f=np.arange(100)%2
    with pytest.raises(m.Unsupported) as err:
        m.overlap(np.c_[np.ones(100),f],f)
    assert err.value.n_error==0 and err.value.margin>0. and err.value.mass<1.e-6
