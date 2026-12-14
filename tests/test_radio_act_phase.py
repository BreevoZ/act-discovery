import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.optimize import minimize
from actx import radio_act_phase as m


def sample():
    rng=np.random.default_rng(281451)
    n=1400
    alpha=rng.normal(-.62,.39,n)
    f=np.exp(rng.uniform(np.log(18.),np.log(300.),n))
    q=rng.uniform(-.8,.8,n)
    v=pd.DataFrame(dict(flux=f,odd=q,alpha=alpha,ra=rng.uniform(0.,360.,n),
         band=np.where(f<30.,'faint','original'),area=np.where(np.arange(n)%2,'north','south')))
    x=m.features(f,alpha)
    y=(rng.random(n)<expit(-2.+x[:,1]+3.*x[:,3])).astype(float)
    return v,x,y


def test_newton_and_independent_likelihood():
    v,x,y=sample()
    coef=m.fit(x,y)
    def check(u):
        z=x@u
        return (np.logaddexp(0.,z).sum()-y@z+.5*u[1:]@u[1:],
                x.T@(expit(z)-y)+np.r_[0.,u[1:]])
    alt=minimize(check,np.zeros(len(coef)),jac=True,method='BFGS')
    np.testing.assert_allclose(coef,alt.x,atol=2.e-5)
    assert np.max(abs(check(coef)[1]))<1.e-7


def test_targets_and_deleted_positions_cannot_train_own_model():
    v,x,y=sample()
    z=m.design(v)
    north=m.group(v)['north']
    use=v.ra.values<300.
    base=m.evaluate(z,north,y,use)
    y1=y.copy()
    y1[~use]=1.-y1[~use]
    np.testing.assert_equal(base,m.evaluate(z,north,y1,use))
    y1[north]=1.-y1[north]
    other=m.evaluate(z,north,y1,use)
    np.testing.assert_equal(base[:,north[use]],other[:,north[use]])
    assert np.max(abs(base[:,~north[use]]-other[:,~north[use]]))>.05


def test_adjustment_sign_and_log_gains():
    g=m.b.G['south']
    k=m.b.d.RATIO
    true=-.7
    raw=true-g/k
    np.testing.assert_allclose(m.b.adjust(raw,1.,'south'),true)
    z=np.array([[0.,0.],[3.,-3.]])
    v=m.score(z,np.array([1.,0.]))
    np.testing.assert_allclose(v[0,:,:5],0.)
    np.testing.assert_allclose(v[1,:,0],np.log(2.*expit(3.)))
    assert (v[1,:,1]>0.).all()
