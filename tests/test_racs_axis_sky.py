import numpy as np
import pandas as pd
from scipy.special import eval_jacobi
from actx import racs_axis_sky as a


def test_full_sky_addition_and_pa_convention():
    ra=np.array([4.,67.,170.,240.,323.,359.])
    dec=np.array([-70.,-52.,14.,83.,51.,-63.])
    p=a.w.a.d.pairs(pd.DataFrame(dict(ra=ra,dec=dec)),lo=0.,hi=179.99)
    assert len(p.i)==15
    for ell in [2,3,10,21]:
        y=np.stack(list(a.harmonics(ell,ra,dec)))
        assert len(y)==2*ell+1
        np.testing.assert_allclose(np.sum(abs(y)**2,axis=0),1.,atol=1.e-9,rtol=0.)
        corr=(y[:,p.i].conj()*y[:,p.j]).sum(axis=0)*p.frame()
        theta=np.deg2rad(p.sep)
        ref=np.cos(theta*.5)**4*eval_jacobi(ell-2,0.,4.,np.cos(theta))
        np.testing.assert_allclose(corr,ref,atol=1.e-9,rtol=0.)


def test_observed_linear_plus_quadratic_injection():
    rng=np.random.default_rng(3157)
    w=pd.DataFrame(dict(id=np.arange(64),ra=rng.uniform(0.,2.,64),dec=rng.uniform(-46.,-44.,64),
                        pa=rng.uniform(0.,180.,64)))
    m=a.w.setup(w)
    center,valid,_=m.h.reference(m.code,m.y,np.ones(64,bool))
    signal=np.exp(1.j*rng.uniform(0.,np.pi,64))
    a.check_sign(m,signal,center,valid)
