import numpy as np
import pandas as pd
from actx import racs_affine as z


def sample():
    return pd.DataFrame(dict(found=[True,False,True,False,True],R=[.05,.13,.12,.09,-.1],
               act=[1,1,1,0,0],p1=[20.,30.,40.,60.,70.],mid_peak=[22.,27.,35.,50.,68.]))


def test_missing_bounds_and_unknown_fluxes():
    w=sample()
    v,g=z.contributions(w)
    h=z.estimate(v,g)
    assert np.isclose(h[2]-h[1],4.*.05*abs(z.BETA)*1000./len(w))
    assert np.isclose(h[0],h[1]-z.LIMIT)
    w.loc[~g,'p1']=.01
    w.loc[~g,'mid_peak']=1.e4
    w.loc[~g,'R']=1.e3
    x,s=z.contributions(w)
    np.testing.assert_allclose(x,v)
    np.testing.assert_array_equal(s,g)


def test_loss_derivative_and_convexity():
    w=sample()
    v,g=z.contributions(w)
    eta,_=z.probability(w)
    def score(k):
        x=eta-z.BETA*k*np.clip(w.R.values-.034,-.05,.05)
        return 1000.*(np.logaddexp(0.,x)-w.act.values*x)
    np.testing.assert_allclose(v[g,3],((score(-1.e-5)-score(1.e-5))/2.e-5)[g],atol=1.e-6)
    np.testing.assert_allclose(v[g,4],(score(0.)-score(.5))[g])
    assert np.all(v[g,4]<=.5*v[g,3])
    assert z.critical(z.LIMIT)==80.
