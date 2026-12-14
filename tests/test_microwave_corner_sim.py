import numpy as np
from actx import microwave_corner_sim as c


def test_same_measurement_after_assignment():
    z=c.sample(40321,rho=.8)
    q=c.sample(40321,rho=0.)
    np.testing.assert_allclose(z['corner'],q['corner'],atol=1.e-12)
    assert abs(z['half'].mean()-q['half'].mean())<.1
    assert z['other'].mean()>q['other'].mean()+20.


def test_population_invariance_and_failures():
    z={k:c.analytic(**v) for k,v in c.CASES.items()}
    np.testing.assert_allclose(z['allocation']['collapse'],-15.)
    np.testing.assert_allclose(z['model']['collapse'],-9.)
    assert z['loss']['corner']< -1.
    np.testing.assert_allclose(z['cancellation']['collapse'],-15.)
    assert np.isnan(z['balanced']['collapse'])
    assert z['allocation']['other']>z['allocation']['favored']+9.


def test_first_moments_agree():
    z=c.sample(7892,128,**c.CASES['loss'])
    t=c.analytic(**c.CASES['loss'])
    for k in ['favored','other','corner','half','balanced','pooled']:
        assert abs(z[k].mean()-t[k])<.24
