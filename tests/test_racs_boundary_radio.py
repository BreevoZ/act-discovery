import numpy as np
import pytest
from scipy.optimize import check_grad
from actx import racs_boundary_radio as b


def test_envelope_gradient_and_classification():
    rng=np.random.default_rng(928)
    snr=np.exp(rng.uniform(np.log(16.),np.log(500.),20000))
    theta=np.array([1.04,.05,.74])
    truth=b.envelope(snr,theta)
    ratios=truth+rng.normal(size=len(snr))*.025
    flags=(ratios>=truth).astype(int)
    params=(np.log(snr/100.),ratios,2.*flags-1.,.007)
    assert check_grad(lambda p:b.loss(p,*params)[0],lambda p:b.loss(p,*params)[1],theta)<1.e-5
    fitted,rows=b.solve(snr,ratios,flags)
    np.testing.assert_allclose(b.envelope(snr,fitted),truth,atol=.0006)
    assert len(rows)==4
    assert np.mean((ratios>b.envelope(snr,fitted))!=flags)<.001


def test_unusable_data_rejected():
    with pytest.raises(ValueError):
        b.solve(np.array([2.,0.]),np.ones(2),np.array([0,1]))
    with pytest.raises(ValueError):
        b.solve(np.ones(3),np.ones(3),np.array([0,2,1]))
    with pytest.raises(ValueError):
        b.solve(np.ones(3),np.ones(3),np.ones(3))
