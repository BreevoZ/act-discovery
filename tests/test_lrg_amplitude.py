import numpy as np
import pytest
from actx import lrg_amplitude as m


def sample():
    raw = np.zeros((1,2,m.DIM))
    n,y,v = m.unpack(raw)
    n[:] = [100.,200.]
    for k,amp in enumerate([1.,2.]):
        mult = np.array([1.,5.,amp,5.*amp])
        v[:,k,...,0] = 10.*amp
        v[:,k,...,1:5] = mult
        v[:,k,...,5:9] = mult*.5
        v[:,k,...,9:13] = mult*.1
        y[:,k,0] = 60.*amp
        y[:,k,1] = 12.*amp
    return raw


def test_reference_scale_cures_synthetic_transfer_error():
    raw = sample()
    y = m.forecast(raw)
    np.testing.assert_allclose(y[0,:2,2,0,0],[.54,1.08])
    np.testing.assert_allclose(y[0,:2,2,0,1],[1.08,.54])
    np.testing.assert_allclose(y[...,0],y[...,4])
    effects = m.terms(y[:,:,2])
    np.testing.assert_allclose(effects["score_part"],0.,atol=1.e-14)
    np.testing.assert_allclose(effects["step"],effects["uncertainty_part"])
    step,precision = m.contrasts(y)
    np.testing.assert_allclose(step[...,1],0.,atol=1.e-14)
    assert (precision>0.).all()


def test_no_response_to_global_unit_change_or_own_training_marks():
    raw = sample()
    base = m.forecast(raw)
    _,y,v = m.unpack(raw)
    v[..., [3,4,7,8,11,12]] *= 1.e-4
    np.testing.assert_allclose(m.forecast(raw),base)
    v[:,0,...,0] += 5.
    y[:,0] -= 1.
    other = m.forecast(raw)
    np.testing.assert_array_equal(other[:,0,...,1:],base[:,0,...,1:])
    assert not np.array_equal(other[:,1],base[:,1])


def test_missing_training_cells_drop_all_targets():
    raw = sample()
    _,_,a = m.unpack(raw)
    a[:,0,0,4,2] = 0.
    with pytest.raises(ArithmeticError):
        m.forecast(raw)
    blocks = [np.repeat(raw[0,i:i+1],4,axis=0) for i in range(2)]
    meta,out = m.joint(blocks,(6,0),99)
    assert meta["missing"]==99 and not any(out.values())
