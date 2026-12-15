import numpy as np
import pytest

from actx import lrg_forecast as m


def synthetic():
    raw = np.zeros((1,2,152))
    n,y,bins = m.unpack(raw)
    n[0] = [[10.,100.],[30.,200.]]
    y[0,:,0] = [[4.,6.,8.],[9.,8.,7.]]
    bins[...,0] = 1.
    bins[0,0,...,1] = 2.
    bins[0,1,...,1] = np.arange(12).reshape(2,6)
    bins[0,:,0,1,1,2] = [2.,3.]
    bins[0,:,0,0,0,3] = [1.,1.]
    return raw


def test_opposite_training_and_unequal_pooled_populations():
    raw = synthetic()
    out = m.predict(raw)[0]
    np.testing.assert_allclose(out[0,0,0],[.4,1.1,.8,1.4])
    np.testing.assert_allclose(out[0,1,0],[0.,.055,.03,0.])
    np.testing.assert_allclose(out[1,0,0],[.3,.2,.2,.2])
    np.testing.assert_allclose(out[2,2,0,3],20./40.-2./300.)
    np.testing.assert_allclose(out[2,2,3,0],29./40.)


def test_target_field_never_trains_own_prediction():
    raw = synthetic()
    base = m.predict(raw)
    _,y,bins = m.unpack(raw)
    bins[:,0,...,1] += 4.
    y[:,0] -= 10.
    updated = m.predict(raw)
    np.testing.assert_array_equal(base[:,0,...,1:],updated[:,0,...,1:])
    assert np.max(abs(base[:,1]-updated[:,1]))>.3
    assert not np.array_equal(base[:,0,...,0],updated[:,0,...,0])


def test_redshift_and_precision_contrasts():
    pred = m.predict(synthetic())
    values, margins = m.contrasts(pred)
    np.testing.assert_allclose(values[0,0,3],13./40.-(20./40.-2./300.))
    np.testing.assert_allclose(margins[0].sum(axis=1),.4*np.array([13./40.,29./40.]))


def test_whole_draw_dropped_on_empty_bin():
    raw = synthetic()
    _,_,bins = m.unpack(raw)
    bins[0,0,1,1,4,0] = 0.
    with pytest.raises(ArithmeticError):
        m.predict(raw)
    blocks = [np.repeat(raw[0,i:i+1],3,axis=0) for i in range(2)]
    meta,tables = m.joint(blocks,(6,0),reps=19)
    assert not meta["usable"] and meta["missing"]==19 and not any(tables.values())
    # The observed profile can have support even though too many draws lose it.
    blocks[0][0] = synthetic()[0,0]
    meta,tables = m.joint(blocks,(6,0),reps=99)
    assert not meta["usable"] and 1<meta["missing"]<99 and not any(tables.values())
