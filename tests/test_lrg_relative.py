import numpy as np
import pytest

from actx import lrg_relative as m


def sample():
    n = np.array([[200., 800.]])
    values = np.zeros((1, 2, 2, 2, 2))
    values[0, :, :, 0, 0] = [[8., 6.], [64., 24.]]
    values[0, :, :, 1, 0] = [[4., 2.], [0., 0.]]
    values[..., 1] = values[..., 0]*np.array([3., 5.])[None, None, :, None]
    return n, values


def test_different_normalizations_and_symmetric_relative_changes():
    n,v = sample()
    raw = m.pack(n,v)
    x = m.estimate(raw)[0]
    np.testing.assert_allclose(x[:, :3], [[-.5,-.25,.25],[0.,1/3,1/3]],atol=1.e-15)
    np.testing.assert_allclose(x[:, -3:], [[.06,.06,0.],[.05,.05,0.]],atol=1.e-15)
    np.testing.assert_allclose(m.project(raw, "ratios")[0, -1], -1./12)
    np.testing.assert_allclose(m.project(raw, "fields")[0, -2:], [.11,0.],atol=1.e-15)
    pooled = m.estimate(m.pack(n, v, True))
    np.testing.assert_allclose(pooled[0,0,-3],.11)
    np.testing.assert_allclose(pooled[0,0,0],14./22.-1.)


def test_random_reweighting_offsets_and_rescaling():
    n,v = sample()
    v[0,1,0,1,:] = [16., 32.]
    x = m.estimate(m.pack(n,v))
    np.testing.assert_allclose(x[0,0,1], 12./20.-1.)
    np.testing.assert_allclose(x[0,0,-1],.02)
    n[:, 0] *= 3.
    v[:, 0] *= 3.
    corrected = m.estimate(m.pack(n,v))
    np.testing.assert_allclose(corrected,x,atol=1.e-14)
    v[..., 1] += v[..., 0]*12.
    after = m.estimate(m.pack(n,v))
    np.testing.assert_allclose(after[..., -1], x[..., -1],atol=1.e-14)
    np.testing.assert_allclose(after[..., -2]-x[..., -2],12.*x[..., 7])


def test_draws_fail_together_on_missing_random():
    n,v = sample()
    v[:,1,1,1,0] = -24.
    raw = m.pack(n,v)
    assert not m.supported(raw)[0]
    with pytest.raises(ArithmeticError):
        m.estimate(raw)
    with pytest.raises(ValueError):
        m.project(m.pack(n,v,True),"fields")
    meta, tests, cov = m.joint([np.repeat(raw,4,axis=0)],(6,0), reps=50)
    assert not meta["usable"] and meta["missing"]==50 and not tests and not cov


def test_joint_resampling_is_paired_and_reproducible():
    n,v = sample()
    rng = np.random.default_rng(556)
    v = np.repeat(v, 40, axis=0)
    v[..., 0] += rng.normal(0.,.1,v.shape[:-1])
    v[..., 1] += rng.normal(0.,.2,v.shape[:-1])
    raw = m.pack(np.repeat(n,40,axis=0),v)
    b = [raw[:20],raw[20:]]
    meta, tests, cov = m.joint(b,(6,0),reps=99)
    assert meta["usable"] and len(tests)==15 and len(cov)==81+36
    assert all(r["lo"]<r["value"]<r["hi"] for r in tests)
    assert tests == m.joint(b,(6,0),reps=99)[1]
