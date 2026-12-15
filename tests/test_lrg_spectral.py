import numpy as np
import pytest
from actx import lrg_spectral as m


def synthetic():
    raw = np.zeros((1,2*169))
    n,v = m.unpack(raw)
    n[:] = [10.,20.]
    v[...,0] = 1.
    v[:,0,:,:,1] = .5
    v[:,1,:,:,1] = .2
    for i in range(4):
        for j in range(3):
            galaxy = np.array([i+1.,-10.,2.,j])
            random = np.array([0.,1.,2.,3.])
            v[:,0,i,j,2:6] = galaxy
            v[:,1,i,j,2:6] = random
            v[:,0,i,j,6:10] = .5*galaxy
            v[:,1,i,j,6:10] = .2*random
    return raw


def test_paired_field_and_aperture_order():
    y = m.estimate(synthetic())
    native, match = m.select(y)
    np.testing.assert_allclose(native[0,:6],[.05,-.55,0.,-.15,-.05,-.2],atol=1.e-12)
    np.testing.assert_allclose(native[0,6:],[.10,-1.10,0.,-.15,-.10,-.25],atol=1.e-12)
    np.testing.assert_allclose(match[0,8:],[-.05,-.05,-.1,-.1],atol=1.e-12)
    np.testing.assert_allclose(match[0,8:],match[0,4:8]-match[0,:4],atol=1.e-12)
    lost = m.residuals(y)
    np.testing.assert_allclose(lost[:,0]+lost[:,1],lost[:,2],atol=1.e-12)


def test_centring_removes_an_offset_in_difference_field():
    raw = synthetic()
    y = m.estimate(raw)
    _,v = m.unpack(raw)
    v[...,2:6] += np.arange(4.)
    v[...,6:10] += v[...,1:2]*np.arange(4.)
    updated = m.estimate(raw)
    np.testing.assert_allclose(updated[:,:,:,0],y[:,:,:,0],atol=1.e-13)
    assert not np.allclose(updated[:,:,:,1],y[:,:,:,1])


def test_zero_training_population():
    raw = synthetic()
    _,v = m.unpack(raw)
    v[:,1,1,2,0] = 0.
    with pytest.raises(ArithmeticError):
        m.estimate(raw)
    meta,out = m.joint([np.repeat(raw,6,axis=0)],(6,0),reps=99)
    assert not meta["usable"] and meta["missing"]==99 and not any(out.values())


def test_joint_covariance_gives_paired_error():
    rng = np.random.default_rng(157)
    raw = np.repeat(synthetic(),36,axis=0)
    _,v = m.unpack(raw)
    v[:,0,:,:,6:10] += rng.normal(0.,.3,(36,4,3,4))
    meta,out = m.joint([raw[:16],raw[16:]],(6,0),reps=399)
    assert meta["usable"] and len(out["test"])==24
    err = next(t["se"] for t in out["test"] if t["field"]=="triple_delta")
    cov = {(x["first"],x["second"]):x["cov"] for x in out["map_cov"]
           if x["window"]=="native" and x["order"]=="compatible"}
    np.testing.assert_allclose(err**2,cov["y4","y4"]+cov["triple","triple"]-2*cov["y4","triple"])
