import numpy as np
import pytest

from actx import lrg_orbit as m


def sample():
    # Three sites of each population. The first and third G sites gain 1 and .5.
    fields = np.array([3.,1.,7.,3.,1.,5.])[:,None]
    return dict(tag=np.array([0,0,0,2,2,2]),u=np.array([2.,1.,1.5,1.,1.,1.]),
                dz=np.full(6,2),r=np.array([.1,2.,.3,.1,2.,.3]),
                actual=fields,orbit=fields.copy(),n_orbit=np.array([16,16,5,16,16,5]))


def result(s):
    x = m.pack(np.array([[10.,20.]]),np.zeros(6,int),s,(2,),2)
    out = m.estimate(x,1)
    return dict(zip(m.TERMS,out[0,0],strict=True))


def test_radial_only_injection_and_dropped_positions():
    r = result(sample())
    np.testing.assert_allclose([r["radius"],r["system"],r["angle"],r["residual"]],
                                [.1,0.,0.,.1],atol=1.e-14)
    np.testing.assert_allclose([r["dp"],r["dropped_dp"],r["full_change"],r["reference"]],
                                [.1,.05,.65,-.1],atol=1.e-14)
    np.testing.assert_allclose([r["dropped_centered"],r["full_residual"]],[.2,.2])


def test_direction_and_system_injections_and_offsets():
    s = sample()
    s["actual"][0] += 2.
    s["orbit"][0] += 1.5
    obs = result(s)
    np.testing.assert_allclose([obs["radius"],obs["system"],obs["angle"]],[.1,.15,.05])
    s["actual"] += 18.
    s["orbit"] += 18.
    s["u"][3] += 2.
    alt = result(s)
    np.testing.assert_allclose([alt["radius"],alt["system"],alt["angle"]],[0.,.15,.05],atol=1.e-12)
    s["orbit"] += 100.
    last = result(s)
    for k in ["angle","radius","system","residual","full_residual"]:
        np.testing.assert_allclose(alt[k],last[k],atol=1.e-13)


def test_empty_profile_bins_are_unusable():
    s = sample()
    s["n_orbit"][4] = 0
    with pytest.raises(ArithmeticError):
        result(s)
    with pytest.raises(ValueError):
        m.pack(np.array([[10.,20.]]),np.zeros(6,int),s,(2,2),2)


def test_solid_angle_endpoints_and_score():
    i,b = m.bins(np.array([0.,2.1,2.1/np.sqrt(2.)]),6,np.array([6.,5.,6.]))
    assert b==12
    np.testing.assert_array_equal(i,[6,5,9])
    with pytest.raises(ValueError):
        m.bins(np.array([2.2]),2)
