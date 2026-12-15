import numpy as np
import pytest
from scipy.special import eval_legendre

from actx import tail_window as w


def test_constraints_and_scale():
    a = w.design()
    x, weight = w.nodes(165)
    np.testing.assert_allclose([weight @ a(x), a(1.), a(1.1)], 0., atol=3.e-11)
    np.testing.assert_allclose(a.energy, weight @ a(x)**2)
    np.testing.assert_allclose(w.integral_positive(a.coeff)[0], 1.)
    assert a(0) > 0. and a.eigenvalues[0] > w.design(4).eigenvalues[0]
    with pytest.raises(ValueError):
        w.design(2)
    with pytest.raises(ValueError):
        a(-.1)


def test_sectoral_identity():
    x = np.linspace(.01, .95, 31)
    r = np.sqrt(4.*w.FRACTION*x*(1.-w.FRACTION*x))
    angle = 2.*np.pi*np.arange(40)/40
    ell = np.array([0, 1, 4, 7, 19])
    actual = np.mean([w.orientation(x, r, 0., a, ell) for a in angle], axis=0)
    expected = eval_legendre(ell[:, None], 1.-2.*w.FRACTION*x)
    np.testing.assert_allclose(actual, expected, atol=1.e-12)


def test_lattice():
    x, area, east, north = w.lattice(-32., .4, .75)
    np.testing.assert_allclose(east**2+north**2, 4.*w.FRACTION*x*(1.-w.FRACTION*x), atol=1.e-16)
    weight = w.native(w.design(), x, area)
    np.testing.assert_allclose([weight.sum(), abs(weight).sum()], [0., 2.], atol=1.e-14)
    with pytest.raises(ValueError):
        w.native(w.design(), np.zeros_like(x), area)
    with pytest.raises(ValueError):
        w.lattice(55., 0., 0.)


def test_transform_and_reference():
    a = w.design(12)
    response, _ = w.transform(a, 3500, order=89)
    fraction = w.multipole_energy(response, a.energy)
    np.testing.assert_allclose(fraction[500:3001].sum(), a.eigenvalues[0], atol=1.e-9)
    e = np.array([0, 1, 3600, 5700])
    f = 2.*np.sin(2.1*w.ARCMIN/2.)**2
    x, weight = w.nodes(100)
    direct = (eval_legendre(e[:, None], 1.-f*x)-eval_legendre(e[:, None], 1.-f*(x+1.))) @ weight
    np.testing.assert_allclose(w.aperture_response(e), direct, atol=1.e-8)


def test_taper_and_cut():
    ell = np.arange(4002)
    a = w.harmonic_filter(ell, 1.6, 4000, .2)
    b = w.harmonic_filter(ell, 1.6, 4000, 0.)
    assert (a <= b).all() and b[4000] > 0. and b[4001] == a[4000] == 0.
    np.testing.assert_allclose(a[:3201], b[:3201])
    np.testing.assert_allclose(a[3600]*2., b[3600])
