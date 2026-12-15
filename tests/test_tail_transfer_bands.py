import numpy as np
import pytest
from actx import tail_transfer_bands as b


def test_hermite_exact_for_cubic():
    k = b.w.design(3)
    assert b.hermite_bound(k, 10) == 0.
    x = np.linspace(0., 1., 193)
    np.testing.assert_allclose(b.hermite(b.interpolation(k, 10), x), k(x), atol=1.e-13)
    with pytest.raises(ValueError):
        b.hermite_bound(k, 0)
    with pytest.raises(ValueError):
        b.hermite(b.interpolation(k, 10), np.array([1.01]))


def test_hermite_fourth_derivative_limit():
    k = b.w.Window(np.array([0.,0.,0.,0.,1.]), np.empty(0))
    x = (np.arange(8)+.5)/8.
    np.testing.assert_allclose(abs(b.hermite(b.interpolation(k,8),x)-k(x)), b.hermite_bound(k,8))
    for item in b.windows().values():
        assert b.normalizer(item, 'test')['bound'] < 1.e-8
