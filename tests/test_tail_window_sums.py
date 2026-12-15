import numpy as np
import pytest
from actx import tail_window_sums as a


def patch():
    shape = (112, 120)
    rng = np.random.default_rng(23157)
    maps = [rng.normal(size=shape).astype('>f4') for _ in range(4)]
    masks = [np.ones(shape, dtype='>f4')] + [np.full(shape, 128, np.uint8) for _ in range(2)]
    return maps, masks


def test_wrap_and_encoding():
    maps, masks = patch()
    window = a.w.design()
    p = np.array([[.25, 51.75, .07]])
    masks[2][53, -2] = 129
    z = a.evaluate(p, window, maps, masks, threads=1)[0]
    x, area, _, _ = a.w.lattice(np.rad2deg(.07), .25, .75)
    col, row = np.mgrid[-40:41, -40:41]
    h = np.sin((row-.75)*a.im.STEP/2.)**2 + np.cos(.07)*np.cos(.07+(row-.75)*a.im.STEP)*np.sin((col-.25)*a.im.STEP/2.)**2
    keep = h <= a.w.FRACTION
    u, v = col[keep]%maps[0].shape[1], row[keep]+51
    weight = a.w.native(window, x, area)
    values = [(weight@m[v,u].astype(float))*k for m,k in zip(maps, a.im.SCALES, strict=True)]
    np.testing.assert_allclose(z[:4], values, atol=1.e-7)
    assert z[4] == len(u) and z[5] == 2 and z[6] > 0.


def test_footprint_buffer_and_shape_checks():
    maps, masks = patch()
    window = a.w.design()
    p = np.array([[.25, 51.75, .07]])
    with pytest.raises(ValueError):
        a.evaluate(p, window, [maps[0].astype(float)]+maps[1:], masks)
    with pytest.raises(ValueError):
        a.evaluate(p, window, maps, masks[:2])
    with pytest.raises(ArithmeticError):
        a.evaluate(p-1., window, maps, masks)
    masks[0][52, 0] = .981
    with pytest.raises(ArithmeticError):
        a.evaluate(p, window, maps, masks)


def test_degree_check():
    with pytest.raises(ValueError):
        a.clenshaw(a.w.design(10))
    assert len(a.clenshaw(a.w.design())) == 17
