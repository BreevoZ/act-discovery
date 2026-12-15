import numpy as np
import pytest

from actx import tail_transfer_sums as t


def test_two_bands_native_wrap():
    maps = [np.random.default_rng(j).normal(size=(128,145)).astype('>f4') for j in range(4)]
    p = np.array([[144.9,57.75,.17]])
    kernels = list(t.b.windows().values())
    result = t.evaluate(p,kernels,maps,1)[0]
    col,row = np.mgrid[-42:43,-42:43]
    lon = (col+.1)*t.im.STEP
    lat = (row-.75)*t.im.STEP
    area = np.cos(.17+lat)
    x = (np.sin(.5*lat)**2 + area*np.cos(.17)*np.sin(.5*lon)**2)/t.b.w.FRACTION
    use = x <= 1.
    assert result[-1] == use.sum()
    for k, kernel in enumerate(kernels):
        weight = t.b.w.native(kernel,x[use],area[use])
        ref = [(weight@m[row[use]+57,col[use]%145].astype(float))*s for m,s in zip(maps, t.im.SCALES, strict=True)]
        np.testing.assert_allclose(result[4*k:4*k+4],ref,atol=3.e-7,rtol=1.e-10)
    with pytest.raises(ValueError):
        t.evaluate(p,kernels,maps[:-1])
    with pytest.raises(ValueError):
        t.evaluate(p,kernels, [m.astype(float) for m in maps])
    with pytest.raises(ArithmeticError):
        t.evaluate(p,kernels,maps,10)


def test_separation_is_not_a_cell_split():
    ra = np.array([359.8,.1,350.,100.])
    dec = np.zeros(4)
    paired = np.array([True,False,False,True])
    sets = t.separation(ra, dec, paired, np.array([0,1,0,2]))
    np.testing.assert_array_equal(sets['cells'], [False,True,False,False])
    np.testing.assert_array_equal(sets['separated'], [False,False,True,False])
    np.testing.assert_array_equal(sets['outside'], [False,True,True,False])
    with pytest.raises(ValueError):
        t.separation(ra, dec, np.ones(4,bool), np.arange(4))
