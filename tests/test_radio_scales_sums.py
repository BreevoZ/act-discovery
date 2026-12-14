import numpy as np
import pytest
from actx import radio_scales_sums as a


def test_oriented_radii_and_components():
    n = 64
    rng = np.random.default_rng(82)
    y = rng.normal(size=(n, 4, 3, 2))
    w = rng.uniform(.25, 1.7, n)
    bits = np.arange(n)
    groups = rng.integers(0, 5, n)
    keys, out = a.crossed(groups, w, bits, y)
    result = np.zeros_like(out)
    edges = a.d.EDGE
    for i in range(n):
        distances = edges[((1 << np.arange(6)) & i) > 0]
        for v, rad in enumerate(a.d.RADII):
            d = np.any(distances <= rad)
            ann = np.any((distances > rad) & (distances <= rad * np.sqrt(2)))
            for k, ok in enumerate([True, not d, not ann, not (d or ann)]):
                if ok:
                    for j in range(3):
                        z = np.r_[1., y[i, :, j].ravel()]
                        result[np.searchsorted(keys, groups[i]), j, v, :, k] += (
                            np.array([1., w[i]])[:, None] * z)
    np.testing.assert_allclose(result, out, atol=1.e-13)
    with pytest.raises(ValueError):
        a.crossed(groups, -w, bits, y)
