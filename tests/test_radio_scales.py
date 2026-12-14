import numpy as np
from actx import radio_scales as z


def test_disentangle_aperture_and_query():
    rows, cols = np.meshgrid(np.arange(3), np.arange(3), indexing='ij')
    x = 4 + 2 * rows - 3 * cols + .5 * rows * cols
    np.testing.assert_array_equal(z.contrast(x), [5, -5, 2, 0, 4, 6, -6, -4])
    np.testing.assert_array_equal(z.contrast(x.T)[:3], [-5, 5, 2])
    np.testing.assert_array_equal(z.contrast(np.ones((3, 3))), np.zeros(8))


def test_depth_standardization_and_direction():
    levels = np.array([2, 3, 6, 10])
    mass = np.array([1., 5., 2., 3.])
    gal = np.zeros((4, 2, 4, 3, 4, 2))
    ref = np.zeros((4, 3, 3, 2, 4, 9))
    ref[..., 0] = 1
    for i, a, v in np.ndindex(4, 3, 3):
        ref[i, a, v, 0, 1, 1] = (i + 1) * (a - 2 * v)
    data = (levels, mass, gal, {})
    final = []
    for v in range(3):
        cells, w, y, info = z.pair(data, (levels * 2, ref), v)
        np.testing.assert_equal(cells, [1, 3, 5])
        np.testing.assert_equal(w, [6, 2, 3])
        np.testing.assert_allclose(y[:, 1], -y[:, 2])
        final.append(z.changes(y)[0, 2, 0, :, 0, 0])
    np.testing.assert_equal(z.contrast(np.stack(final, axis=1))[:3], [-22, 44, 0])


def test_two_countervailing_changes():
    data = np.broadcast_to(np.array([1., 4., -3., 2.])[None, None, :, None], (3, 6, 4, 5))
    np.testing.assert_array_equal(z.changes(data)[2, 4, :, 3], [3., -4., 1., 7.])
