import numpy as np
import pandas as pd
from actx import tail_lensing_sums as m


def test_common_offsets_ignore_asymmetric_coverage():
    mask = np.ones((3, 11), dtype=bool)
    other = mask.copy()
    mask[:, 1:4] = False
    other[0, 0] = False
    other[1, 7:] = False
    other[2, 8:] = False
    a, ok = m.footprints(mask, other)
    np.testing.assert_array_equal(ok, [False, False, True])
    np.testing.assert_allclose(a[2], [1., 0., 0., 0., -.25, -.25, -.25, -.25, 0., 0., 0.])
    np.testing.assert_array_equal(m.footprints(other, mask)[0], a)


def test_depth_sums_use_same_cells():
    size = m.p.r.MIN
    tag = np.repeat([0, 1, 2], [size-1, size, 2*size])
    ctr = np.arange(len(tag))
    d = pd.DataFrame(dict(block=tag, ntile=ctr % 4 + 1, z=.55, north=True, fraction=.9,
                          tracer=1, dec=28.+tag*2, C=ctr % 3 + 1., id=ctr))
    flag = np.ones(len(tag), bool)
    out, base = m.sums(d, ctr[:, None].astype(float), flag, np.arange(3), 'all')
    np.testing.assert_array_equal(base[:, 0], [0., size, 2*size])
    subs = [m.sums(d, ctr[:, None].astype(float), flag, np.arange(3), cut) for cut in m.CUTS[2:]]
    np.testing.assert_allclose(sum(r[0] for r in subs), out, atol=1.e-7)
    np.testing.assert_allclose(sum(r[1] for r in subs), base)
    _, other = m.sums(d, ctr[:, None].astype(float), flag, np.arange(3), 'above30')
    np.testing.assert_array_equal(other[:, 0], [0., 0., 2*size])
