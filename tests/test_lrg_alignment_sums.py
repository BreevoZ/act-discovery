import numpy as np
import pytest

from actx import lrg_alignment_sums as m


def test_angular_edges_and_redshift_order():
    r = np.array([0.,2.1,2.1001,5.,5.001,10.])
    z = np.array([.6,.8,.4,.7,.84,.54])
    radial, depth = m.classes(r, z, np.full(6,.6))
    np.testing.assert_array_equal(radial,[0,0,1,1,2,2])
    np.testing.assert_array_equal(depth,[0,2,3,1,2,1])
    with pytest.raises(ValueError):
        m.classes(r+.01, z, np.full(6,.6))


def test_raw_grouped_decomposition_by_pair():
    g = np.array([1,1,1,1,2,2])
    shell = np.array([0,0,1,0,2,1])
    z = np.array([0,0,1,2,0,2])
    data = np.arange(24).reshape(6,4)/3.
    w = np.array([.7,1.3,1.,.6,.25,1.75])
    keep = shell < 2
    t = m.grouped(g,3,shell,z,data,[(keep,w)])
    expected = np.column_stack((np.ones(len(g)), data))
    for j in range(3):
        use = keep & (g==j)
        got = t[j,:,:,0].sum(axis=(0,1))
        np.testing.assert_allclose(got[0],expected[use].sum(axis=0))
        np.testing.assert_allclose(got[1],(w[use]-1.) @ expected[use], atol=1.e-14)
    np.testing.assert_allclose(t[1,0,2,0,1,1:], (w[3]-1.)*data[3])


def test_two_clusters_straddling_seam():
    cl = m.s.c.Catalog(np.array([.01,359.9,170.]), np.zeros(3), np.ones(3))
    near, j, r, multiple = m.endpoints(np.array([359.99,25.,170.1]), np.zeros(3), cl)
    np.testing.assert_array_equal(near, [0,2])
    np.testing.assert_array_equal(j,[0,2])
    np.testing.assert_allclose(r,[1.2,6.])
    np.testing.assert_array_equal(multiple,[True,False])
