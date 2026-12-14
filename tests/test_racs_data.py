import numpy as np
from scipy.spatial import cKDTree
from actx import racs_data as d


def tree(ra):
    v=dict(ra=np.asarray(ra),dec=np.full(len(ra),-35.),id=np.arange(len(ra)))
    return cKDTree(d.o.rb.xyz(v['ra'],v['dec'])),v


def test_complete_tree_blocks_false_reciprocal():
    # Unselected RACS neighbors are still present in the reference tree.
    v=tree([359.999,0.,89.,269.])
    w=tree([359.99995,89.00001,269.5])
    z=d.join(np.array([0,2,3]),v,w)
    np.testing.assert_equal(z['back'],[False,True,True])
    np.testing.assert_equal(z['row'],[0,1,2])
    assert 2.<z['near'][0]<3. and z['sep'][-1]>100.
    d.direct(z,v[1],w[1])


def test_stored_anchor_limits_and_frozen_selection():
    n=8
    v=dict(dec=np.array([-49.,-48.,-41.,-40.,-36.,-30.1,-30.,-29.]),flux=np.full(n,40.),
        lat=np.full(n,-22.),n=np.ones(n),near=np.full(n,91.),sep=np.full(n,10.),
        back=np.ones(n,bool),p_near=np.full(n,121.),p_flux=np.ones(n))
    np.testing.assert_equal(d.fit_rows(v,'nvss'),[3,4,5])
    np.testing.assert_equal(d.fit_rows(v,'sumss'),[1,2,3,4,5])
    np.testing.assert_equal(d.primary(v,'S2'),[1,2])
    v['p_near'][3]=90.
    v['flux'][5]=300.
    np.testing.assert_equal(d.primary(v,'N'),[4])
    np.testing.assert_equal(d.primary(v,'S1'),[4])
