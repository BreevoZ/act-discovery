import numpy as np
import pandas as pd
import pytest
from scipy.spatial import cKDTree
from actx import companion_mask_data as m


def test_minimum_resolves_duplicates_and_absent_groups():
    v,i=m.minimum(np.array([0,2,0,2]),np.array([5,3,1,2]),np.array([1.,2.,1.,4.]),3)
    np.testing.assert_equal(v,[1.,np.inf,2.])
    np.testing.assert_equal(i,[1,-1,3])
    with pytest.raises(ArithmeticError):
        m.small(np.array([65536]))


def test_angular_and_spectral_neighbors_can_differ_across_seam():
    ra,dec=m.geo.destination(np.array([.01]),np.array([-30.]),
        np.array([0.,.7,4.2,5.2,5.8,7.2]),np.zeros(6))
    t=pd.DataFrame(dict(ra=np.r_[ra,125.],dec=np.r_[dec,4.],
           z=[.65,.65,.8,.653,.649,.65,.6]))
    u=m.rb.xyz(t.ra,t.dec)
    idx=np.array([0,6])
    d=m.neighbors(t,idx,cKDTree(u),u)
    m.validate(t,dict(index=idx,flow=[2],**d))
    assert t.ra[2]>359.
    np.testing.assert_array_equal(d['hist'][0],[1,0,1,1,0,0])
    np.testing.assert_array_equal(d['inner'][0],[1,0,0,0])
    np.testing.assert_equal(d['nclose'],[2,0])
    np.testing.assert_equal(d['angular_id'],[2,-1])
    np.testing.assert_equal(d['companion'],[4,-1])
    assert np.isclose(d['angle'][0],4.2)
    assert np.isinf(d['speed'][1])


def test_every_neighbor_compared_to_direct_spherical_search():
    rng=np.random.default_rng(2626)
    n=300
    t=pd.DataFrame(dict(ra=rng.uniform(-.3,.4,n)%360,dec=rng.uniform(5.,5.4,n),z=rng.uniform(.4,1.1,n)))
    u=m.rb.xyz(t.ra,t.dec)
    idx=np.arange(n)[::3]
    d=m.neighbors(t,idx,cKDTree(u),u)
    for j,i in enumerate(idx):
        r=abs(m.geo.vector(t.ra[i],t.dec[i],t.ra.values,t.dec.values))
        keep=(r>=4)&(r<7)
        assert keep.sum()==d['hist'][j].sum()
        z=m.C*abs(np.log((1+t.z.values[keep])/(1+t.z[i])))
        assert np.isclose(z.min(),d['speed'][j])
        assert np.isclose(r[keep].min(),d['angle'][j])
