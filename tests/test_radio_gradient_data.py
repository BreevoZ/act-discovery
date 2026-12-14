from io import BytesIO
import numpy as np
import pytest
from actx import radio_gradient_data as g


def test_sparse_join_reorders_and_keeps_missing_data():
    data=b'field[a]\nfield[tag]\nfield[z]\n<DATA>\n1|x|3|\n2|f|4|\n5|q||\n<END>\n'
    r=g.extra(BytesIO(data),np.array([2,0]),['tag','z','a'],['tag'])
    np.testing.assert_equal(r['tag'],['q','x'])
    np.testing.assert_equal(r['z'],[np.nan,3.])
    np.testing.assert_equal(r['a'],[5.,1.])
    for bad in [[3],[0,0],[-1],[]]:
        with pytest.raises(ValueError):
            g.extra(BytesIO(data),np.array(bad),['a'])
    with pytest.raises(ValueError):
        g.extra(BytesIO(data[:-7]),np.array([0]),['z'])


def test_strip_footprint_recovery_uses_correct_anchor():
    v=dict(n_row=np.arange(4),s_row=np.arange(10,14),
           n_dec=np.array([-34.5,-37.,-38.,-30.5]),s_dec=np.array([-34.6,-37.,-38.,-30.6]),
           sep=np.zeros(4))
    p={'north':dict(n_row=np.array([0,2,3])),'south':dict(s_row=np.array([11]))}
    np.testing.assert_equal(g.align(v,p),np.array([1,1,0,0],bool))
    v['s_dec'][0]=-39.
    p['south']['s_row']=np.array([10])
    with pytest.raises(ValueError):
        g.align(v,p)


def test_cut_direction_and_separation():
    v=dict(n_flux=np.array([19.,45.,90.,90.]),s_flux=np.array([22.,55.,119.,119.]),
           sep=np.array([11.,15.,8.,16.]),n_near=np.full(4,101.),
           s_near=np.array([91.,100.,90.,100.]))
    np.testing.assert_equal(g.sample(v),[0,1,0,0])
    np.testing.assert_equal(g.sample(v,'faint'),[1,0,0,0])
    np.testing.assert_equal(g.sample(v,radius=20.,isolate=0.),[0,1,1,1])
