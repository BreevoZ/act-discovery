import numpy as np
import pandas as pd
import pytest
from actx import racs_shape_input as a


def test_row_integrity():
    w=pd.DataFrame(dict(id=[2,1,3],dec_corr=[-50.,-52.,-51.],field_id=['A','A','B'],
                         psf_maj=[15.,15.,15.],psf_min=[13.,13.,13.]))
    ids=a.expected(0,w)
    np.testing.assert_array_equal(ids,[1,3])
    np.testing.assert_array_equal(a.expected(1,w),[2])
    y=pd.DataFrame(dict(id=ids,maj_axis=14.,min_axis=13.,pa=[12.,170.]))
    a.check(0,y,ids)
    for bad in [y.iloc[::-1],y.assign(pa=np.nan),y.assign(min_axis=15.),y.iloc[:1]]:
        with pytest.raises(ValueError):
            a.check(0,bad,ids)
    ref=a.expected(-1,w)
    z=ref.assign(psf_pa=0.)[a.KEY+a.BEAM]
    np.testing.assert_array_equal(z.nrow,[2,1])
    a.check(-1,z.iloc[::-1],ref)
    with pytest.raises(ValueError):
        a.check(-1,z.assign(field_id='A'),ref)
    with pytest.raises(AssertionError):
        a.check(-1,z.assign(nrow=1),ref)


def test_acquisition_scope():
    p=a.query(-1,278)
    assert 'COUNT(*) AS nrow' in p['QUERY'] and p['MAXREC']=='279'
    q=a.query(5,27000)
    assert q['QUERY'].startswith('SELECT id,maj_axis,min_axis,pa FROM AS110.racs_low2_v02')
    assert q['QUERY'].endswith('AND total_flux >= 15 AND total_flux < 500 ORDER BY id')
    assert q['MAXREC']=='27001' and a.cap(0,27000)<1000000
    with pytest.raises(ValueError):
        a.path(-2)
