import numpy as np
import pandas as pd
import pytest
from actx import racs_second as r


def test_projection_and_reservation():
    assert sum(r.count(j) for j in r.PARTS)==293316
    assert sum(r.cap(j) for j in r.PARTS)==55167984
    np.testing.assert_array_equal(np.vstack([r.expected(j) for j in r.PARTS]),r.STRIPES)
    for j in r.PARTS:
        params=r.query(j)
        assert r.TABLE in params['QUERY']
        assert 'dec_corr >=' in params['QUERY']
        assert 'total_flux >= 8' in params['QUERY']
        assert params['MAXREC']==str(r.count(j)+1)
        assert r.a.path(j)!=r.path(j)
    with pytest.raises(ValueError):
        r.query(6)


def test_low2_integrity_uses_corrected_coordinates():
    z=pd.DataFrame(np.ones((2,len(r.COLUMNS.split(',')))),columns=r.COLUMNS.split(','))
    z.id=[3,5]
    z.total_flux=[8.,31.]
    z.dec=[-39.99,-39.89]
    z.dec_corr=[-40.0001,-39.889]
    truth=np.array([[-41,1,3,3],[-40,1,5,5]])
    r.check(z,-41.,-39.,truth)
    with pytest.raises(ValueError):
        r.check(z.iloc[::-1],-41.,-39.,truth)
    with pytest.raises(ValueError):
        r.check(z.iloc[:1],-41.,-39.,truth)
    with pytest.raises(ValueError):
        r.check(z.assign(dec_corr=z.dec),-41.,-39.,truth)
    with pytest.raises(ValueError):
        r.check(z.assign(total_flux=7.99),-41.,-39.,truth)
