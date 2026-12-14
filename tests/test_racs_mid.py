import numpy as np
import pandas as pd
import pytest
from actx import racs_mid as r


def test_aggregate_counts_and_download_bounds():
    assert sorted(r.PINS)==r.PARTS and all(len(x[1])==64 for x in r.PINS.values())
    assert sum(r.count(j) for j in r.PARTS)==169167
    assert sum(r.cap(j) for j in r.PARTS)==15756136
    np.testing.assert_array_equal(np.vstack([r.expected(j) for j in r.PARTS]),r.STRIPES)
    for j in r.PARTS:
        params=r.query(j)
        assert 'AS110.racs_mid_25arcsec_sources_v01' in params['QUERY']
        assert 'dec_corr >=' in params['QUERY']
        assert 'total_flux >= 8' in params['QUERY']
        assert params['MAXREC']==str(r.count(j)+1-(r.N_PREFIX if j==0 else 0))
        assert r.a.path(j)!=r.path(j)
    with pytest.raises(ValueError):
        r.query(6)


def test_corrected_declination_and_integrity():
    z=pd.DataFrame(np.ones((2,len(r.COLUMNS.split(',')))),columns=r.COLUMNS.split(','))
    z.id=[3,5]
    z.total_flux=[8.,31.]
    z.dec_corr=[-40.0001,-39.889]
    truth=np.array([[-41,1,3,3],[-40,1,5,5]])
    r.check(z,-41.,-39.,truth)
    for bad in [z.iloc[::-1],z.iloc[:1],z.assign(dec_corr=-39.5),z.assign(flag=3),
                z.assign(total_flux=7.99),z.assign(id=[3,3]),z.assign(ra=np.inf)]:
        with pytest.raises(ValueError):
            r.check(bad,-41.,-39.,truth)


def test_protect_existing_downloads(monkeypatch,tmp_path):
    monkeypatch.setattr(r.f,'RAW',tmp_path)
    p=r.path(0)
    q=p.with_suffix('.csv.partial')
    q.write_bytes(b'old')
    with pytest.raises(FileExistsError):
        r.acquire(0)
    assert q.read_bytes()==b'old' and not p.exists()
    p.write_bytes(b'truncated')
    monkeypatch.setattr(r,'PINS',{0:(12,'different')})
    with pytest.raises(ValueError,match='hash'):
        r.acquire(0)
    assert p.read_bytes()==b'truncated'


def test_prefix_and_tail_disjoint_and_reject_unknown_partial(monkeypatch,tmp_path):
    assert len(r.PARTIAL[1])==len(r.PREFIX[1])==64
    assert 'id <= 1649299' in r.query(0,True)['QUERY']
    assert 'id > 1649299' in r.query(0)['QUERY']
    assert int(r.query(0,True)['MAXREC'])+int(r.query(0)['MAXREC'])-2==r.count(0)
    with pytest.raises(ValueError):
        r.query(1,True)
    monkeypatch.setattr(r.f,'RAW',tmp_path)
    p=r.partial_path()
    p.write_bytes(b'unknown')
    with pytest.raises(ValueError,match='unrecognized'):
        r.acquire(0,True)
    assert p.read_bytes()==b'unknown'
