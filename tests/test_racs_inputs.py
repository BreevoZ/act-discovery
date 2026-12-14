from io import BytesIO
import numpy as np
import pandas as pd
import pytest
from actx import racs_inputs as c


def test_projection_limits_and_parts():
    assert c.PARTS==list(range(6))
    assert sum(map(c.count,c.PARTS))==244887
    assert sum(map(c.cap,c.PARTS))<47_000_000
    np.testing.assert_array_equal(np.vstack([c.expected(i) for i in c.PARTS]),c.STRIPES)
    for j in c.PARTS:
        q=c.query(j)
        assert int(q['MAXREC'])>c.count(j)
        assert q['QUERY'].endswith('total_flux_gaussian >= 8 ORDER BY id')
        assert 'http' not in q['QUERY']


def test_input_structure():
    v=pd.DataFrame([[1,'a',1,25.,-40.,8.,8.,29.,28.,0.,.5,'S',1.],
                    [7,'b',1,26.,-39.9,18.,16.,35.,28.,0.,.6,'S',2.]],
                   columns=c.COLUMNS.split(','))
    ref=np.array([[-40,2,1,7]])
    c.check(v,-40.,-35.,ref)
    for z in [v.iloc[:1],v[::-1],v.assign(dec=-35.),v.assign(id=[1,6]),
              v.assign(n_gaus=np.nan),v.assign(total_flux_gaussian=7.9)]:
        with pytest.raises(ValueError):
            c.check(z,-40.,-35.,ref)


class Response:
    def __init__(self):
        self.status_code=200
        self.raw=self
        self.io=BytesIO(b'Sample data')
        self.headers={'Content-Type':'text/csv;charset=UTF-8'}

    def read(self,n,decode_content):
        assert not decode_content
        return self.io.read(n)

    def raise_for_status(self):
        pass


def test_limited_stream_no_overwrite_or_decoding(tmp_path):
    dest=tmp_path/'raw'
    assert c.stream(Response(),dest,80)==11
    assert dest.read_bytes()==b'Sample data'
    with pytest.raises(FileExistsError):
        c.stream(Response(),dest,80)
    with pytest.raises(ValueError):
        c.stream(Response(),tmp_path/'partial',4)
    assert (tmp_path/'partial').read_bytes()==b'Samp'
    for key,val in [('Content-Encoding','gzip'),('Content-Type','text/html'),('Content-Length','200')]:
        r=Response()
        r.headers[key]=val
        with pytest.raises(ValueError):
            c.stream(r,tmp_path/'new',100)
        assert not (tmp_path/'new').exists()
