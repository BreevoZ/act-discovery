import numpy as np
import pandas as pd
import pytest
from actx import at20_inputs as a


def test_rounded_threshold_and_gaps():
    v=np.array([[.79,.89,.9],[.86,np.nan,np.nan],[np.nan]*3,[-.1,.92,1.1],[.82,.89,.86]])
    with pytest.raises(ValueError):
        a.visibility(v)
    t=a.visibility(v[:4])
    np.testing.assert_array_equal(t['compact'],[True,True,False,False])
    np.testing.assert_array_equal(t['minimum'],[False,True,False,False])
    np.testing.assert_allclose(t['fraction'],[2./3.,1.,np.nan,2./3.])
    np.testing.assert_allclose(t['vmean'],[.86,.86,np.nan,.64])
    for v in [[[np.nan,.8]],[[.799,.9]],[[.7,np.inf]]]:
        with pytest.raises(ValueError):
            a.visibility(np.asarray(v))


def test_name_box():
    ra,dec=a.named_coords(pd.Series(['AT20G J195345-413800','AT20G J000000-003000']))
    np.testing.assert_allclose(ra,[(19+53/60.+45/3600.)*15.,0.])
    np.testing.assert_allclose(dec,[-41.-38./60.,-.5])
    with pytest.raises(ValueError):
        a.named_coords(pd.Series(['J123456+123456']))


def test_headers_and_digest(tmp_path):
    class Response:
        status_code=206
        headers={'ETag':'test','Content-Length':'12','Content-Range':'bytes 8-19/20'}
        def raise_for_status(self):
            return
    a.check_headers(Response(),8,20,'test')
    for header,value in [('ETag','changed'),('Content-Length','13'),('Transfer-Encoding','chunked'),
            ('Content-Range','bytes 7-18/20'),('Content-Encoding','gzip')]:
        r=Response()
        r.headers={**r.headers,header:value}
        with pytest.raises(ValueError):
            a.check_headers(r,8,20,'test')
    p=tmp_path/'test.dat'
    p.write_bytes(b'0'*a.FILES['at20g'][0])
    with pytest.raises(ValueError,match='unverified'):
        a.validate(p,'at20g')
    with pytest.raises(ValueError):
        a.path('../another_thing')
