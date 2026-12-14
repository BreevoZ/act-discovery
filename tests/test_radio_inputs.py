from types import SimpleNamespace
import pytest
from actx import radio_inputs as r


def test_response_version_range():
    z=SimpleNamespace(headers={'Content-Length':'140','ETag':'known'},status_code=200,raise_for_status=lambda:None)
    r.check_headers(z,0,140,'known')
    with pytest.raises(ValueError):
        r.check_headers(z,0,140,'other')
    with pytest.raises(ValueError):
        r.check_headers(z,1,140,'known')
    z.status_code=206
    z.headers.update({'Content-Length':'100','Content-Range':'bytes 40-139/140'})
    r.check_headers(z,40,140,'known')
    z.headers['Content-Encoding']='gzip'
    with pytest.raises(ValueError):
        r.check_headers(z,40,140,'known')


def test_fixed_files():
    with pytest.raises(ValueError):
        r.path('../../bad')
    assert set(r.FILES)=={'nvss','sumss'}
    assert sum(v[0] for v in r.FILES.values())==106947441
