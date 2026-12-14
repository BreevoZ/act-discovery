import numpy as np
from actx import bearing_checks as c
from test_bearing_model import fake


def test_nonlinear_eligibility():
    data,sep=fake()
    result=c.b.baseline(data)
    reduced=c.summary(data,sep)
    u,v=c.verify(data,reduced,result)
    assert u<1.e-11
    assert v<1.e-9
    q=c.fits(np.eye(len(sep)),reduced)
    assert q.shape==(len(sep),8,3)
    np.testing.assert_allclose(q[...,0]-q[...,1],q[...,2],atol=1.e-13)
