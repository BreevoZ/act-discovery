import numpy as np
import pandas as pd
from actx import registration_direct as d


def test_sign_xray_minus_optical():
    g=d.p.geo
    a=np.array([0.,21.,113.])
    b=np.array([-45.,12.,-25.])
    u,v=g.destination(a,b,.1,np.array([0.,np.pi/2.,np.pi]))
    tab=pd.DataFrame(dict(ra=a,dec=b,id=[12,30,28]))
    x=dict(ra=u,dec=v,raw_a=a,raw_d=b)
    z=d.around(x,tab,'corrected')
    np.testing.assert_allclose(z['west'],[6.,0.,-6.],atol=1.e-8)
    np.testing.assert_allclose(z['north'],[0.,6.,0.],atol=1.e-8)
    np.testing.assert_equal(z['slot'],0)
    z=d.around(x,tab,'raw')
    np.testing.assert_allclose(z['west']+1j*z['north'],0.,atol=1.e-8)
