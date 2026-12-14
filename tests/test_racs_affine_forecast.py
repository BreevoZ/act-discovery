import pandas as pd
import numpy as np
from actx import racs_affine_forecast as a


def test_peak_basis_and_shifts():
    w=pd.DataFrame(dict(t1=[50.,76.,62.],p1=[47.,75.,58.],mid_flux=[36.,67.,52.],
                  mid_peak=[33.,66.,49.]))
    x=a.designs(w,True)
    beta=np.array([-2.511,1.200,3.167])
    np.testing.assert_allclose(x['PP']@beta,a.z.probability(w)[0])
    np.testing.assert_allclose((x['high']-x['PP'])@beta,-.5*a.z.BETA*np.log(w.t1/w.p1))
    m=a.designs(w)
    v=a.designs(w.assign(t1=1.1*w.t1))
    for key in ['PP','PT','second']:
        np.testing.assert_array_equal(m[key],v[key])
    assert not np.array_equal(m['width'],v['width'])
