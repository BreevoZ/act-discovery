import numpy as np
import pandas as pd
from actx import registration_overlap as o


def test_exact_site_or_exact_simple():
    t=pd.DataFrame(dict(nearest=[0.,0.,29.,290.],exact=[1,1,0,0],
                   simple=[1,1,1,0],s_group=['single','vertical','single','single']))
    d=o.samples(t)
    np.testing.assert_equal(d['same_site'],[True,True,False,False])
    np.testing.assert_equal(d['same_simple'],[True,False,False,False])
    np.testing.assert_equal(d['close'],[True,True,True,False])
    np.testing.assert_equal(o.dx(np.array([43199.,1.]),np.array([.5,43199.5])),[-1.5,1.5])
