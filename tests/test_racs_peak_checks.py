import numpy as np
import pandas as pd
from actx import racs_peak_checks as m


def test_control_features_are_identical():
    n=20
    rng=np.random.default_rng(10756)
    w=pd.DataFrame({k:rng.uniform(.1,1.,n) for k in ['flux','peak1','alphaT','alphaP','K','V','D',
          'metric','code','noise','p_noise','sep','radius','p_radius','p_beam1','p_beam2']})
    for case in ['epochs','width','flex']:
        t,k=m.feature_pair(w,case)
        np.testing.assert_array_equal(np.c_[k[:,:9],k[:,13:]],t)
        # Only the nested expansion can see K.
        x,y=m.feature_pair(w.assign(K=0.),case)
        np.testing.assert_array_equal(x,t)
        assert not np.array_equal(y,k)
        np.testing.assert_array_equal(y[:,9:13],np.zeros((n,4)))
