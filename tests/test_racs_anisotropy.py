import numpy as np
import pandas as pd
from actx import racs_anisotropy as a


def test_margin_boundaries_and_scaling():
    w=pd.DataFrame(dict(F=[32.,32.,32.,32.],Am=-.4,D=[-.01,.01,0.,0.],
          p_noise=.2,p_beam1=15.,p_beam2=12.,p_radius=1.,amp2=[.04,.06,.10,.20],
          code=1,dec=[-39.,-39.,-39.,-41.],ra=125.,wide=1.03,n_compact=0.,sep=.4,
          p_wide=1.12,mid_wide=1.02,amp1=.02,
          margin=[.024999,.025,.027,.027]))
    code,x=a.design(w,'main')
    np.testing.assert_array_equal(x[:,0],[2.,3.,5.,10.])
    assert x.shape[1]==10
    assert code[0]!=code[1]==code[2]!=code[3]
    np.testing.assert_array_equal(a.design(w,'additive')[0][:3],[0,0,0])
    np.testing.assert_array_equal(a.design(w,'clip')[1][:,0],[2.,3.,5.,6.])


def test_on_minus_eligible_offset():
    w=pd.DataFrame(dict(north=[True,False,False],south=[False,True,False],
                         act_site_on=[1.,0.,0.],act_site_off=[.5,.25,0.]))
    ok,y=a.footprint(w,'act')
    np.testing.assert_array_equal(ok,[True,True,False])
    np.testing.assert_allclose(y[ok],[[50.,100.,50.],[-25.,0.,25.]])
