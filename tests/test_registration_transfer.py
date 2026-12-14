import numpy as np
import pandas as pd
from actx import registration_transfer as f


def test_fixed_declination_rule():
    t=pd.DataFrame(dict(ra=[359.999,15.,140.,180.,1.],dec=[-61.,-60.,-50.0001,19.9,20.]))
    n=len(t)
    step=np.tile([15.,0.],(8,1))
    z=dict(center=np.arange(n),slot=np.zeros(n,int),ra=(t.ra.values-15./3600.)%360.,
           dec=t.dec.values)
    y,b,ok=f.apply(t,z,(np.array([15.,15.]),step))
    np.testing.assert_equal(ok,[False,True,True,True,False])
    np.testing.assert_equal(b,[-1,0,0,7,8])
    np.testing.assert_allclose(y[:,2,0],1.)
    np.testing.assert_allclose(y[:,0,0],np.exp(-.5*(15./14.)**2))
    np.testing.assert_allclose(y[:,2,:],y[:,4,:])
    np.testing.assert_allclose(y[:,3,:],y[:,1,:])
