import numpy as np
import pandas as pd
from actx import racs_at20 as a


def test_within_stratum_estimand_and_bounds():
    code=np.array([0,0,0,1,1,1,1,2])
    z=np.array([0,0,1,0,1,1,1,0])
    index=np.where(code==0,-.6,0.)
    y=np.array([1,0,0,0,1,0,1,1])[:,None]
    vals=a.compute(code,z,index,y).ravel()
    expected=np.array([np.average([-.5,2/3.],weights=[2/3.,3/4.]),-.5,2/3.,2/3.+.5])
    np.testing.assert_allclose(vals,expected*100.)
    np.testing.assert_allclose(a.compute(code,1-z,index,y).ravel(),-vals)


def test_account_for_microwave_detections():
    hit=np.array([True,True,True,False])
    seen=np.array([True,True,False,False])
    compact=np.array([True,False,False,False])
    h=pd.DataFrame(a.m.events(hit,seen,compact,np.array([0,1,0,1])))
    h=h.assign(f50=hit,f100=compact,minimum=compact,site_on=[1.,0.,1.,1.],site_off=[.5,.25,0.,.5])
    b=a.microwave(h)
    np.testing.assert_array_equal(b.central_absent,[0.,0.,0.,1.])
    np.testing.assert_array_equal(b.excess_diffuse,[0.,-.25,0.,0.])
    np.testing.assert_allclose(b.central_at20+b.miss_at20,hit)
