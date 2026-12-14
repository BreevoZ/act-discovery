import numpy as np
from types import SimpleNamespace
from actx import radio_act_relabel as h


def test_two_way_migration_respects_common_strata():
    v=SimpleNamespace(strata=np.array([1,1,3,3,4,4]))
    alpha=np.array([-.49,-.55,-.51,-.49,-.8,-.85])
    odd=np.array([.6,0.,-.6,.6,.1,.1])
    score,flat,counts=h.membership(v,alpha,odd,'south')
    np.testing.assert_array_equal(flat,[False,False,True,False,False,False])
    assert counts['lost']==2 and counts['added']==1
    assert counts['shared']==1 and counts['supported']==2
    assert counts['rms_change']>0.


def test_no_correction_keeps_endpoint_convention():
    v=SimpleNamespace(strata=np.array([0,0]))
    alpha=np.array([-.5,-.51])
    a,f,t=h.membership(v,alpha,np.ones(2),'raw')
    np.testing.assert_equal(f,[True,False])
    assert t['lost']==t['added']==t['rms_change']==0.
