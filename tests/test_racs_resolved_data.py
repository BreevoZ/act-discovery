import numpy as np
import pandas as pd
import pytest
from actx import racs_resolved_data as d


def test_reuse_only_at_both_identical_radio_ids():
    archive=dict(index=np.array([1,3,5]),first=np.arange(30,33),second=np.arange(60,63),
                 flags=np.arange(27).reshape(3,9))
    w=pd.DataFrame(dict(index=[5,1],r1=[32,30],r2=[62,60]))
    np.testing.assert_array_equal(d.lookup(w,archive),archive['flags'][[2,0]])
    w.loc[0,'r2']=61
    with pytest.raises(AssertionError):
        d.lookup(w,archive)


def test_changed_resolution_is_one_flag_only():
    t=np.zeros(5)
    v=dict(ra=t,p_simple=t==0.,back=t==0.,sep=t,flux=t+20.,p_flux=t+20.,
           near=t+100.,p_near=t+100.,n=t+1,wide=t+1.,p_flag=np.array([0,1,0,1,1]))
    old=d.u.b.cuts(v,'S')
    new=d.u.b.cuts(v,'S','resolved')
    for key in old:
        if key!='second_flag':
            np.testing.assert_array_equal(new[key],old[key])
        else:
            np.testing.assert_array_equal(new[key],~old[key])


def test_act_mask_width_cannot_replace_radio_size_ratio():
    w=pd.DataFrame(dict(wide=[1.01,1.08]))
    d.add_labels(w,dict(wide=[0.,1.],wide_on=[0.,1.],site=[0.,0.]))
    np.testing.assert_array_equal(w.wide,[1.01,1.08])
    np.testing.assert_array_equal(w.mask_wide,[0.,1.])
    with pytest.raises(ValueError):
        d.add_labels(w,dict(site=[1.,1.]))
