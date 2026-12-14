import numpy as np
import pandas as pd
from actx import racs_mid_sample as m


def test_selection_limits_neighbors_and_flag():
    w=pd.DataFrame(dict(mid_back=[True,False,True,True,True,True,True],
           mid_sep=[10.,1.,10.01,2.,1.,5.,1.],mid_near=[91.,91.,100.,90.,100.,95.,89.],
           mid_flag=[1,0,1,1,2,0,0]))
    np.testing.assert_array_equal(m.eligible(w),[1,0,0,0,0,1,0])
    np.testing.assert_array_equal(m.eligible(w,'tight'),[0,0,0,0,0,1,0])
    np.testing.assert_array_equal(m.eligible(w,'mid_compact'),[0,0,0,0,0,1,0])
    np.testing.assert_array_equal(m.eligible(w,'near'),[1,0,0,1,0,1,1])


def test_instruments_do_not_share_selection():
    w=pd.DataFrame(dict(south=[True,False],spt=[False,True],north=[False,False],
              act_site=[.75,0.],act_site_on=[1.,0.],act_site_off=[.25,0.],
              act_match20=[.5,0.],act_match60=[.75,0.],spt_sync=[1.,-.5],
              spt_sync_on=[1.,0.],spt_sync_off=[0.,.5],spt_sync20=[1.,0.],spt_sync60=[1.,-.5]))
    np.testing.assert_array_equal(m.area_table(w,'spt').site,[-.5])
    np.testing.assert_array_equal(m.area_table(w,'south').site,[.75])
    assert 'site' not in w


def test_brightness_bins_are_independent_selections():
    w=pd.DataFrame({'F':[25.,55.,30.,80.],'resolved':[0,0,1,1]})
    for key in ['south','north','spt','mid_back']:
        w[key]=True
    for key in ['mid_flag','Am','mid_sep','act_site','act_site_on','act_site_off',
            'act_match20','act_match60','spt_sync','spt_sync_on','spt_sync_off',
            'spt_sync20','spt_sync60']:
        w[key]=0.
    w['mid_near']=100.
    rows=m.flow(w)
    assert len(rows)==36
    assert all(row['total']==(2 if row['tag']=='all' else 1) for row in rows)
