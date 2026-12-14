import numpy as np
import pandas as pd
from actx import racs_peak_legacy as u


def test_older_baseline_contains_no_new_measurement():
    v=pd.DataFrame(dict(s_flux=[50.,35.],B=[-.65,-.85],flux=[52.,33.],mid_flux=[44.,26.],
                        wide=[1.,.99],mid_wide=[1.05,.97],K=[-.05,.02]))
    z=u.designs(v)
    w=u.designs(v.assign(wide=1.15,mid_wide=1.,K=.13,flux=54.,mid_flux=53.))
    np.testing.assert_array_equal(w['old'],z['old'])
    for k in u.BASIS:
        np.testing.assert_allclose(z[k],z[k+'_k'][:,:-4])
        if k!='old':
            assert not np.array_equal(z[k],w[k])
    np.testing.assert_allclose(z['old_k'][:,-4],[-1.,.4])
    np.testing.assert_array_equal(z['joint'][:,9:],z['old'][:,1:])


def test_incremental_contrasts():
    keys=[h for k in u.BASIS for h in [k,k+'_k']]
    loss=np.array([20.,21.,15.,12.,14.,13.,12.,11.,11.,11.])
    vals=u.b.weights(keys,u.TERMS)@loss
    v=dict(zip(u.TERMS,vals,strict=True))
    assert v['old']==-1 and v['total_vs_old']==4 and v['total_vs_joint']==2
    assert v['peak_vs_old']==2 and v['total_vs_peak']==2 and v['plus_old']==3
