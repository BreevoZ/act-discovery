import numpy as np
import pandas as pd
from actx.geometry import destination
from actx.surroundings import bin_weights,moments,pairs


def test_matching_keeps_empty_hosts_and_wrap():
    a=pd.DataFrame(dict(RA_XFIT=[.001,44],DEC_XFIT=[-10,10],theta=[3.,3.],BEST_Z=[.2,.1]))
    ra,dec=destination(.001,-10,np.array([9.,10.,20.,4.]),np.array([0,np.pi/2,0,0]))
    w=pd.DataFrame(dict(ra=ra,dec=dec,z=[.2,.26,.2,.2],spec=1))
    p=pairs(a,w)
    assert len(p)==2
    np.testing.assert_allclose(p.dz,[0,.05])
    d=moments(p,2,bin_weights(p.dz.values)[-1])
    np.testing.assert_allclose(d,[[.5,1-.5j,1.5],[0,0,0]],atol=1.e-12)


def test_sideband_integrates_to_zero_and_edges():
    dz=(np.arange(2000)-999.5)/10000
    for width in [.01,.02,.03]:
        assert abs(bin_weights(dz,width)[-1].sum())<1.e-10
    diff=bin_weights(np.array([.02,.04,-.04,.08,-.08]))[-1]
    np.testing.assert_allclose(diff,[0,-.5,-.5,0,0])
