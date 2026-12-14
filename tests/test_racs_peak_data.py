import numpy as np
import pandas as pd
import pytest
from actx import racs_peak_data as p


def test_identical_spectra_and_color_change():
    low=np.array([28.,65.])
    high=low*(1367.5/887.5)**(-.7)
    peak1=low/1.1
    peak2=high/[1.1,1.]
    t,b,k,v=p.measurements(low,high,peak1,peak2)
    np.testing.assert_allclose(t,-.7)
    np.testing.assert_allclose(b,[-.7,-.7+np.log(1.1)/p.L])
    np.testing.assert_allclose(k,[0.,np.log(1.1)],atol=1.e-14)
    np.testing.assert_allclose(v,np.log(1.1)*np.array([1.,.5]))
    with pytest.raises(ValueError):
        p.measurements(low,high,peak1,-peak2)


def test_fixed_design_and_clipping():
    w=pd.DataFrame(dict(flux=[50.,60.],peak1=[50.,59.],alphaT=[-.5,.1],
                    alphaP=[-.5,0.],K=[-.3,.02],V=[.1,.2]))
    t,k,x,u,b,l=p.designs(w)
    np.testing.assert_allclose(t[:,6],[0.,.6],atol=1.e-14)
    np.testing.assert_allclose(k[:,9],[-3.,.4])
    np.testing.assert_allclose(k[:,:9],t)
    np.testing.assert_allclose(b[:,9:13],u[:,9:])
    np.testing.assert_allclose(b[:,13:],k[:,9:])
    assert [a.shape[1] for a in [t,k,x,u,b,l]]==[9,13,9,13,17,10]
