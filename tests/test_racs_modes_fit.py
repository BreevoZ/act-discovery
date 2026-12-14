import numpy as np
import pytest
from actx import racs_modes_fit as m


def test_angular_nulls_for_common_point_response():
    rng=np.random.default_rng(962)
    n=600
    x=rng.normal(size=(n,12))
    cells=rng.integers(0,16,n)
    region=np.arange(n)%12
    y=np.zeros((n,3,4,3))
    sig=x[:,0]-2.*x[:,6]+cells
    y[:,0]=-sig[:,None,None]
    y[:,1]=3.*x[:,3,None,None]
    y[:,2]=y[:,0]-y[:,1]
    value,names=m.metrics(y)
    fits,keys=m.fit(x,cells,value,region,'north')
    assert len(keys)==12
    for label in m.PRIMARY:
        np.testing.assert_allclose(fits[:,:,names.index(label)],0.,atol=1.e-10)
    np.testing.assert_allclose(fits[:,2,names.index('y4_mid')],-1.,atol=1.e-10)
    y[:,[0,2],0,1]-=.25*x[:,0,None]
    z,names=m.metrics(y)
    fits,_=m.fit(x,cells,z,region,'north')
    for label in ['y_cib_mid','mid_low_y']:
        np.testing.assert_allclose(fits[:,2,names.index(label)],-.25,atol=1.e-10)


def test_mismatched_slots_detected():
    with pytest.raises(ValueError):
        m.metrics(np.ones((5,4,3,3)))
    assert m.d.d.MAPS==['y4','tsznull','cib4','triple']
    assert list(m.k.BANDS)==['low','mid','high']
