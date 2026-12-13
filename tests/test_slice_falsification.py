import numpy as np
import pytest
from actx import slice_falsification as m


@pytest.mark.parametrize('mode',m.CASES)
def test_synthetic_recovery_and_covariance(mode):
    results=[m.region(i,mode,420) for i in range(7)]
    y,g,p,stats=map(np.stack,zip(*results))
    np.testing.assert_allclose(y[:,1,:,0],y[:,1,:,2],atol=1.e-8)
    np.testing.assert_allclose(y[:,:,:3,4]/p[:,:,:3],np.broadcast_to(m.SHAPE,y[:,:,:3,4].shape),atol=1.e-10)
    z=list(m.calibration(1,g[:,0],p[:,0],draws=700))
    assert max(row['rate'] for row in z)<.16
    assert list(m.optical(stats))[-1]['n']==7*420


def test_visible_band_and_tilt():
    rng=np.random.default_rng(426)
    sign=np.tile([1.,-1.],256)
    x=m.draw(rng,12,'band',sign)
    assert np.all(abs(x[sign>0,:,0]-.5)>=.2)
    assert (abs(x[sign<0,:,0]-.5)<.2).any()
    with pytest.raises(ValueError):
        m.draw(rng,12,'other',sign)
