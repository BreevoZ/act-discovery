import numpy as np
from actx import astrometry_stats as m


def test_excess_control_and_multiple():
    z=dict(cts=np.array([5.,20.,7.,10.]),slot=np.array([0,0,1,0]),center=np.array([0,0,0,1]),
           west=np.array([5.,3.,0.,76.]),north=np.array([4.,4.,2.,6.]))
    q=m.moments(z,2)
    np.testing.assert_allclose(q[0],[1.,2.,.125,1.875,8.,7.75,34.,31.5,32.])
    np.testing.assert_allclose(m.moments(z,2,unique=True)[0,3],-.125)
    a=m.moments(z,2,control='annulus')
    assert a[1,3]<0. and a[1,7]/a[1,3]<40.**2
    assert m.moments(z,2,threshold=20.)[0,3]==1.


def test_standardization_and_axis_sign():
    a=np.zeros((3,2,9))
    a[:,:,0]=np.array([[10.,90.],[90.,10.],[30.,70.]])
    a[:,:,1]=a[:,:,3]=a[:,:,0]
    a[:,:,6]=a[:,:,0]*[30.,100.]
    a[:,:,7]=a[:,:,0]*[120.,110.]
    out,value=m.estimate(a)
    np.testing.assert_allclose(value,0.,atol=1.e-10)
    a[1,:,6]-=8.*a[1,:,0]
    a[2,:,7]-=10.*a[2,:,0]
    out,value=m.estimate(a)
    np.testing.assert_allclose(value[:8],[8.,10.,9.,0.,9.,9.,0.,9.])
    b=m.resample(np.repeat(a[None],8,axis=0),23)
    np.testing.assert_allclose(b,np.tile(value,(23,1)),atol=1.e-10)


def test_zero_target_stratum():
    a=np.zeros((3,2,9))
    a[:,1,0]=a[:,1,1]=a[:,1,3]=2.
    assert np.isfinite(m.estimate(a)[1]).all()
    a[1,0,0]=1.
    assert np.isnan(m.estimate(a)[1][2])
