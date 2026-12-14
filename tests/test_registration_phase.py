import numpy as np
from actx import registration_phase as f


def test_absolute_phase_and_orientation():
    # Singles at the center of cells, doubles exactly at the relevant boundary.
    x=np.array([.5,1.,.5])
    y=np.array([.5,.5,1.])
    a,d=f.p.c.x.coordinates(y+7560.,x+21600.)
    m=f.measure(a,d,a,d,np.arange(3),np.zeros(3,int),3)
    result,e=f.estimator(m[:,None,:])
    np.testing.assert_allclose(result[:3,4:6],[[-1.,-1.],[1.,-1.],[-1.,1.]])
    np.testing.assert_allclose(e,[2.,2.,2.,0.,2.,0.],atol=1.e-9)


def test_zero_net_does_not_become_an_estimate():
    x=np.zeros((3,1,8))
    x[:,:,0]=1.
    x[0,:,3]=1.
    x[1,:,3]=-1.
    assert np.isnan(f.estimator(x)[1][2])


def test_whole_period_and_seam():
    n=1000
    d=(np.arange(n)+.5)/n/120.
    u=(-d)%360.
    y=f.measure(u,d,np.zeros(n),np.zeros(n),np.zeros(n,int),np.zeros(n,int),1)
    z=f.normalize(y)[0]
    assert z[3]==n
    np.testing.assert_allclose(z[4:],0.,atol=1.e-10)
