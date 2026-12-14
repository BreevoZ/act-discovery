import numpy as np
from actx import astrometry_pairs as p


def test_midpoint_and_seam():
    c=p.c
    z=dict(component=np.array([0,1,1,2,2,3,3]),private=np.ones(7,int),
      count=np.array([1,2,2,2]),x=np.array([10,43199,0,8,8,2,3]),
      y=np.array([1,9,9,12,11,3,4]),bounds=np.zeros((4,5),int),
      forced=np.array([1,2,2,2]),degree=np.array([1,2,2,2]),kind=np.zeros(4,int))
    z['bounds'][1,4]=1
    y,x,label=c.classify(z)
    np.testing.assert_array_equal(label,['single','horizontal','vertical','diagonal'])
    np.testing.assert_equal(y,[1.,9.,11.5,3.5])
    np.testing.assert_equal(x,[10.,43199.5,8.,2.5])
    z['kind'][1]=1
    assert c.classify(z)[-1][1]=='uncertain'


def test_offsets_control_apertures():
    ra=np.array([359.999,2.0,180.001])
    dec=np.array([-61.,-31.,2.])
    u,v=p.positions(ra,dec)
    i,s,k,w=p.pair(ra,dec,u.ravel(),v.ravel(),limit=.1)
    np.testing.assert_array_equal(k,np.arange(u.size))
    np.testing.assert_array_equal(i,np.repeat(np.arange(3),9))
    np.testing.assert_array_equal(s,np.tile(np.arange(9),3))
    np.testing.assert_allclose(w,0.,atol=1.e-8)
    u,v=p.geo.destination(ra,dec,.4,np.array([0.,np.pi/2,-np.pi/2]))
    i,s,k,w=p.pair(ra,dec,u,v,limit=30.)
    np.testing.assert_allclose(w,[24.,24j,-24j],atol=1.e-8)
    assert np.all(s==0) and np.array_equal(k,i)
