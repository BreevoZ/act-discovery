import numpy as np
import pytest
from actx import microwave_exterior_pixel as m


class Image:
    def __init__(self,func):
        self.func=func

    def __getitem__(self,idx):
        return self.func(*idx)


def constant(value):
    return Image(lambda y,x:np.full(len(y),value))


def test_wrap_cap_projection_and_radial_contrast():
    x=np.array([0,21597,43197,21600,1200])
    y=np.array([75,2700,7560,8100,10140])
    k,v,u,area,g=m.rays(x,y,8)
    assert (u[k<8]>43100).any()
    assert np.min(np.bincount(k))>=50
    assert (abs(g[1])<=.5).all()
    assert np.allclose(g[2]**2+g[3]**2,1.)
    # Directly bound all bracketing pixel distances to the four disk centers.
    for dy,dx in [(0,0),(-1,0),(0,-1),(-1,-1)]:
        idx=k//8
        lat=(y[idx]+dy-7560)*m.m.STEP
        lon=(u-x[idx]-dx)*m.m.STEP
        for dv in [0,1]:
            dist=m.a.distance(lat,(v+dv-7560)*m.m.STEP,lon)[0]
            assert (dist>4.*np.sin(1.5*m.m.ARCMIN)**2).all()
    h=m.equations(k,area,g,40)
    truth=np.random.default_rng(301).normal(size=(40,4))
    z=(np.array(g).T*truth[k]).sum(axis=1)
    b=np.column_stack([np.bincount(k,area*col*z) for col in g])
    np.testing.assert_allclose(np.linalg.solve(h,b[:,:,None])[:,:,0],truth,atol=1.e-12)
    with pytest.raises(ValueError):
        m.rays(x+1,y,8)


def test_failed_ring_uses_neither_masked_nor_unmasked_pixels_in_it():
    x,y=np.array([0]),np.array([7560])
    k,v,u,area,g=m.rays(x,y,4)
    edge=np.flatnonzero(k==0)[0]
    a,b=v[edge]+1,u[edge]
    s=Image(lambda r,c:128+((r==a)&(c==b)))
    def allowed(r,c):
        assert not np.isin(r*m.m.NX+c,(v*m.m.NX+u)[k==0]).any()
        return np.ones(len(r))
    z,valid,inside,n=m.ring_batch(x,y,[constant(1.),s,constant(128)],[Image(allowed)]*4,4)
    assert inside.all() and not valid[0,0] and valid[0,-1]
    assert not z[0,0].any()
    np.testing.assert_allclose(z[0,-1,:,0],m.m.SCALES)
    np.testing.assert_allclose(z[0,-1,:,1:],0.,atol=1.e-8)
    z,_,inside,_=m.ring_batch(x,y,[constant(1.),constant(128),s],[constant(2.)]*4,4)
    assert not inside[0,0]
    np.testing.assert_equal(n[0],np.bincount(k))
