import numpy as np
import pandas as pd
import pytest
from actx import radio_external as e


def test_phase_at_assumed_centers():
    yy,xx=np.indices((3,3)).reshape(2,-1)
    u,v=e.native.coordinates(yy+7560.5,xx+21600.5)
    score=e.a.values(e.a.harmonic(u,v),1.,1.)
    np.testing.assert_allclose(score[:,1],np.array([.5,-1.,.5])[xx],atol=1.e-9)
    np.testing.assert_allclose(score[:,4],np.array([1.,0.,-1.])[yy],atol=1.e-9)
    np.testing.assert_allclose(score.mean(axis=0),0.,atol=1.e-9)


def test_control_rephase():
    t=pd.DataFrame(dict(ra=[0.,270.,179.99],dec=[-54.,15.,-32.]))
    w,d=e.p.positions(*e.s.r.locations(t,'both'))
    x,y=e.p.geo.destination(w,d,22./60.,1.4)
    z=dict(center=np.repeat(np.arange(3),9),slot=np.tile(np.arange(9),3),source=np.arange(27),
            ra=x.ravel(),dec=y.ravel())
    q=e.s.project(t,z)
    pos=e.ec.transport(t,z,q)
    scores=e.ec.combine(t,q,pos)
    np.testing.assert_allclose(scores[:,:2],1.)
    np.testing.assert_allclose(scores[:,2:-2],0.,atol=1.e-8)


def test_direct_grid():
    im=np.full((40,60),128,np.uint8)
    f=np.ones_like(im,float)
    other=im.copy()
    im[20,0]=129
    im[23,57]=129
    f[24,6]=.9
    x=np.array([59.7,3.1,0.,11.,21.])
    y=np.array([20.,21.,20.,9.,0.])
    ok,h=e.raster([f,im,other],x,y,step=3)
    np.testing.assert_array_equal(ok,[1,0,1,1,0])
    # Compass order starts at north, then moves westward. (-1, +1) is last.
    np.testing.assert_array_equal(h[0],[1,0,0,0,0,0,0,0,1])
    _,m=e.raster([f,im,other],x,y,step=3,rounding='floor')
    assert not m[0,0]
    with pytest.raises(ValueError):
        e.raster([f,im,other],x,y,step=4)


def test_product():
    rng=np.random.default_rng(802712)
    c=rng.normal(size=(5,2))+1j*rng.normal(size=(5,2))
    d=rng.normal(size=(3,2))+1j*rng.normal(size=(3,2))
    x=np.repeat(c,3,axis=0)
    y=np.tile(d,(5,1))
    q=np.column_stack([x*y,x,y])
    d=np.column_stack([np.ones(len(q)),np.zeros((len(q),7)),q.real,q.imag])
    fit=e.ec.independent(d.sum(axis=0)[None,None,:])
    np.testing.assert_allclose(fit[0,-1],0.,atol=1.e-12)
