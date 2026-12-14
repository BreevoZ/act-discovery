"""Evaluate sky splits without using derived map data."""
import numpy as np
import pytest
from actx import radio_cost as c


def data():
    gen=np.random.default_rng(17625)
    cells=np.r_[14000:14060,15000:15060]
    k=c.K
    g=len(cells)
    z=gen.normal(size=(g,33,3*k))
    z[:,:,k:2*k]+=z[:,:,:k]
    q=np.concatenate([np.ones((g,33,1)),z],axis=2)
    raw=c.a.tr(q)@q
    n=gen.integers(15,170,size=(g,len(c.GROUPS)))
    x=gen.normal(size=(g,len(c.GROUPS),3*k))+gen.normal(size=(len(c.GROUPS),3*k))
    s=c.Inputs(cells,raw.copy(),n[:,:2].copy(),x[:,:2].copy(),raw,n,x)
    return s,z


@pytest.mark.parametrize('direction',[False,True])
def test_disjoint_declination_and_control_loss(direction):
    s,z=data()
    f=c.north_south(s.cells,direction)
    h=f.test[0].astype(bool)
    assert (h==(s.cells//1000>14)).all() if direction else (h==(s.cells//1000<=14)).all()
    keep=np.ones(len(s.cells))
    bias,rms,v=c.evaluate(s,f,keep,True)
    train=z[~h].reshape(-1,3*c.K)
    test=z[h].reshape(-1,3*c.K)
    base=np.linalg.lstsq(train[:,c.z.IN],train[:,c.z.T],rcond=None)[0]
    np.testing.assert_allclose(v.w[0,0].T,base,atol=1.e-12)
    for j,w in enumerate(v.w[0]):
        e=test[:,c.z.T]-test[:,c.z.IN]@w.T
        np.testing.assert_allclose(np.mean(e**2,axis=0),rms[j]**2)
        total=s.x[h].sum(axis=0)/s.n[h].sum(axis=0)[:,None]
        np.testing.assert_allclose(total[:,c.D:]-total[:,:c.D]@w.T,bias[j])
    # The training side has no contribution from the test side.
    s.train[h]*=2.1
    s.stack[h]*=3.4
    s.x[:,2:]*=100.
    new,loss,refit=c.evaluate(s,f,keep,True)
    np.testing.assert_array_equal(v.w,refit.w)
    np.testing.assert_array_equal(rms,loss)
    np.testing.assert_allclose(bias[:,2:]*100.,new[:,2:])


def test_folds_and_coordinates():
    s,z=data()
    f=c.z.Folds(s.cells)
    keep=(s.cells%11!=0).astype(float)
    y,loss,v=c.evaluate(s,f,keep,True)
    anchor=v.anchors
    true=anchor[...,c.D:]
    full=anchor[...,:c.D]@c.a.tr(v.w[:,c.FULL])
    np.testing.assert_allclose(full,true,atol=1.e-12)
    np.testing.assert_allclose(.5*(y[0]+y[c.FULL]),y[2],atol=1.e-12)
    assert (v.cost[:,c.FULL]<=v.cost[:,4]+1.e-12).all()
    assert (v.cost[:,c.FULL]<=v.cost[:,5]+1.e-12).all()
    assert (v.cost[:,c.FULL]>=v.cost[:,1]-1.e-12).all()


@pytest.mark.parametrize('a,b,x,y',[(-4.,-1.,1.,4.),(-2.,3.,0.,3.),(1.,7.,1.,7.)])
def test_absolute_bounds(a,b,x,y):
    assert c.absbounds(a,b)==(x,y)
