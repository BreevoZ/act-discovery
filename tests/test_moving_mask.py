import numpy as np
from actx import moving_mask as k


def test_remove():
    rng=np.random.default_rng(12)
    y=rng.normal(size=(4,3,5,13))
    y[...,0]=.7
    y[...,1]=.4
    y[...,2]=.2
    original=y.copy()
    v=k.outside(y)
    np.testing.assert_array_equal(y,original)
    np.testing.assert_allclose(v[...,3:8]+y[...,8:],y[...,3:8])
    np.testing.assert_allclose(v[...,2],0.)
    np.testing.assert_allclose(v[...,8:],0.)
    np.testing.assert_allclose(k.s.fraction(v),.2/.7)


def test_convert():
    rng=np.random.default_rng(133)
    z=k.s.empty(12,[220]*3)
    y=rng.normal(size=(220,3,5,len(k.s.FIELDS)))
    u=rng.normal(size=(220,3))
    z['response'][0]=(u.T@y.reshape(len(u),-1)).reshape(3,*y.shape[1:])
    z['total'][0]=y.sum(axis=0)
    z['gram'][0]=u.T@u
    v=k.from_parent(k.stack([z]))
    reduced=y[...,k.CODES]
    outcome=k.filters(reduced)
    np.testing.assert_allclose(v['matrix'][0],np.einsum('ni,nhfk->hfik',u,outcome),atol=2.e-12)
    np.testing.assert_allclose(v['summed'][0],reduced.sum(axis=(0,2)).T,atol=1.e-12)
    np.testing.assert_allclose(v['power'][0],(u*u).sum(axis=0))


def test_masked_zero():
    p=np.full((7,7),1,dtype=np.uint8)
    p[:,1]=0
    patch=k.cell.Patch(np.array([[3,3]]),np.array([1900.]),.0,p,np.zeros((7,7,5)))
    h=dict(NAXIS1=43200,CRPIX2=2.)
    xy=np.array([[3.],[3.]])
    q=k.remeasure(patch,h,xy,10.)
    np.testing.assert_array_equal(q.flag,2*p)
