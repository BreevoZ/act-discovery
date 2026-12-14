import numpy as np
from actx import microwave_exterior_profile as m


def test_arbitrary_profiles_first_order_and_field_weights():
    rng=np.random.default_rng(289)
    n=150
    label=rng.integers(0,4,n)
    d=dict(orient=np.ones((n,2)),label=label,cell=np.arange(n)%7,
           cosine=rng.uniform(.4,1.,n),hit=np.zeros(n))
    b=m.p.CLASSES[label]*np.column_stack([d['cosine'],np.ones(n)])
    v=rng.normal(size=(n,4,4,4))
    v[:,:,:,2:]=-.25*v[:,:,:,1,None]*b[:,None,None,:]
    for axis in m.AXES:
        info,mean,err,_,_=m.stats(d,v,axis)
        assert info['cells']==7
        np.testing.assert_allclose(mean[:,:,4],0.)
        np.testing.assert_allclose(mean[:,:,7],0.)
        np.testing.assert_allclose(mean[:,:,2],-.25*mean[:,:,1])
    v[:,:,:,2:]+=b[:,None,None,:]*3.+rng.normal(size=(7,4,4,2))[d['cell']]
    _,val,se,_,_=m.stats(d,v,'both')
    np.testing.assert_allclose(val[:,:,4],3.)
    np.testing.assert_allclose(se[:,:,4],0.,atol=1.e-13)


def test_cell_centering_no_contribution_from_fixed_axis():
    v=np.array([[1,-1],[1,1],[1,-1],[-1,-1],[-1,-1]])
    group=np.array([0,0,0,1,1])
    z=m.center(v,group)
    np.testing.assert_allclose(z[:,0],0.)
    np.testing.assert_allclose(z[:,1],[-2/3,4/3,-2/3,0,0])
    assert np.all(z*v>=0.)
    h=np.arange(4*2*4*4).reshape(4,2,4,4)
    np.testing.assert_equal(m.beyond(h)[:,:,4],h[:,:,0]-h[:,:,2])
