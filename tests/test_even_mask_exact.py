import numpy as np
import pytest
from actx import even_mask_exact as m


@pytest.mark.parametrize('scale',[1.e-6,1.e-3,.2])
def test_nearly_collapsed(scale):
    rng=np.random.default_rng(3456)
    n=48
    i,j=np.arange(n-1),np.arange(1,n)
    e=m.b.graph.subset((i,j,rng.uniform(5.,7.,n-1),np.full(n-1,320.)),n,4.5,8.,250.)
    q=rng.normal(size=n)
    x,y=rng.normal(size=(2,n))
    v=np.column_stack([np.ones(n),x,y])
    z=np.column_stack([np.ones(n),x,x+y*scale])
    order=m.b.Order(abs(q),np.zeros(n))
    f,r,res,err,rank=m.dense(e,z,q,order,256.)
    expected=m.b.optimize(m.b.Metric(e,v),q,order,256.)
    assert rank==2 and res<1.e-9 and err<1.e-9
    np.testing.assert_allclose(f,expected.f,atol=1.e-8)
    np.testing.assert_allclose(r,expected.r,atol=1.e-8)
    np.testing.assert_allclose(v.T@r,0.,atol=1.e-8)
    a=m.dense(e,np.eye(n),q,order,256.)
    assert a[-1]==n-1 and not a[0].any()
