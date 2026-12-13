import numpy as np
import pandas as pd
import pytest
from actx import cylinder_controls as m


def test_allocations_with_interactions():
    # Two-way and three-way losses are shared equally among their members.
    v=np.empty((8,2))
    for i,case in enumerate(m.BUNDLES):
        a,b,c=[int(key in case) for key in m.SETS]
        v[i]=np.array([1.,-1.])*(7.-a-2*b-4*c-6*a*c-3*a*b*c)
    np.testing.assert_allclose(m.shapley(v),[[5.,-5.],[3.,-3.],[8.,-8.]])
    with pytest.raises(ValueError):
        m.shapley(v[:-1])


def test_partition_equal_per_system():
    i=np.array([0,1,1,2,1])
    j=np.array([45,45,8,8,14])
    y=m.source_units(5,i,j)
    np.testing.assert_allclose(y,[.5,2.,.5,0.,0.])
    np.testing.assert_equal(m.source_units(3,i[:0],j[:0]),np.zeros(3))


def fake():
    rng=np.random.default_rng(716)
    n=703
    a=pd.DataFrame(dict(chi=rng.uniform(1100.,1650.,n),ra=rng.normal(size=n),dec=rng.normal(size=n),
              kind=rng.integers(0,3,n)))
    t=rng.uniform(size=(n,9))
    t[:,0]=rng.integers(3,17,n)
    t[:,6]=rng.integers(0,4,n)
    x=rng.normal(size=(n,3))
    return a,t,x


@pytest.mark.parametrize('case,model',[('main','main'),('CSW','core')])
def test_endpoint_equivalence(case,model):
    tab,t,x=fake()
    net,p,_=m.projection(tab,t,x,case)
    w,p0=m.cx.exposure(tab,t,x,model)
    np.testing.assert_allclose(w,net,atol=1.e-9)
    np.testing.assert_allclose(p,p0)


def test_exact_count_interaction_and_injection():
    tab,t,x=fake()
    net,p,rank=m.projection(tab,t,x,'joint')
    key=(4*t[:,0]+t[:,6]).astype(int)
    z=np.column_stack([np.eye(key.max()+1)[key],m.d.design(tab,t,'core')])
    np.testing.assert_allclose(net.T@z,0.,atol=1.e-9)
    assert rank==np.linalg.matrix_rank(z)
    y=x@np.array([1.,2.,-3.])+np.cos(key)
    np.testing.assert_allclose(net[:,:3].T@y/p[:3],[1.,2.,-3.])
    h=2.1*(x@m.cx.VECTOR)+np.sin(key)
    np.testing.assert_allclose(net[:,3]@h/p[3],2.1)
    with pytest.raises(ValueError):
        m.projection(tab,t,x,'invalid')
