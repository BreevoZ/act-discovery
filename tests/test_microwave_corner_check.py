import numpy as np
import pandas as pd
from actx import microwave_corner_check as q


def test_mask_specific_identifiers():
    d=pd.DataFrame(dict(component=[2,4,2,4],mask=['S','I','I','S'],group=['single']*4,
                        x=[0,1,2,3],y=[4,5,6,7]))
    np.testing.assert_array_equal(q.indices(d.iloc[[3,0]],d),[1,-1,-1,0])


def test_axis_difference_uses_shared_delete_group():
    rng=np.random.default_rng(299)
    k=rng.integers(0,15,size=300)
    v=rng.normal(size=(300,2))
    n,x,e,_=q.stats(k,q.features(v))
    delta=v[:,0]-v[:,1]
    np.testing.assert_allclose(x[-1],delta.mean())
    loo=np.array([delta[k!=b].mean() for b in np.unique(k)])
    np.testing.assert_allclose(e[-1],loo.std()*np.sqrt(n-1.))


def test_symmetric_distribution_features():
    a=np.array([[-70.,-10.],[5.,80.],[-2.,-30.]])
    z=q.distribution(a)
    np.testing.assert_equal(z[:,1],np.array([[-1.,0.],[0.,1.],[0.,0.]]))
    np.testing.assert_equal(z[:,2],np.array([[-30.,-10.],[5.,30.],[-2.,-30.]]))
    np.testing.assert_equal(q.distribution(-a),-z)
