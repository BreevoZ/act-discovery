import numpy as np
import pandas as pd
from actx import racs_resolved as q


def test_indicator_contrast_and_mixed_support():
    f=np.array([0.,0.,1.,0.,1.,1.,1.,1.,0.])
    k=np.array([0,0,0,1,1,1,2,2,3])
    z=np.c_[f]
    y=(3.*k-.2*f)[:,None]
    np.testing.assert_array_equal(q.mixed(f,k),np.arange(9)<6)
    w,v=q.explicit(z,k,y)
    np.testing.assert_allclose(w[6:],0.,atol=1.e-10)
    np.testing.assert_allclose(v,[-.2],atol=1.e-10)


def test_nested_design_dimensions_and_flag_weights():
    rng=np.random.default_rng(981)
    n=500
    x=rng.normal(size=(n,5))
    x[:,0]=rng.integers(0,2,n)
    k=rng.integers(0,7,n)
    r=rng.integers(0,9,n)
    y=np.c_[k-.3*x[:,0]+x[:,3],k-x[:,0]+x[:,1]]
    weight,coef=q.explicit(x,k,y)
    np.testing.assert_allclose(coef,[-.3,-1.],atol=1.e-10)
    for flag in [0,1]:
        np.testing.assert_allclose(weight[x[:,0]==flag].sum(),2*flag-1,atol=1.e-10)
    h=q.m.moments(x,y,k,r)
    np.testing.assert_allclose(h.solve(list(range(5)))[:,0],np.tile(coef,(10,1)),atol=1.e-10)


def test_reference_offsets_are_not_mixed():
    w=pd.DataFrame(dict(resolved=[0,1]))
    f=np.full((2,9),255,dtype='u1')
    f[0,5:8]=1
    f[1,1:4]=1
    z=dict(flags=f)
    ok,ref,cols=q.locations(w,z,'ref24')
    np.testing.assert_equal(ok,[False,True])
    np.testing.assert_equal(cols,[0,5,6,7,8])
    np.testing.assert_equal(q.locations(w,z,'main')[0],[True,False])
