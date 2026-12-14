import numpy as np
from actx import racs_boundary_forecast as f


def test_predictors_cannot_see_held_out_or_deleted_labels():
    rng=np.random.default_rng(289)
    n=700
    x=np.c_[np.ones(n),rng.normal(size=(n,8))]
    y=rng.integers(0,2,n).astype(float)
    fold=np.arange(n)%5
    keep=np.arange(n)%7!=0
    d=[x[:,:j] for j in [4,5,8,9]]
    p,b=f.predict(d,y,fold,keep)
    y[~keep]=np.nan
    x[~keep]=np.nan
    z,_=f.predict(d,y,fold,keep,b)
    np.testing.assert_allclose(z,p,atol=1.e-7)
    y[keep&(fold==3)]=1.
    z,_=f.predict(d,y,fold,keep)
    np.testing.assert_allclose(z[fold[keep]==3],p[fold[keep]==3],atol=1.e-7)
    assert abs(z-p).max()>.01


def test_gain_orientation_and_decomposition():
    y=np.r_[0.,1.,1.,0.]
    p=(2.*y-1.)[:,None]*np.arange(4)[None,:]
    z=f.score(p,y,np.arange(len(y))%2==0)
    assert np.all(z>0.)
    np.testing.assert_allclose(z[:,0]+z[:,2],z[:,1]+z[:,3])
    np.testing.assert_allclose(z[:,0]-z[:,1],z[:,4])
    np.testing.assert_allclose(f.losses(p,y)[:,0,0],np.log(2.))
