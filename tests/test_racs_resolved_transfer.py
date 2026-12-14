import numpy as np
from types import SimpleNamespace
from actx import racs_resolved_transfer as d


def test_missing_direction_gets_original_fit():
    z=SimpleNamespace(groups=np.array([0,3]))
    r=d.align(z,np.array([[1.,2.],[3.,4.],[5.,6.]]),np.array([0,2,3]))
    np.testing.assert_array_equal(r,[[1.,2.],[3.,4.],[1.,2.],[5.,6.]])


def test_opposite_predictions_exclude_directions_and_own_class():
    rng=np.random.default_rng(985)
    n=320
    x=np.c_[np.ones(n),rng.normal(size=(n,2))]
    y=rng.normal(size=(n,2))
    fold=np.arange(n)%5
    flag=np.arange(n)%2
    cols=[[0],[0,1],[0,2],[0,1,2]]
    def predict():
        return d.predict(x,y,cols,fold,flag,1.)
    p=predict()
    y[fold==2]+=3.
    b=predict()
    np.testing.assert_array_equal(p[:,fold==2],b[:,fold==2])
    y[flag==0]+=1.
    c=predict()
    np.testing.assert_array_equal(c[4,flag==0],b[4,flag==0])
    np.testing.assert_array_equal(c[3,flag==1],b[3,flag==1])
    np.testing.assert_allclose(c[4,flag==1]-b[4,flag==1],1.,atol=1.e-10)


def test_combined_error_weighted_by_counts():
    rng=np.random.default_rng(986)
    y=rng.normal(size=(57,3))
    pred=rng.normal(size=(6,57,3))
    f=np.arange(57)<37
    v=d.gains(pred,y,f).reshape(3,len(d.PAIRS),3)
    np.testing.assert_allclose(v[2],(v[0]*20.+v[1]*37.)/57.)
