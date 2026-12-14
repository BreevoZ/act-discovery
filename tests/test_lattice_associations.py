import numpy as np
import pytest
from actx import lattice_associations as a


def test_integer_labels():
    y,x=np.indices((3,3)).reshape(2,-1)
    np.testing.assert_array_equal(a.assignment(x,y),[0,1,0,1,1,1,0,1,0])
    with pytest.raises(ValueError):
        a.assignment(x+.5,y)


def test_pooled_regression():
    rng=np.random.default_rng(10038)
    sky=rng.integers(0,33,200)
    group=rng.random(200)<.48
    group[sky==2]=False
    group[sky==28]=True
    v=rng.normal(size=(200,3))+sky[:,None]+3.*group[:,None]
    b,t=a.pool(sky,group,v)
    assert (2 not in b) and (28 not in b)
    w,s,mean,err,loo=a.estimate(t)
    # Check against fixed-effect regression with a dummy per occupied cell.
    def fit(k):
        mat=np.column_stack([group[k],sky[k,None]==np.unique(sky[k])[None,:]])
        return np.linalg.lstsq(mat,v[k],rcond=None)[0][0]
    np.testing.assert_allclose(mean[2],fit(np.full(len(sky),True)),rtol=1.e-11)
    for j,i in enumerate(b):
        np.testing.assert_allclose(loo[j,2],fit(sky!=i),rtol=1.e-11)


def test_sign_reference():
    x=np.array([[1.],[-1.],[0.],[1.]])
    y=a.st.sign(x,n=120)
    assert y[0]==1.
