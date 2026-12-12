import numpy as np
from actx.index_test import minimum,conjunction


def test_rank_identity():
    rng=np.random.default_rng(142)
    for j in range(9):
        B=rng.normal(size=(2,2))
        value=minimum(B,np.eye(4))
        np.testing.assert_allclose(value['q'],np.linalg.svd(B,compute_uv=False)[1]**2,rtol=1.e-10,atol=1.e-12)


def test_arbitrary_units():
    rng=np.random.default_rng(2256)
    scales=np.array([1.e6,1.e6,.002,.002])
    for j in range(4):
        H=rng.normal(size=(4,7))
        C=H@H.T
        B=rng.normal(size=4)
        first=minimum(B.reshape(2,2),C)
        second=minimum((B*scales).reshape(2,2),C*scales[:,None]*scales[None,:])
        np.testing.assert_allclose(first['q'],second['q'],rtol=1.e-9)


def test_joint_weak():
    for B in [np.zeros((2,2)),np.array([[0.,.001],[0.,1.]]),np.array([[1.,2.],[-.002,-.004]])]:
        assert minimum(B,np.eye(4))['q']<1.e-15
    assert conjunction(np.ones(2)*5,np.ones(2),100)==1.
    assert conjunction(np.array([-5.,5.]),np.ones(2),100)<.001
