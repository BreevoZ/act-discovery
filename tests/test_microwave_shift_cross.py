import numpy as np
from actx import microwave_shift_cross as c


def test_joint_resampling(monkeypatch):
    rng=np.random.default_rng(73932)
    w=rng.uniform(.5,2.,size=(15,2,2))
    y=rng.normal(size=(15,2,2,21,4))
    w[:,1]=w[:,0]
    y[:,1]=3.*y[:,0]+.2*w[:,0,:,None,None]
    monkeypatch.setattr(c.st,'NBOOT',55)
    v=c.joint(w,y)
    assert v.shape==(56,2,21,4)
    np.testing.assert_allclose(v[:,1],v[:,0]*3.+.2,atol=1.e-12)


def test_sparse_roots():
    item=c.summary(np.array([1.,1.1,np.nan,1.2,1.]),True)
    assert item==dict(point=1.,valid=3)
    assert not 'point' in c.summary(np.array([np.nan,1.,2.]))
