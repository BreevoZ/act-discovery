import numpy as np
from scipy.special import log_softmax
from actx import microwave_exterior_check as m


def test_training_only_shrinkage_exact_endpoints():
    q=np.zeros((120,3,4))
    q[:,2,0]=4.
    y=np.zeros(120,int)
    assert m.shrinkage(q,y)==1.
    assert m.shrinkage(q,y+1)==0.
    y[60:]=1
    np.testing.assert_allclose(m.shrinkage(q,y),np.log(3.)/4.,atol=1.e-6)
    np.testing.assert_allclose(np.exp(m.scaled(q,0.)),.25)
    np.testing.assert_allclose(m.scaled(q,1.),log_softmax(q,axis=2))


def test_difference_design_and_conditional_score_identity():
    n=150
    rng=np.random.default_rng(5323)
    d=dict(cell=rng.integers(0,7,n),label=rng.integers(0,4,n),hit=np.zeros(n),
        image=rng.normal(size=(n,4,4,2)),orient=np.ones((n,2)),cosine=rng.random(n))
    a=m.design(d,'main')[-1]
    b=m.design(d,'difference_T')[-1]
    np.testing.assert_allclose(b[:,:,3:7],a[:,:,3::4]-a[:,:,5::4])
    np.testing.assert_allclose(b[:,:,7:],a[:,:,4::4])
    z=log_softmax(rng.normal(size=(n,3,4)),axis=2)
    avg,se=m.decomposition(d['cell'],d,z)
    np.testing.assert_allclose(avg[0],m.l.gains(z,d['label'])[:,0].mean())
    np.testing.assert_allclose(avg[1],m.x.reference(d,z,19)['expected'][0])
    np.testing.assert_allclose(avg[0],avg[1]+avg[2])
