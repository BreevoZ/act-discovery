import numpy as np
from actx import registration_stats as s


def test_spatial_ratio_and_influence():
    v=np.arange(27.).reshape(9,3)
    reg=np.array([0,1,0,0,4,1,0,1,4])
    b,m,x=s.counts(reg,v)
    avg,se,loo=s.summarize(m,x)
    np.testing.assert_allclose(avg,v.mean(axis=0))
    direct=np.asarray([v[reg!=i].mean(axis=0) for i in b])
    np.testing.assert_allclose(loo,direct)
    np.testing.assert_allclose(se,np.std(direct,axis=0)*np.sqrt(2.))


def test_holm_and_joint_controls():
    np.testing.assert_allclose(s.holm([.01,.4,.001]),[.02,.4,.003])
    x=np.ones((21,3))
    x[:,1]*=-1
    x[:,2]=0.
    p=s.sign(x,n=999)
    assert p[0]==p[1] and p[2]==1.
    np.testing.assert_allclose(s.bootstrap(np.ones(21),x,n=54),
                               np.broadcast_to([1.,-1.,0.],(54,3)))
