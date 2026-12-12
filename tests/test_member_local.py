import numpy as np
from actx.member_local import residual,locality,direct


def test_joint_geographic_projection():
    rng=np.random.default_rng(37029)
    g=rng.integers(7,size=520)
    b=rng.integers(39,size=520)
    X=np.column_stack([np.ones(len(g)),rng.normal(size=(len(g),4))])
    Y=rng.normal(size=(len(g),4))
    D=np.column_stack([np.eye(b.max()+1)[b]]+[X*(g[:,None]==k) for k in np.unique(g)])
    expected=Y-D@np.linalg.lstsq(D,Y,rcond=None)[0]
    r,it=residual(g,X,b,Y)
    assert it<80
    np.testing.assert_allclose(expected,r,atol=5.e-10)
    np.testing.assert_allclose(expected,direct(g,X,b,Y),atol=1.e-11)


def test_nested_variance_cells():
    rng=np.random.default_rng(723)
    a,b=locality(rng.uniform(0,360,20000),rng.uniform(-60,20,20000),parts=3)
    z=np.argsort(a)
    assert (np.diff(b[z])[np.diff(a[z])==0]==0).all()
