import numpy as np
from actx import lattice_marks as lm


def test_response_separation():
    rng=np.random.default_rng(414)
    p=np.array([.45,.17,.38])
    q=np.array([.6,.08,.32])
    f=.48
    common=(1.-f)/9.
    pattern=f*np.outer(q,p).ravel()
    n=common+pattern
    for a,b in [(.6,.2),(.12,-.4),(-.1,.07)]:
        src=common*a+pattern*b
        v=np.column_stack([n,src+n,n])
        # Same expected phase composition in every block, different abundance.
        s=v[None]*rng.uniform(.5,3.,size=(30,1,1))
        _,_,z,tests=lm.response(s)
        target=np.array([(1-f)*a+f*b,b,f,a,a-b])
        np.testing.assert_allclose(z,np.broadcast_to(target,z.shape),atol=1.e-12)
        np.testing.assert_allclose(tests[1],0.,atol=1.e-12)


def test_cell_order():
    rng=np.random.default_rng(6)
    x,y=rng.integers(0,3,(2,600))
    cell=rng.integers(10,20,len(y))
    z,u=rng.normal(size=(2,len(y)))
    obs=np.column_stack([z-u,z,u])
    temp=lm.aggregate(cell,x,y,obs)
    got=lm.collapse(temp).sum(axis=0)
    exp=lm.design(x,y).T@np.column_stack([np.ones(len(y)),z,u])
    np.testing.assert_allclose(got,exp,atol=1.e-12)
