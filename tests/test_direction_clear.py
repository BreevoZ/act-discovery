import numpy as np
from actx import direction_clear_stats as s


def test_support_check():
    rng=np.random.default_rng(613)
    n=6
    full=rng.normal(size=(n,3,5,s.x.K,3))
    group=np.arange(n)
    z=dict(table=full,block=group,q=rng.uniform(2.,4.,(n,3)),h=rng.normal(size=(n,3,2,3)),
           pairs=group*100,strict=group*15)
    diff=(full[...,0]-full[...,1])[...,s.c.POSITIONS].mean(axis=-1)
    new=dict(table=np.stack([diff,diff*.75,diff*.32],axis=-1),block=group)
    for key in ['pairs','strict']:
        new[key]=np.broadcast_to(z[key][:,None,None],(n,s.c.M,3))
    assert s.c.check(new,z)<1.e-12
    terms,scores=s.estimate(new,z)
    for q in [terms,scores]:
        np.testing.assert_allclose(q[:,:,0]*.75,q[:,:,1],atol=1.e-14)
        np.testing.assert_allclose(q[:,:,0]*.32,q[:,:,2],atol=1.e-14)


def test_footprint_union():
    d=s.c.MARGIN
    f=np.zeros((2*d+128,2*d+128),np.uint8)
    m=np.zeros_like(f)
    f[d+64,d+84+d]=1
    m[d+64,d+84-d]=1
    step=s.c.g.STEP
    query=np.array([[64.,64.,20.*step,0.]])
    residual,ok,err,count=s.c.evaluate(m,f,-64.*step,query,0)
    assert not ok[0,0] and ok[0,24]
    assert 0.<residual[0,0]<.5 and residual[0,24]==0.
    assert count==1 and err<1.e-10
