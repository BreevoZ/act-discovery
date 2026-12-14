import numpy as np
from actx import microwave_reflection as m


def test_conditional_signed_projection_and_absolute_bound():
    n=500
    rng=np.random.default_rng(456)
    d=dict(cell=np.arange(n)%9,sgn=rng.choice([-1,1],size=(n,2)),
        orient=np.ones((n,2)),hit=np.arange(n)%2,cosine=rng.uniform(.45,1.,n))
    d['sgn'][:40,0]=0
    area=d['sgn']*np.stack([d['cosine'],np.ones(n)],axis=1)
    v=np.zeros((n,3,4,2,5))
    v[:,:,:,:,0]=area[:,None,None,:]*.9
    v[:,:,:,:,0]+=rng.normal(size=(9,3,4,2))[d['cell']]
    v[:,:,:,:,2]=rng.normal(size=(n,3,4,2))
    v[:,:,:,:,3]=abs(v[:,:,:,:,2])
    t,w,z=m.contribution(d,v)
    assert len(w)==2*n-40 and w.min()>=0.
    np.testing.assert_allclose(z[:,:,:,0].sum(axis=0)/w.sum(),.9)
    assert (z[:,:,:,3]>=0).all()
    assert np.all(abs(z[:,:,:,2].sum(axis=0))<=z[:,:,:,3].sum(axis=0))
