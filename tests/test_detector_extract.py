import numpy as np
from actx import detector_extract as d


def test_sparse_aggregation():
    rng=np.random.default_rng(8432)
    for n in [0,91]:
        ids=rng.integers(0,9,n)
        w=rng.normal(size=(n,2,2,3))
        v=rng.normal(size=(n,7))
        b=rng.random((n,d.K,d.N))
        idx,mat=d.groups(ids)
        got=d.aggregate(mat,w,v,b)
        assert got.shape==(len(idx),2,2,3,7,22)
        z=np.column_stack([np.ones(n),b.reshape(n,21)])
        for k,j in enumerate(idx):
            ok=ids==j
            expected=np.einsum('igak,iv,ib->gakvb',w[ok],v[ok],z[ok])
            np.testing.assert_allclose(got[k],expected,atol=1.e-12)


def test_intersection():
    masks=np.zeros((2,100,100),np.uint8)
    masks[0,50,70]=9
    masks[1,55,70]=5
    args=(masks[0]|masks[1],*masks)
    circles=np.array([[50.,50.,20.*d.g.STEP,0.]])
    truth=np.stack([d.g.reference(m,-50.*d.g.STEP,circles[0])[1] for m in args])
    b,err=d.probabilities(args,-50.*d.g.STEP,circles,truth[None])
    assert err<1.e-10
    assert 0.<b[0,1,0]+b[0,2,0]-b[0,0,0]<b[0,0,0]
