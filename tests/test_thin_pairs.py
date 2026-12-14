import numpy as np
from actx import thin_pairs as p


def test_packed_identities():
    rng=np.random.default_rng(12485)
    n=104
    idx=rng.permutation(n)
    v=rng.normal(size=(n,len(p.CASES),2,2))
    v[:,:,0]=v[:,:1,0]
    v[rng.random(size=v.shape[:2])<.2]=0.
    v[:,p.CASES.index('mask5')]=v[:,p.CASES.index('select5')]
    v[17:22]=0.
    rows=np.zeros((n,9))
    rows[:,3]=idx
    rec=p.encode(rows,v)
    assert len(rec['ids'])<=n-5
    result=np.zeros_like(v)
    result[rec['ids']]=p.decode(rec)
    np.testing.assert_array_equal(result[idx],v)
    v[:]=0.
    blank=p.encode(rows,v)
    assert len(p.decode(blank))==0
