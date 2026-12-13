import numpy as np
from actx import shell_pair_data as p


def test_derivative_mapping():
    rng=np.random.default_rng(12551)
    t=object.__new__(p.Template)
    q=rng.integers(1,101,(8,5,25,4,2))
    t.train=np.arange(8)
    t.p,t.grad=p.pm.radial(q)
    t.first=2000
    t.grid=t.first+np.arange(25)+.5
    t.index={i+51:i for i in range(5)}
    t.support=q.sum(axis=(0,4))
    labels=np.array([2,12,4,5])
    z=rng.uniform(2000.,2025.,size=328)
    c,r,mu,n=t.lookup(z,labels,True)
    np.testing.assert_array_equal(c,[1,1,3,4])
    assert mu.shape==n.shape==(328,len(labels),4)
    vals=rng.normal(size=(328,4,4,4))
    a=t.influence(c,r,vals)
    b=np.zeros_like(a)
    for i in range(len(z)):
        for j,key in enumerate(c):
            b+=t.grad[:,key,r[i]]@vals[i,:,j,:].T
    np.testing.assert_allclose(a,b,rtol=1.e-11,atol=1.e-12)
