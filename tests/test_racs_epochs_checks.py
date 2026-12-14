import itertools
import numpy as np
from actx import racs_epochs_checks as r


def test_paired_finite_population_convolution_against_enumeration():
    sizes=[3,6,2,5]
    counts=[1,3,2,0]
    k=np.repeat(np.arange(4),sizes)
    a=np.array([1,0,0,1,0,1,0,1,1,0,1,0,0,1,0,0])
    subsets=[list(itertools.combinations(np.flatnonzero(k==i),n)) for i,n in enumerate(counts)]
    values=np.array([sum(a[list(x)].sum() for x in row) for row in itertools.product(*subsets)])
    for g in itertools.product(*subsets):
        y=np.zeros(len(k))
        y[list(itertools.chain.from_iterable(g))]=1.
        hits,expected,p=r.null(a,y,k)
        np.testing.assert_allclose([hits,expected,p],[int(a@y),values.mean(),(values>=hits).mean()],
                                    atol=1.e-11)


def test_changed_calibrations_are_recentred_inside_every_deletion():
    rng=np.random.default_rng(28034)
    n=170
    x=rng.normal(size=(n,4))
    a=rng.normal(size=n)
    group=rng.integers(0,9,n)
    cells=rng.integers(0,23,n)
    y=rng.normal(size=(n,2))
    z=r.updated(x,a)
    test=r.q.regression(z,y,cells,group)
    for k,w in zip(test.parent,test.delete,strict=True):
        i=group!=k
        np.testing.assert_allclose(r.centered(z[i],y[i],cells[i]),w,atol=1.e-10)
