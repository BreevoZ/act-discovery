import numpy as np
import pytest
from actx import stratified as q,scatter_regression as ref


@pytest.mark.parametrize('seed',range(4))
def test_unbalanced_regions_strata_and_sparse_classes(seed):
    g=np.random.default_rng(seed)
    n=400
    s=g.integers(0,25,n)
    a=g.integers(0,12,n)
    s[:50]=100+np.arange(50)
    s[50:70]=99
    a[50:70]=9
    x=np.column_stack([g.random(n)<.17,g.normal(size=n),g.uniform(3,9,n)])
    y=x@g.normal(size=(3,4))+s[:,None]+g.normal(size=(n,4))
    def direct(i):
        d=np.eye(np.max(s)+1)[s[i]]
        mat=np.column_stack([x[i],d[:,d.sum(axis=0)>0]])
        return np.linalg.lstsq(mat,y[i],rcond=None)[0][0]
    fit=q.regression(x,y,s,a)
    np.testing.assert_allclose(fit.value,direct(a>=0),atol=1.e-10)
    np.testing.assert_allclose(fit.delete,np.array([direct(a!=k) for k in fit.parent]),atol=1.e-10)
    simple=q.regression(x[:,0],y,s,a)
    f=ref.ols(x[:,0],y,np.ones(n),s,a)
    np.testing.assert_allclose(simple.delete,f.loo,atol=1.e-10)
    np.testing.assert_allclose(simple.share,f.leverage,atol=1.e-10)
    m,c,h,w=q.overlap(x[:,0],y,s)
    np.testing.assert_allclose(m[1]-m[0],simple.value,atol=1.e-10)
    np.testing.assert_allclose(m[0],(w*(1-x[:,0]))@y,atol=1.e-10)
    np.testing.assert_allclose(m[1],(w*x[:,0])@y,atol=1.e-10)
    assert c.sum()==n
    np.testing.assert_equal(w[:50],0.)
    assert np.count_nonzero(h)<=26


def test_no_support_and_singular_deletions():
    v=np.arange(12)
    b=v<4
    with pytest.raises(ValueError):
        q.overlap(b,v,b)
    with pytest.raises(ValueError):
        q.regression(b,v,np.zeros_like(v),v//4)
    with pytest.raises(ValueError):
        q.regression(np.column_stack([v,v]),v,b,v%3)
    with pytest.raises(ValueError):
        q.overlap(v,v,v%3)
    with pytest.raises(ValueError):
        q.regression(v,v,b,b)
