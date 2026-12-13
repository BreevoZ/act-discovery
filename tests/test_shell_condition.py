import numpy as np
import pytest
from actx import shell_condition as x


@pytest.mark.parametrize('mode',['random','saturated','singleton'])
def test_reassignment(mode):
    rng=np.random.default_rng(535)
    k=61
    m=1025
    def coords(n):
        a=rng.uniform(-.032,.032,(n,2))
        return np.column_stack([a,np.sqrt(1.-(a*a).sum(axis=1)),rng.uniform(1820,2160,n)])
    t=coords(k)
    s=coords(m)
    kind=rng.choice([1,4,12,24,33],k)
    labels=rng.integers(0,4,m)
    mu=rng.uniform(-.999,.999,(k,4,4))
    if mode=='saturated':
        mu=np.sign(mu)
    if mode=='singleton':
        kind=np.arange(k)
    perm=x.assignments(t[:,3],kind,123,4,3)
    assert np.all(kind[perm]==kind[:,None])
    assert (np.sort(perm,axis=0)==np.arange(k)[:,None]).all()
    assert (np.floor(t[perm[:,5:],3]/50.)==np.floor(t[:,3,None]/50.)).all()
    if mode=='singleton':
        assert (perm==np.arange(k)[:,None]).all()
    a,g=x.calculate(t,s,labels,perm,mu,4)
    x.check(t,s,labels,perm,mu,a,g,range(8))
    for j,rows in enumerate([[0],range(1,5),range(5,8)]):
        average=np.mean([x.reference(t,s,labels,perm[:,r],mu)[1] for r in rows],axis=0)
        np.testing.assert_allclose(g[j],average,atol=1.e-12,rtol=1.e-9)
    if mode=='random':
        perm[0,1]=perm[1,1]
        with pytest.raises(ValueError):
            x.calculate(t,s,labels,perm,mu,4)
