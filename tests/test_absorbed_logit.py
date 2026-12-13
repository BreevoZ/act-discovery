import pytest
import numpy as np
from scipy.special import expit
from scipy.optimize import root
from actx.absorbed_logit import overlap


@pytest.mark.parametrize('groups',[1,6,19])
@pytest.mark.parametrize('seed',[31,33,40])
def test_dense_agreement(groups,seed):
    rng=np.random.default_rng(seed)
    n=3200
    code=rng.integers(0,groups,size=n)
    x=rng.normal(size=(n,6))
    z=np.column_stack([np.eye(groups)[code],x])
    real=rng.random(n)<expit(z@rng.normal(0.,.55,size=z.shape[1]))
    w,info=overlap(code,real,x)
    dense=root(lambda b:z.T@(expit(z@b)-real),np.zeros(z.shape[1]),tol=1.e-11)
    assert dense.success
    expected=expit(z@dense.x*(1.-2.*real))
    np.testing.assert_allclose(w,expected,atol=1.e-9,rtol=5.e-9)
    np.testing.assert_allclose(z.T@(w*(1.-2.*real)),0.,atol=2.e-6)
    assert info['delta']<1.e-8 and info['cells']==groups
    # A redundant column, reversed labels and redundant shifts inside cells.
    q=np.column_stack([x[:,0],code,x[:,::-1]+code[:,None]])
    u,_=overlap(code,~real,q)
    np.testing.assert_allclose(u,w,atol=2.e-9)


def test_discrete():
    code=np.array([2,2,2,8,8,8,8,8,1,1,9,11])
    real=np.array([1,1,0,1,0,1,0,0,1,1,0,0],bool)
    w,info=overlap(code,real,np.c_[code,np.ones(len(code))])
    np.testing.assert_allclose(w,[1/3,1/3,2/3,.6,.4,.6,.4,.4,0,0,0,0])
    assert info['steps']==0 and info['cells']==2


def test_boundary_solution():
    # The second cell is perfectly separable, the first has identical pairs.
    code=np.array([0]*40+[1]*80)
    real=np.arange(120)%2==1
    x=np.column_stack([(code==1)*real,np.ones(len(real))])
    w,info=overlap(code,real,x)
    np.testing.assert_allclose(w[:40],.5,atol=1.e-10)
    assert w[40:].sum()<1.e-7 and info['peak']>16
    w,info=overlap(code,real,real[:,None])
    assert not w.any() and info['cells']==0


def test_errors():
    with pytest.raises(ValueError):
        overlap([1,2],[True,False],[[1.],[np.inf]])
    with pytest.raises(ArithmeticError):
        overlap([3,3],[True,False],[[1.],[2.]],iterations=1)
    w,_=overlap([1,2],[False,True],np.ones((2,0)))
    assert not w.any()
