from itertools import product
import numpy as np
from actx import thin_stats as s


def test_exact_discrete_path():
    rng=np.random.default_rng(91)
    n,q,r=25,4,6
    x=rng.normal(size=(n,q,r))
    z=rng.normal(size=(n,2))
    h=x.sum(axis=2)
    d=np.einsum('ijk,ilk->jl',x,x)
    result=s.path(n,h.T@h,d,h.T@z,d)
    flags=np.array(list(product([0,1],repeat=r)))
    for k,p in s.PATH.items():
        u=np.einsum('ijk,rk->rij',x,flags/p)
        wt=(p**flags.sum(axis=1))*(1-p)**(r-flags.sum(axis=1))
        g=np.einsum('r,rnj,rnk->jk',wt,u,u)
        m=np.einsum('r,rnj,nk->jk',wt,u,z)
        coef=np.linalg.solve(g,m)
        y=m[:,1]@coef[:,0]/n
        np.testing.assert_allclose(result[k],y,atol=2.e-12)


def test_response_and_scores():
    rng=np.random.default_rng(301)
    n=np.full(20,47)
    x=rng.normal(size=(len(n),n[0],4))
    z=rng.normal(size=(len(n),n[0],2))
    g=x.transpose(0,2,1)@x
    c=x.transpose(0,2,1)@z
    d=g*.7
    ids=np.arange(len(n))+13005
    e=s.estimate(ids,n,g,d,c,g,True)
    k=dict(zip(e.names,e.value))
    for name,p in s.PATH.items():
        np.testing.assert_allclose(k[name],k['all']/(1+.7*(1./p-1.)))
    np.testing.assert_allclose(k['slope'],.7*k['all'])
    np.testing.assert_allclose(k['extrapolation'],k['all']/.3)
    w=np.zeros(len(n))
    w[7]=1.e-5
    def eval_weights(q):
        v=q[:,None,None]
        return s.estimate(ids,n*q,g*v,d*v,c*v,g*v,True).value
    np.testing.assert_allclose((eval_weights(1.+w)-eval_weights(1.-w))/2.e-5,e.score[7],atol=1.e-10)
    assert s.condition(g,d)['eligible']
    assert not s.condition(g,1.08*g)['eligible']


def test_shifted_noise_average():
    rng=np.random.default_rng(98)
    n=1600
    mu=rng.normal(size=(n,3))
    eps=rng.normal(size=(n,3))
    x=mu+eps
    other=rng.normal(size=(n,2))
    curves=s.path(n,x.T@x,eps.T@eps,x.T@other,eps.T@eps)
    draws=rng.choice([-1.,1.],size=(2048,n)).astype(np.int8)
    # Reweight the eps contributions only, to realize the required scatter increment.
    p=np.linalg.solve(x.T@x+eps.T@eps,x.T@other[:,0])
    values=(other[:,1]@(x@p)+draws@(other[:,1]*(eps@p)))/n
    assert abs(np.mean(values)-curves['half'])<4*values.std()/np.sqrt(len(draws))
