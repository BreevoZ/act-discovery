import numpy as np
import pytest
from actx import even_bound as eb


def test_order_dual_ties_and_singletons():
    r=np.array([.3,-.3,.7,-.5,.2,0.,-.4])
    group=np.array([30,30,10,10,10,20,10])
    a=np.array([4.,2.,4.,2.,2.,18.,1.])
    o=eb.Order(a,group)
    inc=np.array([.2,.9,.4,-.1])
    dense=np.array([np.isin(np.arange(len(a)),o.order[i:j+1]) for i,j in zip(o.first,o.pair)],float)
    np.testing.assert_allclose(o.cumulative(r),dense@r)
    np.testing.assert_allclose(o.adjoint(inc),dense.T@inc)
    np.testing.assert_allclose(o.cumulative(np.eye(len(r))),dense,atol=1.e-14)
    np.testing.assert_allclose(o.adjoint(np.eye(len(inc))),dense.T,atol=1.e-14)
    worst=o.adversary(r)
    np.testing.assert_allclose(r@worst,.6+.4+1.4)
    assert (np.abs(np.diff(worst[o.order])[o.pair])<=o.delta+1.e-12).all()
    with pytest.raises(ValueError):
        o.measure(r+.1)
    P=np.eye(len(r))-np.linalg.pinv(np.eye(3)[o.labels][np.argsort(o.order)].T)@np.eye(3)[o.labels][np.argsort(o.order)].T
    s=np.sqrt(15.*o.delta)
    ref=np.linalg.solve(np.eye(len(s))+.36*(s[:,None]*dense)@P@(s[:,None]*dense).T,inc)
    np.testing.assert_allclose(o.preconditioner(s)(inc),ref,atol=1.e-12)


def data():
    rng=np.random.default_rng(4058)
    n=32
    i,j=np.triu_indices(n-1,1)
    e=eb.graph.subset((i,j,rng.uniform(2.,11.,len(i)),rng.uniform(100.,500.,len(i))),
                       n,4.5,8.,250.)
    q=rng.normal(size=n)
    q[3]=-q[7]
    k=np.arange(n)%3
    z=np.column_stack([np.ones(n),np.eye(6)[2*k+(q>0.)],rng.normal(size=(n,2))])
    return e,q,k,z


@pytest.mark.parametrize('lam',eb.GRID)
def test_direct_constrained_solve(lam):
    e,q,k,z=data()
    order=eb.Order(abs(q),k)
    sol=eb.optimize(eb.Metric(e,z),q,order,lam)
    a=np.eye(len(q))[e.i]-np.eye(len(q))[e.j]
    c=order.cumulative(a.T)
    loss=np.diag(1./e.h)+a@a.T+lam*c.T@(order.delta[:,None]*c)
    design=a@np.column_stack([q,z])
    x=np.linalg.solve(loss,design)
    truth=x@np.linalg.pinv(design.T@x,rcond=1.e-10)[:,0]
    np.testing.assert_allclose(sol.f/sol.exposure,truth,atol=2.e-8)
    np.testing.assert_allclose(sol.r@np.sign(q),0.,atol=1.e-9)
    np.testing.assert_allclose(sol.r[-1],0.,atol=1.e-12)
    if not lam:
        alt=eb.graph.optimize(e,q,z)[0]
        np.testing.assert_allclose(alt.r,sol.r,atol=1.e-11)
    perm=np.random.default_rng(32).permutation(len(q))
    m=np.argsort(perm)
    rev=e._replace(i=m[e.j],j=m[e.i],degree=e.degree[perm])
    alt=eb.optimize(eb.Metric(rev,z[perm]),q[perm],eb.Order(abs(q[perm]),k[perm]),lam)
    np.testing.assert_allclose(sol.f,-alt.f,atol=1.e-8)
    np.testing.assert_allclose(sol.r,alt.r[m],atol=1.e-8)


def test_edge_cases():
    e,q,k,z=data()
    metric=eb.Metric(e,z)
    with pytest.raises(ArithmeticError):
        eb.optimize(metric,q,eb.Order(abs(q),k),4.,limit=1)
    with pytest.raises(ValueError):
        eb.optimize(metric,q,eb.Order(abs(q),k),-2.)
    only=np.arange(len(q))
    zero=eb.optimize(eb.Metric(e,np.eye(len(q))),q,eb.Order(abs(q),only),2.)
    assert abs(zero.exposure)<1.e-10
    assert eb.choose([1.,.9,.85,.6,.59],[.2,.1,.1,.05,.01])==3
    assert eb.choose([1.,.9,.85,.6,.59],[.2,.1,.1,.15,.01])==1
