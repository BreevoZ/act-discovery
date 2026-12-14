import numpy as np
import pytest
from actx import stack_cost as a


@pytest.mark.parametrize('count',[1,2,4])
@pytest.mark.parametrize('restricted',[False,True])
def test_quadratic_bound_and_null_directions(count,restricted):
    rng=np.random.default_rng(4115+count)
    n,k,d=65,6,12
    use=np.arange(d//2) if restricted else np.arange(d)
    data=rng.normal(size=(7,n,k+d))+rng.normal(size=k+d)
    moment=a.tr(data)@data/n
    m=rng.normal(size=(7,count,d))
    y=rng.normal(size=(7,count,k))
    w=a.least_squares(moment,d)
    r=y-m@a.tr(w)
    c=moment[:,:d,:d]
    v=a.adjust(c,m,r,use)
    np.testing.assert_allclose(m@a.tr(w+v.slope),y,atol=1.e-11)
    np.testing.assert_allclose(a.loss(w+v.slope,moment)-a.loss(w,moment),v.cost,atol=1.e-11)
    np.testing.assert_allclose(a.loss(w+.5*v.slope,moment)-a.loss(w,moment),v.cost*.25,atol=1.e-11)
    if restricted:
        np.testing.assert_equal(v.slope[...,d//2:],0.)
    for i in range(len(w)):
        x,t=data[i,:,:d],data[i,:,d:]
        np.testing.assert_allclose(np.linalg.lstsq(x,t,rcond=None)[0].T,w[i],atol=1.e-12)
        baseline=x@w[i].T
        u=x[:,use]
        s=m[i][:,use]
        direct=np.block([[u.T@u,s.T],[s,np.zeros((count,count))]])
        rhs=np.vstack([u.T@(t-baseline),r[i]])
        sol=np.linalg.solve(direct,rhs)[:len(use)]
        np.testing.assert_allclose(sol.T,v.slope[i][:,use],atol=1.e-11)
        trial=rng.normal(size=sol.shape)
        trial-=s.T@np.linalg.solve(s@s.T,s@trial)
        extra=np.mean((u@trial)**2,axis=0)
        new=np.mean((t-baseline-u@(sol+trial))**2,axis=0)
        np.testing.assert_allclose(new,a.loss(w,moment)[i]+v.cost[i]+extra,atol=1.e-11)


def test_invariance_and_analytic_two_constraint_case():
    c=np.diag([4.,2.,1.])
    m=np.array([[1.,0.,0.],[2.,0.,3.]])
    r=np.array([[1.],[8.]])
    v=a.adjust(c,m,r)
    np.testing.assert_allclose(v.slope,[[1.,0.,2.]],atol=1.e-14)
    np.testing.assert_allclose(v.cost,[8.])
    q=np.array([[2.,-1.],[1.,1.]])
    w=a.adjust(c,q@m,q@r)
    np.testing.assert_allclose(w.slope,v.slope)
    with pytest.raises(ValueError,match='rank'):
        a.adjust(c,m,r,[0,1])
    with pytest.raises(ValueError):
        a.adjust(c,m,r,[1,1])


def test_unobserved_middle_signal_even_with_exact_anchors():
    # A component present only at intermediate flux cannot change the control
    # or endpoint moments. Its intermediate amplitude is unconstrained.
    m=np.array([[1.,0.,0.],[0.,1.,0.]])
    y=np.array([[1.],[2.]])
    w=a.adjust(np.eye(3),m,y).slope
    np.testing.assert_allclose(m@w.T,y)
    middle=m.mean(axis=0)
    for hidden in [-75.,0.,70.]:
        actual=y.mean()+hidden
        assert (actual-middle@w.T).item()==pytest.approx(hidden)
