import numpy as np
import pytest
from scipy.stats import t
from actx import profile_ratio as p
from actx.ratios import fieller


def test_single():
    rng=np.random.default_rng(47649)
    kinds=set()
    for _ in range(50):
        x,y=rng.normal(size=2)*5.
        v=rng.normal(size=(2,2))
        v=v.T@v+.2*np.eye(2)
        check=fieller(x,y,v,39)
        kinds.add(check[0])
        a=p.Profile([[x],[y]],v)
        h,arcs=a.test(39)
        assert h['q']<1.e-9
        z=np.array([[p.ratio(t) for t in pair] for pair in arcs])
        kind,left,right=check
        if kind=='bounded':
            target=[[left,right]]
        elif kind=='outside':
            target=[[-np.inf,left],[right,np.inf]]
        else:
            assert kind=='all'
            target=[[-np.inf,np.inf]]
        np.testing.assert_allclose(z,target,rtol=1.e-8,atol=1.e-9)
    assert kinds=={'bounded','outside','all'}
    assert p.critical(1,39)==pytest.approx(t.ppf(.975,38)**2)


@pytest.mark.parametrize('k',[2,5,10])
def test_projective(k):
    rng=np.random.default_rng(174+k)
    for it in range(7):
        v=rng.normal(size=(2*k,2*k))
        v=v@v.T+np.eye(2*k)
        uv=rng.normal(size=(2,k))*(1.+it)
        a=p.Profile(uv,v)
        phi=np.linspace(-np.pi/2,np.pi/2,513)
        q=a.distance(phi)
        for x,y in zip(phi[::16],q[::16]):
            r=np.r_[np.cos(x),-np.sin(x)]
            z=r@uv
            u=np.kron(r[None,:],np.eye(k))
            np.testing.assert_allclose(y,z@np.linalg.solve(u@v@u.T,z),rtol=2.e-12)
        best,s=a.minimum()
        assert s<=q.min()+1.e-10
        ref=a.minimum(grid=4096)[1]
        np.testing.assert_allclose(s,ref,rtol=1.e-10)
        for level in [p.critical(k,156),q.min()*.99,q.min()+.4*np.ptp(q),q.max()*1.1]:
            inside=np.zeros(len(q),bool)
            for left,right in a.sets(level):
                assert left<=right
                inside|=(phi>=left)&(phi<=right)
            np.testing.assert_array_equal(inside,q<=level)
        for change in [np.kron([[0.,1.],[1.,0.]],np.eye(k)),np.diag(np.repeat([.1,8.],k)),
                       np.kron(np.eye(2),rng.normal(size=(k,k))+3*np.eye(k))]:
            b=p.Profile((change@uv.ravel()).reshape(2,k),change@v@change.T)
            f=b.test(156)[0]
            np.testing.assert_allclose(f['q'],s,rtol=1.e-9)


def test_weak_and_point():
    weak=p.Profile(np.zeros((2,3)),np.eye(6))
    out,arcs=weak.test(55)
    assert out['p']==1 and arcs==[(-np.pi/2,np.pi/2)]
    no=p.Profile([[4.,0.],[0.,4.]],np.eye(4))
    out,arcs=no.test(55)
    assert not arcs and out['q']==pytest.approx(16.)
    tangent=p.Profile([[1.,0.],[0.,2.]],np.eye(4))
    np.testing.assert_allclose(tangent.sets(1.),[(0.,0.)],atol=1.e-8)
    np.testing.assert_allclose(tangent.sets(4.),[(-p.HALF,p.HALF)])
    with pytest.raises(np.linalg.LinAlgError):
        p.Profile(np.zeros((2,3)),np.ones((6,6)))
    with pytest.raises(ValueError):
        p.critical(5,4)
