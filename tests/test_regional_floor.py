import numpy as np
import pytest
from scipy.stats import t as student
from actx import regional_floor as f


@pytest.mark.parametrize('g',[3,4,9,16,43,216])
def test_exact_equal(g):
    d=np.full(g,1./g)
    for cut in [0.,.25,2.,4.5]:
        ref=2.*student.sf(cut,g-1)
        assert f.tail(d,cut)==pytest.approx(ref,rel=2.e-10)
        assert f.effective_floor(d,cut)==pytest.approx(ref)
        if cut==2.:
            p,b=f.quadratic(d,cut)
            assert p==pytest.approx(ref,rel=1.e-9)
            np.testing.assert_allclose(b.diagonal(),0.,atol=1.e-10)
    if g<100:
        assert f.quantile(d,.05)==pytest.approx(student.isf(.025,g-1),rel=1.e-9)


def test_rank_and_exposure_order():
    rng=np.random.default_rng(56822)
    for _ in range(50):
        v=np.sort(rng.uniform(.01,1.,rng.integers(4,20)))
        d=np.r_[v/v.sum(),0.,0.]
        j=np.argmax(d)
        alt=d.copy()
        alt[0]*=.5
        alt[j]+=.5*d[0]
        h=rng.uniform(.7,4.9)
        assert f.tail(alt,h)>f.tail(d,h)>=f.effective_floor(d,h)
        p,matrix=f.quadratic(d,h)
        assert p==pytest.approx(f.tail(d,h),rel=1.e-9)
        # Scale the variance along a random direction in white score space.
        a=rng.normal(size=len(d))
        a/=np.linalg.norm(a)
        z=np.diag(np.sqrt(d))
        b=np.sqrt(d)
        cost=z-np.outer(d,b)
        form=np.outer(b,b)-h*h*len(v)/(len(v)-1)*(cost.T@cost)
        def probability(t):
            u=np.eye(len(d))+(np.sqrt(1.+t)-1.)*np.outer(a,a)
            val=np.linalg.eigvalsh(u@form@u)
            sine,w=f.nodes(128)
            return w@np.prod(1.-val[:-1]/(sine[:,None]*val[-1]),axis=1)**(-.5)
        delta=.0001
        assert probability(0.)==pytest.approx(p,rel=1.e-8)
        finite=(probability(delta)-probability(-delta))/delta
        assert finite==pytest.approx(a@matrix@a,abs=1.e-8)
    with pytest.raises(ValueError):
        f.tail(np.array([.1,.2,.3]),1.)


def test_diameter_and_mgf():
    rng=np.random.default_rng(7869)
    for g in range(3,14):
        w=2.*((np.arange(1<<g)[:,None]>>np.arange(g))&1)-1.
        y=np.column_stack([rng.normal(size=(g,12)),np.arange(g),np.arange(g)%2])
        y-=y.mean(axis=0)
        z=np.sort(abs(w@y/np.linalg.norm(y,axis=0))*np.sqrt((g-1.)/g),axis=0)
        for c in np.linspace(.2,np.sqrt(g-1.)+.02,22):
            assert (z>c+1.e-10).mean(axis=0).max()<=f.reference(g,c).min()+1.e-12
    for risk in [0.,.015,.05]:
        n=np.array([15,16,16,12])
        assert f.union_reference(n,f.cutoff(n,risk))<=risk
    assert f.guarantee(0.,511)==1.
    assert f.guarantee(.05,0)==1.


def test_correlated_counts():
    rng=np.random.default_rng(82965)
    d=rng.uniform(.1,1.,(9,4))
    d/=d.sum(axis=0)
    eye=f.combine(d,2.7,np.eye(4))
    assert eye['rank2']==pytest.approx(eye['rank4'])
    assert eye['rank4']<eye['independent']<eye['union']
    identical=f.combine(np.repeat(d[:,:1],4,axis=1),2.7,np.ones((4,4)))
    assert identical['rank4']==pytest.approx(identical['single'])
    template=np.eye(4)*.5+.5
    mixed=f.combine(d,2.7,template)
    assert mixed['rank2']<mixed['rank4']<eye['rank4']


def test_gaussian_pair_inequality():
    # Independent trials. Compare joint exceedances with second + bounded fourth order.
    rng=np.random.default_rng(63799)
    d=np.array([.1,.3,.1,.01,.24,.25])
    c=1.65
    p,h=f.quadratic(d,c)
    q=.5*(h*h).sum()
    z=rng.standard_normal((2,65536,6))
    def above(a):
        y=a*np.sqrt(d)
        t=y.sum(axis=1)
        return abs(t)>c*np.linalg.norm(y-d*t[:,None],axis=1)*np.sqrt(6/5)
    a=above(z[0])
    for rho in [-.85,-.5,0.,.2,.4,.85]:
        b=above(rho*z[0]+np.sqrt(1-rho*rho)*z[1])
        observed=(a&b).mean()
        mid=p*p+rho**2*q
        remainder=rho**4*(p*(1-p)-q)
        se=np.sqrt(observed*(1-observed)/len(a))
        assert abs(observed-mid)<remainder+5.*se
