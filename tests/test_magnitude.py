import numpy as np
import pytest
from actx import magnitude as m


def test_sign():
    rng=np.random.default_rng(7120)
    h=rng.integers(0,18,3601)
    q=rng.normal(size=len(h))+.14*h/18
    s=(q>0).astype(int)
    obs=m.match(q,h)
    even=h*100+np.floor(abs(q)/.2).astype(int)
    y=1.7*q+rng.normal(size=36)[h*2+s]+rng.normal(size=even.max()+1)[even]
    np.testing.assert_allclose(obs.matched@y/obs.exposure,1.7,atol=1.e-12)
    x=obs.matched
    # Direct weighted regression over half differences without the galaxy-weight formula.
    ty=rng.normal(size=len(h))
    num=den=0.
    for g in np.unique(h):
        samples=[]
        for j in np.unique(even[h==g]):
            a,b=(even==j)&(q>0.),(even==j)&(q<0.)
            if a.any() and b.any():
                samples.append([4./(1./a.sum()+1./b.sum()),
                               .5*(q[a].mean()-q[b].mean()),.5*(ty[a].mean()-ty[b].mean())])
        w,d,t=np.array(samples).T
        u=d-np.average(d,weights=w)
        num+=w@(u*t)
        den+=w@(u*u)
    np.testing.assert_allclose([x@ty,obs.exposure],[num,den],atol=1.e-11)
    assert obs.exposure<=obs.within@obs.within<=q@q
    opposite=m.match(-q,h)
    np.testing.assert_allclose(opposite.matched,-x,atol=1.e-13)


def test_no_information():
    h=np.array([1,1,1,1,2,2,2])
    q=np.array([-1.12,-1.1,1.19,1.11,-.05,-.86,-1.2])
    a=m.match(q,h)
    assert a.matched_n==4 and a.used_n==a.exposure==a.strata==0
    np.testing.assert_array_equal(a.matched,np.zeros_like(q))
    with pytest.raises(ValueError):
        m.match(q*0.,h)


def test_bound():
    rng=np.random.default_rng(2573)
    h=rng.integers(0,6,997)
    q=rng.normal(size=len(h))
    z=rng.uniform(.4,.7,len(h))
    data=m.match(q,h)
    for group,x in [(h,abs(q)),(2*h+(q>0),z),(h,np.round(abs(q),1))]:
        w=data.matched
        v,witness=m.sharp(x,group,w,True)
        assert v>=0. and m.sharp(x,group,w)==pytest.approx(v)
        assert w@witness==pytest.approx(v,abs=1.e-11)
        assert abs(w@np.sin(x+group))<=v+1.e-12
        for k in np.unique(group):
            i=np.where(group==k)[0]
            t=i[np.argsort(x[i])]
            assert np.all(abs(np.diff(witness[t]))<=np.diff(x[t])+1.e-12)
    with pytest.raises(ValueError):
        m.sharp(x,h,w+1.)
