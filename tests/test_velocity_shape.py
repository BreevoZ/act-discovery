import numpy as np
from actx import velocity_shape as a,velocity_shape_coarse as co
from actx import velocity_shape_simulation as sim,velocity_shape_spectral as spec


def test_extract():
    rng=np.random.default_rng(708)
    n=rng.integers(30,150,40)
    z=rng.normal(size=(len(n),len(a.d.PROXIES),2,5))
    raw=a.select(z,'primary','mean','BT')
    np.testing.assert_allclose(raw[:,0,:5],z[:,1,0])
    np.testing.assert_allclose(raw[:,1,5:],z[:,0,1])
    delta=a.select(z,'primary',None,'difference')
    np.testing.assert_allclose(delta[:,0],raw[:,0,:5]-raw[:,0,5:])
    value,g,c=a.moments(n,raw)
    np.testing.assert_allclose(value,raw.sum(axis=0)/n.sum())
    np.testing.assert_allclose(c,np.cov(g.reshape(len(n),-1),rowvar=False)*len(n))
    i=5
    np.testing.assert_allclose(value-g[i]/(1.-n[i]/n.sum()),
                      (raw.sum(axis=0)-raw[i])/(n.sum()-n[i]))
    assert len(set(c[0] for c in a.cases(True)))==len(list(a.cases(True)))


def test_simulation():
    rng=np.random.default_rng(918)
    n=rng.integers(1,70,32)
    raw=rng.standard_normal((len(n),2,5))
    mu,h,c=a.moments(n,raw)
    p=5
    k=a.pr.critical(p,len(n))
    reg=sim.chi2.ppf(.95,p-1)
    for law in sim.LAWS:
        z,v=sim.generate(law,rng,8,n/n.sum(),h.reshape(len(n),-1),np.arange(len(n))//3)
        y=z.reshape(-1,2,p)+mu
        q=sim.reject(y,v,.65,k,reg)
        for j,b in enumerate(y):
            model=a.pr.Profile(b,v[j])
            point=model.distance(np.arctan(.65))
            _,best=model.minimum(1024)
            np.testing.assert_array_equal(q[j],[point>k,best>k,best>reg])


def test_trial():
    rng=np.random.default_rng(6247)
    n=np.ones(27)
    for i in range(6):
        raw=rng.normal(size=(27,2,2))
        raw[:,0,0]+=i*.3
        raw[:,1,1]+=i*.3
        _,lo,hi,_=co.trial(raw,n,1.,92,draws=255)
        test=co.s.supremum(raw,255,92,tolerance=0)
        assert lo==(test['p_high']<=.05) and hi==(test['p_low']<=.05)


def test_witness():
    rng=np.random.default_rng(51289)
    q=rng.normal(.14,.95,500)
    first=spec.tilt(q,spec.FIRST)
    second=spec.tilt(q,spec.SECOND)
    assert first.min()>0 and second.min()>0
    weights=np.array([first,second]).T
    components=np.array([[-1.,spec.RATIO],[0.,1.]])
    profiles=rng.normal(size=(2,5))
    maps=components@(weights[:,:,None]*profiles)
    measured=np.einsum('n,nij->ij',q,maps)/len(q)
    np.testing.assert_allclose(spec.gain_matrix()@maps.mean(axis=0),measured,atol=1.e-13)
    assert spec.gain_matrix()[1,0]==0.
