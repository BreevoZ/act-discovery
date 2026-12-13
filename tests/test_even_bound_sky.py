import numpy as np
from actx import even_bound_sky as s


def test_noise_gram_and_separate_adversaries(monkeypatch):
    rng=np.random.default_rng(1118)
    n=34
    u=rng.uniform(size=(n,2))
    u[1:5]=u[0]
    monkeypatch.setattr(s.d.px,'unit_position',lambda tab,k:u)
    g=np.arange(n)%3
    monkeypatch.setattr(s.d.b,'strata',lambda tab:g)
    r=rng.normal(size=(n,5))
    for j in range(3):
        r[g==j]-=r[g==j].mean(axis=0)
    q=rng.normal(size=n)
    t=rng.normal(size=(n,12))
    fit=s.factors(None,q,0,r,t,3)
    w=r[:,[0,3]]
    p,_=s.d.px.patch(u,7.5,0.)
    K=(g[:,None]==g[None,:])*np.minimum.outer(abs(q),abs(q))
    np.testing.assert_allclose(fit['shared'],w.T@(p[:,None]==p[None,:])@w)
    np.testing.assert_allclose(fit['walk'],w.T@K@w)
    att=fit['attack']
    assert (abs(att)<=np.diag(att)[:,None]+1.e-9).all()
