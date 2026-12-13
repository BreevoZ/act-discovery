import numpy as np
from actx import even_sign_simulation as m


def test_conditional_sign_trials():
    rng=np.random.default_rng(8174)
    n,p=8,3
    y=rng.normal(size=(n,p))
    x=rng.uniform(.1,2.,(n,p))
    a=m.s.Family(y,x)
    b=m.s.Family(y*np.array([1.,2.,-1.]),x)
    t=list(m.trial(a,345,128,127))
    u=list(m.trial(b,345,128,127))
    assert len(t)==4 and t[0]['median_crit']<=np.sqrt(n-1.)
    assert all(s['reference']==2**(n-1) for s in t)
    for j,k in zip(t,u):
        assert j['method']==k['method']
        assert j['below_001']<=j['below_01']<=j['rate']<=j['below_10']<=1.
        assert j['rate']==k['rate']
