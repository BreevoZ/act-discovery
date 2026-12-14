import numpy as np
from actx import radio_dilation as d


def test_multiplier_cancels_and_recovers_horizontal_shift():
    rng=np.random.default_rng(7418)
    cells=np.r_[14000:14060,15000:15060]
    x=rng.normal(size=len(cells))*.12
    flux=10.*np.exp(rng.uniform(0.,np.log(50.),size=len(cells)*100))
    ix=np.repeat(np.arange(len(cells)),100)
    alpha=[-.1,-.2]
    b=.85
    k=.14
    u=np.log(flux/50.)-b*x[ix]
    p=rng.uniform(.4,.7,len(cells))[ix]*np.exp(np.repeat(alpha,len(u)//2)*u-.5*k*u**2)
    a=d.Sample(cells,x,ix,flux,p)
    names,model=d.problem(a,'main')
    v,_,_=model.fit()
    np.testing.assert_allclose(v,[*alpha,k,b*k],atol=1.e-10)
    assert names==['row14','row15','k','b']
    other=d.Sample(cells,x,ix,flux,p*rng.uniform(.3,.9,len(cells))[ix])
    w=d.problem(other,'main')[1].fit()[0]
    np.testing.assert_allclose(v,w,atol=1.e-10)


def test_union_respects_unbounded_ratios():
    x=d.pieces([(0.6,1.4),(-np.inf,-2.),(.8,1.1)])
    assert x['one']==1 and x['zero']==0 and x['pieces']==2
