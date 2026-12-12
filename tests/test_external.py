import numpy as np
from scipy.stats import t
from actx.response_stats import Groups
from actx.external_stats import observed,attenuate,terms,NAMES


def test_frozen_standardization_and_test_scores():
    rng=np.random.default_rng(3982)
    n=1200
    g=np.repeat(np.arange(30),40)
    h=rng.integers(5,size=n)
    v=rng.normal(size=(n,5))+h[:,None]
    v[:,4]+=.2*v[:,1]+.3*v[:,2]
    t0=Groups(v,g,h)
    b=rng.normal(size=(13,len(NAMES),4))
    means,s,sd=observed(t0,b)
    u=v-np.stack([v[h==i].mean(axis=0) for i in range(5)])[h]
    pred=u[:,:-1]@b[0].T
    np.testing.assert_allclose(sd[0],pred.std(axis=0))
    np.testing.assert_allclose(means[0],(pred/pred.std(axis=0)).T@u[:,-1]/n)
    # Perturb each group before refitting all stratum means and score SDs.
    def perturb(w):
        x=v-np.stack([np.average(v[h==i],weights=w[h==i],axis=0) for i in range(5)])[h]
        p=x[:,:-1]@b[0].T
        st=np.sqrt(np.average(p**2,weights=w,axis=0))
        return np.average(x[:,-1,None]*p,weights=w,axis=0)/st
    eps=1.e-4
    for j in range(len(t0.blocks)):
        dx=eps*(g==j)
        deriv=(perturb(1+dx)-perturb(1-dx))/(2*eps)
        np.testing.assert_allclose(s[j],deriv,atol=2.e-10)
    r=terms(t0,b)
    z=attenuate(t0,b,1.)
    m=NAMES.index('M')
    np.testing.assert_allclose(z['minus_se'],r[0]['M_se'])
    np.testing.assert_allclose(z['minus_value'],means[0,m]-means[0,0])
    p=max(t.sf(z[k+'_value']/z[k+'_se'],t0.G-1) for k in ['plus','minus'])
    np.testing.assert_allclose(z['p'],p)

