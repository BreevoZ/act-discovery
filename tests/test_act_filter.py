import numpy as np
from actx import act_filter as f


def test_exact_curve_and_constraints():
    r=np.random.default_rng(117)
    x=r.normal(size=(7,23,5))
    cov=x.swapaxes(1,2)@x
    a,q,d,m=f.profile(cov)
    for s in [-3.,-.1,0.,.4,3.2]:
        w=a[:,:,0]+s*a[:,:,1]
        np.testing.assert_allclose(w[:,:2],np.tile([1.,s],(7,1)))
        np.testing.assert_allclose(np.einsum('ni,nij,nj->n',w,cov,w),m+q[:,1,1]*(d-s)**2)
        np.testing.assert_allclose((cov@w[:,:,None])[:,2:,0],0.,atol=1.e-11)


def test_delete_and_variable_slopes():
    rng=np.random.default_rng(117007)
    n=250
    fit=rng.uniform(size=(n,4))>.5
    fit[:,0]=True
    test=rng.uniform(size=(n,4))>.6
    test[:,-1]=True
    x=rng.normal(size=(n,4,8))
    d=rng.normal(size=(n,4,3))
    ra=360.*rng.random(n)
    data=f.Data(ra,fit,test,x,d,np.ones(n,bool),np.ones(n,bool))
    tab,fold,q,*_=f.estimate(data)
    lab=np.arange(n)%9
    idx,lost,vals=f.deletions(tab,fold,q,lab)
    for i,k in enumerate(idx):
        g=lab!=k
        sub=f.Data(*(v[g] for v in vars(data).values()))
        p=f.estimate(sub)[3]
        assert lost[i]==(~g).sum()
        np.testing.assert_allclose(np.exp(vals[i]),f.ratios(p),rtol=1.e-10)
