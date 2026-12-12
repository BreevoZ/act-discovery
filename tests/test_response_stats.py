import numpy as np
from actx.response_stats import Groups,fits,validation,model_geometry,moments


def controls():
    gen=np.random.default_rng(98194)
    block=np.repeat(np.arange(18),61)
    a=gen.integers(0,5,len(block))
    v=gen.normal(size=(len(block),7))
    v[:,:4]+=4*a[:,None]
    v[:,4]+=v[:,0]+.8*v[:,2]-.1*v[:,3]+500.
    v[:,5]+=v[:,1]-.4*v[:,2]
    v[:,6]+=v[:,3]-.2*v[:,0]
    return v,block,a


def center(v,a,ref=None,label=None):
    if ref is None:
        ref,label=v,a
    return v-np.stack([ref[label==j].mean(axis=0) for j in range(5)])[a]


def direct_fit(v,name):
    X=v[:,:-3]
    H=X.T@v[:,-2:]
    d=X.shape[1]
    if name=='free':
        return np.linalg.lstsq(X,v[:,-3],rcond=None)[0]
    h={'both':H,'x':H[:,:1],'q':H[:,1:]}[name]
    q=h.shape[1]
    A=np.block([[X.T@X,h],[h.T,np.zeros((q,q))]])
    return np.linalg.solve(A,np.r_[X.T@v[:,-3],np.zeros(q)])[:d]


def test_stratified_scores_and_constrained_fits():
    v,g,a=controls()
    data=Groups(v,g,a)
    s=data.series()
    u=center(v,a)
    cov=u.T@u/len(u)
    np.testing.assert_allclose(cov,data.cov,atol=1.e-10)
    assert abs(data.scores.sum(axis=0)).max()<1.e-12
    for h in data.blocks:
        q=u[g==h]
        np.testing.assert_allclose((q.T@q-len(q)*cov)/len(u),data.scores[h],atol=1.e-12)
    b=fits(s.cov)
    for j in [0,1,2,10,18]:
        k=g!=j-1
        t=center(v[k],a[k])
        np.testing.assert_allclose(t.T@t/len(t),s.cov[j],atol=2.e-11)
        for key in ['free','x','q','both']:
            np.testing.assert_allclose(direct_fit(t,key),b[key][j],atol=2.e-11)
    free=moments(b['free'],s.cov)
    for name,r in [('both',0.),('partial25',.75),('partial50',.50),('partial75',.25)]:
        z=moments(b[name],s.cov)
        for key in ['cov_x','cov_q']:
            np.testing.assert_allclose(z[key],r*free[key],atol=1.e-12)
        assert (free['gain']>=z['gain']).all()
    assert abs(model_geometry(s)['cosine'])<1.


def test_held_out_risk_deletions():
    v,g,a=controls()
    data=Groups(v,g,a)
    out,coef,both=validation(data,data.blocks%2)
    for j in range(19):
        n=0
        gain=0.
        cov_x=0.
        for k in [0,1]:
            test=(g!=j-1)&(g%2==k)
            train=(g!=j-1)&(g%2!=k)
            u=center(v[train],a[train])
            t=center(v[test],a[test],v[train],a[train])
            w=center(v[test],a[test])
            b=direct_fit(u,'both')
            np.testing.assert_allclose(b,coef[k]['both'][j],atol=1.e-12)
            dt=((t[:,-3])**2-(t[:,-3]-t[:,:-3]@b)**2)
            np.testing.assert_allclose(out[k]['both']['gain'][j],dt.mean(),atol=1.e-12)
            gain+=dt.sum()
            cov_x+=w[:,-2]@(w[:,:-3]@b)
            n+=test.sum()
        np.testing.assert_allclose(both['both']['gain'][j],gain/n,atol=1.e-12)
        np.testing.assert_allclose(both['both']['cov_x'][j],cov_x/n,atol=1.e-12)

