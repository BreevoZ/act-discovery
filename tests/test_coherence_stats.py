import numpy as np
from actx import coherence_stats as s


def sample(seed,delta=0.,offset=0):
    rng=np.random.default_rng(seed)
    ncell,m=27,36
    x=rng.normal(size=(ncell,m,4))
    x[:,:,1]+=1.3*x[:,:,0]
    near=x@np.array([1.,2.,-.45,.33])+rng.normal(size=(ncell,m))
    g=rng.normal(size=(ncell,1))
    y=x@np.array([.3,.2,.1,-.4])+delta*near+g*x[:,:,3]+rng.normal(size=(ncell,m))
    x=np.concatenate([x,near[:,:,None],y[:,:,None]],axis=2)
    x=x-x.mean(axis=1,keepdims=True)
    return s.View(np.arange(ncell)+offset,np.full(ncell,m),x.transpose(0,2,1)@x),x.reshape(-1,6)


def test_direct_fit_and_localized_derivative():
    a,x=sample(872,.32)
    e=s.estimate(a)
    beta=np.linalg.lstsq(x[:,:-1],x[:,-1],rcond=None)[0]
    np.testing.assert_allclose(e.value[0],beta[-1],atol=1.e-12)
    near=x[:,-2]
    np.testing.assert_allclose(near@x[:,-1]/(near@near),s.estimate(
                   s.View(a.block,a.n,a.scatter[:,-2:,-2:])).value[0])
    u=np.zeros(len(a.n))
    u[3]=1.e-5
    diff=(s.estimate(a.weights(1.+u)).value-s.estimate(a.weights(1.-u)).value)/2.e-5
    np.testing.assert_allclose(e.score[3],diff,atol=1.e-8)
    keep=np.repeat(a.block!=3,len(x)//len(a.n))
    np.testing.assert_allclose(e.deleted[3,0],np.linalg.lstsq(
                                     x[keep,:-1],x[keep,-1],rcond=None)[0][-1])
    r=x[:,-2:]-x[:,:-2]@np.linalg.lstsq(x[:,:-2],x[:,-2:],rcond=None)[0]
    np.testing.assert_allclose(s.null_scores(a),(r[:,0]*r[:,1]).reshape(len(a.n),-1).sum(axis=1))


def test_held_out_and_shared_cell_derivative():
    a,x=sample(118,.45)
    b,y=sample(378,.4,19)
    est=s.transfer(a,b)
    def loss(j):
        beta=np.linalg.lstsq(x[:,:j],x[:,-1],rcond=None)[0]
        return y[:,-1]-y[:,:j]@beta
    r,q=loss(-2),loss(-1)
    inc=r-q
    np.testing.assert_allclose(est.value,[1.-(q@q)/(r@r),(r@r-q@q)/(y[:,-1]@y[:,-1]),
                                           r@inc/(inc@inc)],atol=2.e-12)
    for h in [0,19,39]:
        f=lambda t:s.transfer(a.weights(1.+t*(a.block==h)),b.weights(1.+t*(b.block==h))).value
        np.testing.assert_allclose((f(1.e-5)-f(-1.e-5))/2.e-5,est.score[h],atol=3.e-8)
        np.testing.assert_allclose(est.deleted[h],f(-1.),atol=2.e-12)


def test_additive_signal_and_exact_shift():
    a,x=sample(138,0.)
    b,y=sample(138,.78)
    naive=x[:,-2]@x[:,-1]/(x[:,-2]@x[:,-2])
    q=s.estimate(a)
    assert naive>.10 and abs(q.value[0])<.07
    r=s.estimate(b)
    np.testing.assert_allclose(r.value[0]-q.value[0],.78,atol=1.e-12)
    np.testing.assert_allclose(r.score[:,0],q.score[:,0],atol=1.e-12)
    np.testing.assert_allclose(r.deleted[:,0]-q.deleted[:,0],.78,atol=1.e-12)
