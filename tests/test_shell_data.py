import numpy as np
import pandas as pd
from actx import shell_sky as ss, velocity_proxy

d=ss.d


def catalog(n,rng):
    return pd.DataFrame(dict(ra=rng.uniform(19.,25.,n),dec=rng.uniform(-4.,1.,n),
                  chi=rng.uniform(1290.,1650.,n),kind=rng.integers(1,5,n),strict=rng.random(n)<.6))


def test_full_reduction():
    rng=np.random.default_rng(1958)
    t=catalog(267,rng)
    x=d.k.coords(t)
    ref=[catalog(613,rng),catalog(486,rng)]
    pairs=[(d.k.coords(a),a.kind.values) for a in ref]
    old=rng.normal(size=len(t))
    mat,info=d.optical(t,old,pairs,155)
    u=[]
    for row in x:
        w,odd,even=d.k.reference(row,*pairs[0])
        u.append(np.sum((w.T@odd)*d.weights('primary')))
    q,extra=velocity_proxy.projection(t,np.array(u)[:,None])
    q=q[:,0]
    np.testing.assert_allclose(u,mat@d.vector('cross_raw'),atol=1.e-12)
    np.testing.assert_allclose(q*extra['rms'][0],mat@d.vector('cross','primary'),atol=1.e-12)
    # Independent direct prediction with arbitrary target gradients added.
    y=rng.normal(size=(len(t),len(d.FIELDS)*len(d.RADII)))
    y[:,0]=.027*q+3.*t.ra-2.*t.dec+np.floor(t.chi/50.)+t.kind
    named=[(v,a,{9:np.arange(len(v))}) for v,a in pairs]
    a=d.region(9,np.arange(len(t)),t,old,named,y,155)
    b,n,obs=ss.reduce(d.stack([a]))
    assert b[0]==9
    assert n[0,0,ss.B]==len(t)
    np.testing.assert_allclose(obs[0,0,ss.B,0,0]/len(t),.027,atol=1.e-12)
    k=t.strict.to_numpy()
    np.testing.assert_allclose(obs[0,1,ss.B,:-1].ravel(),q[k]@y[k],atol=1.e-9)
    coeff,_=ss.coefficients(a['gram'][0],len(t))
    prox=mat@coeff
    for name,keys in ss.PARTIAL.items():
        j=ss.LABELS.index(name)
        for key in keys:
            np.testing.assert_allclose(prox[:,j]@prox[:,ss.LABELS.index(key)],0.,atol=1.e-10)


def test_pooling():
    rng=np.random.default_rng(51833)
    def entries(block):
        n=rng.integers(25,100,size=(len(block),3))
        x=rng.normal(size=(len(n),3,4,2))*n[:,:,None,None]
        return np.array(block),n,x
    inputs=[entries(np.arange(11)),entries(np.arange(7,23))]
    b,n,x=ss.pool(inputs)
    y,sc=ss.stats(n,x)
    for j in b:
        np.testing.assert_allclose(n[j],sum(u[k==j].sum(axis=0) for k,u,v in inputs))
        np.testing.assert_allclose(x[j],sum(v[k==j].sum(axis=0) for k,u,v in inputs))
    assert len(b)==23
    for j in range(3):
        dx=x[:,j]-n[:,j,None,None]*y[j]
        np.testing.assert_allclose(sc[:,j],dx/n[:,j].sum(),atol=1.e-13)
