import numpy as np
import pandas as pd
from actx.tracer_sky import neighbors,window,split_weights,halves,moments,CUTS
from actx.conditional_counts import angular
from actx.tracer_response import sky,coupling,characterize


def test_spherical_split_counts():
    rng=np.random.default_rng(8009)
    x=rng.uniform(-.4,.4,600)
    y=rng.uniform(-.4,.4,600)
    u=rng.uniform(.8,1.1,600)
    w=rng.uniform(.2,1.8,600)
    z0=np.array([.83,.91,.97,1.07])
    tie=z0[:,None]+(1.+z0[:,None])*CUTS
    u[:tie.size]=tie.ravel()
    u[tie.size:2*tie.size]=(2.*z0[:,None]-tie).ravel()
    s=pd.DataFrame(dict(ra=x%360.,dec=y,z=u,region=1))
    a=np.array([.05,359.95])
    d=np.array([.07,.2])
    h=pd.DataFrame(dict(ra=np.repeat(a,4),dec=np.repeat(d,4),region=1,z=np.tile(z0,2)))
    m=split_weights(u,w,z0,rng)
    B=halves(window(neighbors(a,d,s,30.),[8.,30.]),m)
    t=angular(h,s,w[:,None],angles=np.array([8.,30.]),cuts=CUTS)
    v=t[:,1,:,:,0].sum(axis=2)[:,[1,3]].reshape(2,4,2)
    np.testing.assert_allclose(B.sum(axis=-1),np.repeat(v[...,None],16,axis=-1),atol=1.e-12)
    assert B.min()>=0.


def test_centered_products_and_common_support():
    rng=np.random.default_rng(2092)
    x=rng.uniform(0.,1.,(110,2,2,3,2))
    y=rng.uniform(0.,1.,x.shape)
    x[:40,0,:,:,1]=0.
    y[-10:,1,:,:,0]=0.
    h=moments(x,y)
    np.testing.assert_equal(h[0,:,0],70)
    np.testing.assert_equal(h[1,:,0],100)
    z=x[40:,0,:,1]
    p=y[40:,0,:,1]
    C=np.cov(np.c_[z[:,0]/z.sum(axis=1),p[:,0]/p.sum(axis=1)].T,ddof=0)
    np.testing.assert_allclose(h[0,1,1:4],[C[0,1],(C[0,3]+C[1,2])/2.,C[2,3]])


def test_sky_derivative_and_coupling():
    rng=np.random.default_rng(421)
    v=rng.uniform(0.,1.,(50,3,8,7))
    v[...,0]*=90.
    n=rng.uniform(.2,2.,(50,3))
    K,S,w=sky(v,n)
    k=7
    h=1.e-4
    delta=n*(np.arange(50)[:,None]==k)
    plus=sky(v,n+h*delta)[0]
    minus=sky(v,n-h*delta)[0]
    np.testing.assert_allclose((plus-minus)/(.0002),S[k],atol=1.e-9)
    np.testing.assert_allclose(S.sum(axis=0),0.,atol=1.e-10)
    D=np.array([2.,1.])
    T=rng.normal(size=(50,2))
    ratios=characterize(np.array([4.,2.,1.,6.,2.,3.]),S)
    assert ratios['red_ratio']==2 and ratios['elg_ratio']==2 and ratios['rho']==1.
    for row in coupling([4.,2.,1.],S,D,T):
        assert row['moment']==0. and row['p']==1.
    for i,row in enumerate(coupling(K,S,D,T)):
        def residual(step):
            a,b=(K+step*S)[...,i:i+2].T
            x,y=(D+step*T).T
            return b*x-a*y
        deriv=(residual(h)-residual(-h))/(2.*h)
        np.testing.assert_allclose(np.sqrt((deriv@deriv)*50./49.),row['se'],atol=1.e-9)
