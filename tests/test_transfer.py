import numpy as np
import pandas as pd
from actx.transfer_score import moments,summary,pair_risk,build,check,sky_blocks
from actx.transfer_validate import Perturbation,finite
from actx.tomo_fit import calibrate


def test_moments_perfect_fit():
    x=np.arange(8.)
    h=moments(x,x).mean(axis=0)
    np.testing.assert_allclose(summary(h)[:8],[3.5,3.5,0.,1.,1.,1.,1.,1.])
    h=moments(x,-x).mean(axis=0)
    np.testing.assert_allclose(summary(h)[:8],[3.5,-3.5,-7.,-3.,-1.,-1.,-3.,-1.])


def test_forecast_refits():
    rng=np.random.default_rng(502)
    n=1100
    q=pd.DataFrame(dict(ra=3.+rng.integers(0,60,n)*6.,dec=3.,source=1,Ngal=rng.integers(6,8,n),
                        z=rng.choice([.904,.906,.908],n),logM=rng.normal(size=n),bcg=rng.normal(11.4,.2,n)))
    x=rng.normal(size=(n,3))
    y=x@np.array([2.,3.,-.5])+rng.normal(size=n)
    X=rng.normal(size=(n,3))
    Y=X@np.array([2.,3.,-.5])+rng.normal(size=n)
    cal=calibrate(sky_blocks(q.ra.values,q.dec.values),X,Y)
    d=build(q,'logM',retain=True)
    f=pair_risk(cal,d,q,x,y)
    check(cal,d,q,x,y,f)
    r=Perturbation(cal,q,x,y)
    finite('toy',f,r)
    assert f.values[3]>.82
    h=0
    ok=sky_blocks(q.ra.values,q.dec.values)!=f.blocks[h]
    q0=q[ok].reset_index(drop=True)
    b=build(q0,'logM',retain=True)
    c=calibrate(sky_blocks(q0.ra.values,q0.dec.values),X[ok],Y[ok])
    g=pair_risk(c,b,q0,x[ok],y[ok])
    np.testing.assert_allclose(g.values,r([f.blocks[h]],-1.),atol=1.e-11)



def test_area_gain_and_derivatives():
    from actx.transfer_area import risk
    rng=np.random.default_rng(203)
    b=np.repeat(15000+np.arange(56),23)
    x=rng.normal(size=(len(b),3))
    y=x@np.array([-1.,0.,2.])
    cal=calibrate(b,x,y)
    f=risk(cal,b[:990],x[:990],y[:990]+rng.normal(size=990),verify=True)
    assert .7<f.values[0]<.9
    np.testing.assert_allclose(f.scores.sum(axis=0),0.,atol=1.e-11)



def test_split_calibration():
    from actx.transfer_refits import split_beta,training_uncertainty,estimates
    rng=np.random.default_rng(477)
    b=np.repeat(15000+np.arange(60),50)
    X=rng.normal(size=(len(b),3))
    y=X@np.array([-3.,10.,1.])
    c=calibrate(b,X,y)
    train=c.train.astype(float)
    w=rng.integers(0,2,size=(90,1,len(c.blocks)))
    x,z=split_beta(c,train,w)
    np.testing.assert_allclose(x,z,atol=1.e-11)
    np.testing.assert_allclose(x[0],c.beta,atol=1.e-11)
    V=training_uncertainty(c.delta,train,c.blocks)
    item=np.repeat(np.eye(3)[None,:,:],12,axis=0)
    v=estimates(item,c.beta,(c.beta**2).sum(),len(y),c.beta,V,x,z)
    np.testing.assert_allclose(v[[0,1,2,6,7,9,10]],1.,atol=1.e-12)
    np.testing.assert_allclose(v[[5,8]],0.,atol=1.e-12)

