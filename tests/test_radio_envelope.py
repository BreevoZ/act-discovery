import numpy as np
import pytest
from actx import radio_envelope as e


def test_total_and_implied_variance_against_dense_projector():
    rng=np.random.default_rng(9487)
    par=np.repeat(np.arange(8),[1,2,3,5,9,10,11,18])
    m=rng.integers(1,300,len(par)).astype(float)
    total=rng.normal(size=(len(m),25))
    a=np.eye(8)[par]
    for power in e.POWERS:
        model=e.OriginalMean(par,m,power)
        c=np.column_stack([a,m**power,m**(1.-power)])
        q=np.eye(len(m))-c@np.linalg.pinv(c)
        np.testing.assert_allclose(np.trace(q),model.df)
        x=total/m[:,None]**power
        np.testing.assert_allclose(model.variance(total),np.sum(x*(q@x),axis=0)/model.df)
        for rho in [0.,.15,.4,.85,.9999]:
            v=np.eye(len(m))+rho/(1.-rho)*a@a.T
            np.testing.assert_allclose(q@v@q.T,q,atol=1.e-9)
            # Near rho=1 the common term can be O(10^7). Test relative orthogonality.
            w=v@model.u
            assert np.linalg.norm(q@w)/np.linalg.norm(w)<1.e-11
            np.testing.assert_allclose(q@model.u,0.,atol=1.e-10)
            np.testing.assert_allclose(model.u@v@model.u/m.sum()**2,model.scale(1.,rho)**2)
        w=e.radius(par,m,total,power)
        assert (w['rho']>=0.).all() and (w['width']>=w['zero']).all()
    with pytest.raises(ValueError):
        e.OriginalMean(np.arange(len(par)),m)


def test_membership_of_zero_if_actual_fraction_is_bounded():
    rng=np.random.default_rng(612)
    par=np.repeat(np.arange(10),np.arange(3,13))
    m=rng.integers(1,140,len(par)).astype(float)
    a=e.OriginalMean(par,m,.75)
    x=rng.normal(size=(len(par),8000))
    rho=.4
    g=x+np.sqrt(rho/(1.-rho))*rng.normal(size=(10,x.shape[1]))[par]
    w=(g+a.c[:,None]*2.1)*a.u[:,None]
    ref=w.sum(axis=0)/m.sum()
    se=a.scale(a.variance(w),rho)
    t=(ref-2.1)/se
    assert abs(t.mean())<.035
    assert abs((abs(t)>e.t.isf(.025,a.df)).mean()-.05)<.01
    result=e.radius(par,m,w,.75,.05)
    assert (abs(ref-2.1)>result['width']).mean()<=.05

def test_batch_threshold_matches_scalar_intervals():
    from actx import radio_envelope_calibration as s
    rng=np.random.default_rng(1682)
    parent=np.repeat(np.arange(14),rng.integers(2,7,14))
    m=rng.integers(1,25,len(parent)).astype(float)
    total=rng.normal(size=(15,len(m),10))*np.sqrt(m)[None,:,None]
    obs=s.contrast(total.sum(axis=1)/m.sum())[None,:,:]+(
            np.asarray(s.AMPLITUDE)[:,None,None]*s.c.SIGNAL[None,None,:])
    for p in e.POWERS:
        raw=e.p.dif(np.pad(total,((0,0),(0,0),(1,0))).reshape(-1,11))
        data=raw.reshape(len(total),len(m),-1).transpose(1,0,2).reshape(len(m),-1)
        widths=e.radius(parent,m,data,p,.1)['width'].reshape(len(total),-1)
        check=s.Threshold(parent,m,p,.1)
        flag=check.check(total,obs,np.ones_like(obs,bool))
        np.testing.assert_equal(flag,abs(obs)>widths)
        assert np.any(flag) and not flag.all()
        prior=rng.random(size=obs.shape)>.5
        np.testing.assert_equal(check.check(total,obs,prior),flag&prior)
