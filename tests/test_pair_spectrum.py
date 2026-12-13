import numpy as np
import pytest
from actx import pair_spectrum as s


def mock(seed=99230):
    rng=np.random.default_rng(seed)
    n=240
    rows=28
    dec=rng.choice(np.array([-16.,-8.,0.,8.,16.]),rows)
    loc=rng.integers(0,43200//n,size=rows)*n
    coeff=rng.normal(size=(rows,2,s.NB,5,10))
    gram=coeff@np.swapaxes(coeff,-1,-2)
    cal=dict(x=loc,n=n,dec=dec,weight=rng.uniform(.1,.8,rows),power=gram)
    b=np.array([13004,14000,14012,15037,16005,16028,17001])
    lat=rng.uniform(-17.,17.,len(b))
    w=rng.uniform(.1,2.,(len(b),2,s.NB+1))
    return cal,b,lat,w


def test_train():
    cal,b,lat,w=mock()
    v=s.S-s.Y
    def predict(w):
        fit=s.prepare(cal,b,lat,'toy',60.)
        m=s.model(fit,0,w[:,None]).sum(axis=(0,1))
        return fit,s.gain(m,v)
    p,g=predict(w)
    np.testing.assert_array_equal(p.weights>0.,p.dist>=60.)
    u,t=s.train_influence(p,w,v,g)
    eps=1.e-6
    for j in range(len(t)):
        a=cal['weight'][j]
        cal['weight'][j]=a*(1.+eps)
        h=predict(w)[1]
        cal['weight'][j]=a*(1.-eps)
        low=predict(w)[1]
        cal['weight'][j]=a
        assert abs((h-low)/(2*eps)-t[j])<1.e-9
    for j in range(len(w)):
        q=w.copy()
        q[j]=w[j]*(1.+eps)
        high=predict(q)[1]
        q[j]=w[j]*(1.-eps)
        low=predict(q)[1]
        assert abs((high-low)/(2*eps)-u[j])<1.e-9


def test_flat_noise_and_known_transfer():
    cal,b,lat,w=mock()
    ratio=-.181
    x=np.eye(5)
    x[4]=s.Y+ratio*s.T+1.5*s.S
    gram=x@x.T
    for j,dec in enumerate(cal['dec']):
        c=s.density(cal['n'],dec)/np.cos(np.deg2rad(dec))
        cal['power'][j]=c[:,:,None,None]*gram
    r=s.prepare(cal,b,lat,'toy',20.)
    pred=s.model(r,0,w[:,None]).sum(axis=(0,1))
    norm=(w[:,:,:-1].sum(axis=(1,2))/r.pixel).sum()
    np.testing.assert_allclose(pred,gram*norm)
    output=s.summary(pred,s.S-s.Y)
    np.testing.assert_allclose(output['gain'],ratio)
    np.testing.assert_allclose(output['sd_res'],1.5*np.sqrt(norm))
    for result in s.train_influence(r,w,s.S-s.Y,ratio):
        np.testing.assert_allclose(result,0.,atol=2.e-13)
    with pytest.raises(ValueError):
        s.prepare(cal,b,lat,'toy',190.)


def test_gaussian_injected_signal():
    rng=np.random.default_rng(452)
    n=240
    dec=10.
    w=np.ones((n,n))
    factors=[]
    for k in range(8):
        v=rng.normal(size=(5,n,n))
        v[4]=v[1]-.23*v[2]+.2*v[4]
        factors.append(s.cov.spectra(v,w,dec))
    m=np.mean(factors,axis=0).sum(axis=(0,1))
    g=s.gain(m,s.S-s.Y)
    assert abs(g+.23)<.003
    x=rng.normal(size=(5000,5))
    x[:,4]=x[:,1]-.23*x[:,2]+.2*x[:,4]+.77
    y=x@(s.S-s.Y-g*s.T)
    assert abs(y.mean()-.77)<.01 and abs(y.std()-.2)<.01


def test_prediction_with_temperature_source():
    from actx import pair_spectrum_simulation as m
    rng=np.random.default_rng(79)
    x=m.template(rng,m.chart(12),-4.)
    temp,model,resid=m.factors(m.N,-4.)
    b,v=m.expectation(x,np.ones_like(temp),model*0.-.15,resid*0.+.3,-4.)
    np.testing.assert_allclose(v,[[1.,-.15],[-.15,.1125]],atol=1.e-10)
    assert 0.<b.sum()<=1.
