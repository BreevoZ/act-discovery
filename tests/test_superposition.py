import numpy as np
import pandas as pd
from scipy.special import roots_legendre
from actx.aperture import H,radial
from actx.higher_photons import q, MODES
from actx.superposition import integrate,residual_ratio,fit_slopes,folds


def test_offcenter_against_2d():
    d=np.array([.0,.89,.23,1.5])
    phi=np.array([0.,-.97,1.05,.37])
    v=np.array([[.01,.2],[.007,.16],[.01,.45],[.1,.5]])
    flux=np.array([[.2,.3],[.3,.4],[.8,.7],[.9,1.4]])
    s=np.array([.05,.07,.03,.22])
    got,rsp=integrate(d,phi,v,flux,beam=s)
    a,w=roots_legendre(150)
    r,w=H*(1+a)/2,H*w/2
    th=np.arange(512)*2*np.pi/512
    z=r[:,None]*np.exp(1j*th)
    _,u,b=radial(r)
    for i in range(len(d)):
        dist=abs(z-d[i]*np.exp(1j*phi[i]))
        field=sum(f*np.exp(-.5*dist**2/j)/(2*np.pi*j) for f,j in zip(flux[i],v[i]))
        ang=field@np.exp(1j*th[:,None]*MODES)*2*np.pi/len(th)
        np.testing.assert_allclose(got[i],(r*w)@(ang*2*q(r)),atol=1.e-11)
        np.testing.assert_allclose(rsp[i],(r*w*(u+s[i]**2*b))@field.mean(axis=1)*2*np.pi,atol=1.e-11)
    assert np.all(got[0]==0)


def test_very_compact():
    # In the point limit the integral approaches the kernel at the source.
    d=np.array([.63,.45])
    phi=np.array([.8,2.1])
    v=np.full((2,1),1.e-9)
    t,r=integrate(d,phi,v,np.ones_like(v))
    np.testing.assert_allclose(t,2*q(d)*np.exp(1j*phi[:,None]*MODES),atol=1.e-8)
    np.testing.assert_allclose(r,radial(d)[1],atol=1.e-8)


def test_subtract_templates():
    rng=np.random.default_rng(2030)
    x,y,xc,yc=rng.normal(size=(4,8))+1j*rng.normal(size=(4,8))
    rx,ry,uc,vc,bias,real,imag=rng.normal(size=(7,8))
    cat=pd.DataFrame(dict(x=x+xc,y=y+yc,rx=rx+uc,ry=ry+vc))
    cat['A']=abs(cat.x)**2-bias
    cat['B']=cat.x.values.conj()*cat.rx-real-1j*imag
    n,d=residual_ratio(cat,xc,yc,uc,vc)
    np.testing.assert_allclose(n,y*(rx*x.conj()-real-1j*imag))
    np.testing.assert_allclose(d,ry*(abs(x)**2-bias))


def test_geographic_cross_fit():
    df=pd.DataFrame(dict(block=np.arange(100),RA_XFIT=np.arange(100)*3.,DEC_XFIT=0.))
    df.loc[1,'RA_XFIT']=.08
    f,tr=folds(df)
    assert not tr[f[0],1] and not tr[f[1],0]
    assert not tr[f,np.arange(len(f))].any()
    xp=np.ones((100,4))+1j
    t=fit_slopes(3*xp,xp,np.ones(len(f)),f,tr)
    np.testing.assert_allclose(t,3.)
