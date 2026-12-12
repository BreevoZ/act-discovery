import numpy as np
import pytest
from actx.two_center import expansion,evaluate,kernel,p1,shell,flat,plane_nodes
from scipy.special import roots_legendre


def test_algebra_and_support():
    rng=np.random.default_rng(784)
    s=rng.random(1000)
    for H in [.00091,.42,1.1]:
        h=2*np.sin(H/2)
        x2=s*(1-s*h*h/4)*rng.random(len(s))
        for q in [2,5,7]:
            np.testing.assert_allclose(evaluate(s,x2,h*h,.23,1,q),p1(s,x2,h*h,.23,q),atol=2.e-14)
    for p in range(1,6):
        assert abs(flat(0.,0.,p=p)-1)<1.e-13
        assert flat(.5,1.,p=p)==0.
    with pytest.raises(ValueError):
        expansion(2,3)


def test_circle_null_at_both_centers():
    # Include realistic arcminute and purposely very large angular scales.
    x,w=roots_legendre(96)
    for c,H in [(1.5e-3,1.5e-3),(.36,.27),(.54,.72)]:
        radius=np.linspace(.03,c/H+.95,19)[:,None]*H
        # Resolve only the part of each circle in the cap. Uniform azimuth
        # sampling converges slowly when high derivatives meet the boundary.
        limit=(2*np.sin(c/2)**2+2*np.cos(c)*np.sin(radius/2)**2-2*np.sin(H/2)**2)
        cap=np.arccos(np.clip(limit/(np.sin(c)*np.sin(radius)),-1.,1.))
        phi=np.pi+cap*x
        for p in [1,2,3,4]:
            for side in [-1,1]:
                k=shell(c,H,radius,phi,side,p=p)
                v=np.stack([(k*np.exp(1j*j*phi)*cap/(2*np.pi))@w for j in range(p+1)],axis=1)
                np.testing.assert_allclose(v[:,:p],0.,atol=1.e-12)
                assert abs(v[:,p]).max()>1.e-9


def test_tangent_limit():
    x,y,w=plane_nodes(12,32)
    r=np.hypot(x,y)
    phi=np.arctan2(y,x)
    H=1.e-6
    for p in range(1,5):
        k=flat(x,y,.9,p)
        np.testing.assert_allclose(k,kernel(r*H,phi,.9*H,H,p),atol=1.e-11)
        np.testing.assert_allclose((w*k).sum(),0.,atol=1.e-13)
        assert (w*k*np.exp(-.5*(y/.09)**2)).sum()>0.


def test_response_to_narrow_spine():
    c=.37
    r=np.linspace(0.,.999*c,80)
    for p in [1,2,3]:
        q=2*p+3
        expected=(np.cos(r)**2-(np.sin(r)/np.tan(c))**2)**p*(1-(np.sin(r/2)/np.sin(c/2))**2)**q
        np.testing.assert_allclose(kernel(r,0.,c,c,p),expected,atol=2.e-13)


@pytest.mark.parametrize('c,H',[(.002,.004),(.59,.77)])
def test_three_center_null(c,H):
    t=np.arange(128)[None,:]*np.pi/64
    r=H*np.linspace(0.,.999,24)[:,None]
    x,w=roots_legendre(128)
    radius=H*np.linspace(.01,c/H+.9,22)[:,None]
    limit=(2*np.sin(c/2)**2+2*np.cos(c)*np.sin(radius/2)**2-2*np.sin(H/2)**2)
    cap=np.arccos(np.clip(limit/(np.sin(c)*np.sin(radius)),-1.,1.))
    phi=np.pi+cap*x
    for p in [1,2,3]:
        k=kernel(r,t,c,H,p=p,axis=True)
        np.testing.assert_allclose(k.mean(axis=1),0.,atol=1.e-13)
        for side in [-1,1]:
            u=shell(c,H,radius,phi,side,p=p,axis=True)
            for j in range(p):
                np.testing.assert_allclose((u*np.exp(1j*j*phi)*cap/(2*np.pi))@w,0.,atol=1.e-13)
        ref=kernel(r,0.,c,H,p=p)
        np.testing.assert_allclose(k[:,0],(ref*(np.sin(r)/(2*np.sin(H/2)))**2).ravel(),atol=2.e-13)
