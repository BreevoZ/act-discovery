import numpy as np
import pytest
from scipy.special import roots_legendre
from actx.gated import evaluate,chord2
from actx.two_center import evaluate as original


def shell(c,r,at,first=.19,second=.27,finish=.48):
    """Angular quadrature split at every gate and at the outer cap."""
    h=2*np.sin(c)
    if at in (-1,1):
        x0=at*np.sin(c)*np.cos(r)/h
        xt=-at*np.cos(c)*np.sin(r)/h
        s0=4*(np.sin(.5*c)**2+np.cos(c)*np.sin(.5*r)**2)/h**2
        st=-2*np.sin(c)*np.sin(r)/h**2
    else:
        x0,xt=0.,np.sin(r)/h
        s0,st=(2*np.sin(.5*r)/h)**2,0.
    b=np.cos(c)
    breaks=[-1.,1.]
    if abs(st)>1.e-12:
        breaks.append(np.clip((1.-s0)/st,-1.,1.))
    for t,w in [(1.,first),(-1.,second)]:
        if abs(b*st+t*xt)>1.e-11:
            for m in [w,finish]:
                cosphi=(chord2(c,m)-.5/(1+b)-b*s0-t*x0)/(b*st+t*xt)
                breaks.append(np.clip(cosphi,-1.,1.))
    edges=np.unique(np.arccos(breaks))
    nodes,weight=roots_legendre(56)
    width=np.diff(edges)
    phi=(edges[:-1,None]+.5*(1+nodes)*width[:,None]).ravel()
    a=(.5*width[:,None]*weight/np.pi).ravel()
    return s0+st*np.cos(phi),x0+xt*np.cos(phi),phi,a


@pytest.mark.parametrize('axis',[False,True])
@pytest.mark.parametrize('p',[1,2,3])
def test_gate_nulls(p,axis):
    for c in [.003,.24]:
        for at in ([-1,1,0] if axis else [-1,1]):
            count=p if at else 1
            for r in [.58*c,.85*c,1.64*c,2.57*c]:
                s,x,phi,a=shell(c,r,at)
                K=evaluate(s,x,c,.19,.27,p,axis=axis)
                for mode in range(count):
                    assert abs((a*K)@np.cos(mode*phi))<2.e-11


@pytest.mark.parametrize('axis',[False,True])
@pytest.mark.parametrize('p',[1,2,3])
def test_gate_support(p,axis):
    rng=np.random.default_rng(3090)
    c=rng.uniform(.0001,.38,size=1500)
    h=2*np.sin(c)
    s=rng.uniform(size=c.size)
    x=rng.uniform(-1.,1.,size=c.size)*np.sqrt(s-.25*h*h*s*s)
    y=evaluate(s,x,c,None,None,p,axis=axis)
    q=original(s,x*x,h*h,np.cos(c)**2,p=p,axis=axis)
    np.testing.assert_allclose(q,y,atol=3.e-13)
    u=.5/(1+np.cos(c))+np.cos(c)*s
    inside=(u+x<chord2(c,.21))|(u-x<chord2(c,.25))
    outer=u-abs(x)>chord2(c,.48)
    v=evaluate(s,x,c,.21,.25,p,axis=axis)
    np.testing.assert_array_equal(v[inside],0.)
    np.testing.assert_allclose(q[outer],v[outer],atol=3.e-13)
    np.testing.assert_allclose(v,evaluate(s,-x,c,.25,.21,p,axis=axis),atol=2.e-12)
