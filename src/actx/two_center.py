"""Exact compact spherical aperture nulls for two prescribed centers.

See research/two_centers.md for the integration-by-parts argument. The kernels
are even about the pair plane. All angles passed to this module are radians.
"""
from functools import lru_cache
from math import comb,factorial,prod
import numpy as np
from scipy.special import roots_legendre


@lru_cache(maxsize=48)
def expansion(p,q):
    """Terms from the Taylor coefficients of w^(2p-1/2) (1-s)^q in x and s.

    w(x+dx,s+ds) = w - 2x dx - dx² + Z ds - h² ds²/4.
    The returned list never requires negative powers, even on the pair axis.
    """
    if not isinstance(p,int) or p<1 or not isinstance(q,int) or q<2*p:
        raise ValueError('Require positive integer p and integer q >= 2p')
    power=2*p-.5
    falling=[prod(power-i for i in range(j)) for j in range(2*p+1)]
    terms=[]
    for a in range(p+1):
        dx,ds=2*a,2*(p-a)
        base=comb(p,a)*(-1)**a*factorial(dx)*factorial(ds)/falling[2*p]
        for j in range(a+1):
            i=dx-2*j
            for l in range(ds//2+1):
                for n in range(ds-2*l+1):
                    k=ds-2*l-n
                    count=i+j+k+l
                    value=base*falling[count]*comb(q,n)*(-1)**(j+l+n)*(-2)**i/4**l
                    value/=factorial(i)*factorial(j)*factorial(k)*factorial(l)
                    terms.append((value,a,i//2,k,l,q-n,2*p-count))
    return terms


@lru_cache(maxsize=48)
def directional_expansion(p,q):
    """Expansion after differentiating an odd potential along constant midpoint radius."""
    if not isinstance(p,int) or p<1 or not isinstance(q,int) or q<2*p:
        raise ValueError('Require positive integer p and integer q >= 2p')
    const=prod(2*p-.5-j for j in range(2*p))
    values={}
    # x² w^(2p-1/2) minus w^(2p+1/2)/(4p+1). t counts derivatives of the x².
    for degree,shift,mult in [(2,0,1.),(0,1,-1./(4*p+1))]:
        power=2*p-.5+shift
        fall=[prod(power-i for i in range(j)) for j in range(2*p+1)]
        for a in range(p+1):
            dx,ds=2*a,2*(p-a)
            base=mult*comb(p,a)*(-1)**a*factorial(dx)*factorial(ds)/const
            for t in range(min(degree,dx)+1):
                for j in range((dx-t)//2+1):
                    i=dx-t-2*j
                    for l in range(ds//2+1):
                        for n in range(ds-2*l+1):
                            k=ds-2*l-n
                            count=i+j+k+l
                            term=base*fall[count]*comb(q,n)*comb(degree,t)*(-1)**(j+l+n)*(-2)**i/4**l
                            term/=factorial(i)*factorial(j)*factorial(k)*factorial(l)
                            key=(a,(i+degree-t)//2,k,l,q-n,2*p+shift-count)
                            values[key]=values.get(key,0.)+term
    return [(value,*key) for key,value in values.items() if value!=0]


def evaluate(s,x2,h2,kappa,p=1,q=None,axis=False):
    """K in scaled coordinates s, x², h² and kappa. Output normalized to K(0)=1.

    s = (sin(r/2)/sin(H/2))²; x = sin(r) cos(phi)/h; h=2 sin(H/2).
    For flat-sky calculations set h²=0 and use kappa=(H/(2c))².
    """
    if q is None:
        q=2*p+3
    s,x2,h2,kappa=map(np.asarray,(s,x2,h2,kappa))
    # Clip outside the support before polynomial evaluation to avoid overflow
    # or nonzero extensions when q==2p.
    u=np.clip(s,0.,1.)
    z=1-h2*u/2
    w=np.maximum(0.,u-h2*u**2/4-x2)
    g=1-u
    out=0.
    terms=directional_expansion(p,q) if axis else expansion(p,q)
    for val,a,i,k,l,m,n in terms:
        out=out+val*kappa**a*x2**i*z**k*h2**l*g**m*w**n
    return np.where((s>=0.)&(s<1.),out,0.)


def kernel(r,phi,c,H,p=1,q=None,axis=False):
    """Spherical filter in angular polar coordinates relative to the midpoint."""
    h=2*np.sin(H/2)
    s=(2*np.sin(r/2)/h)**2
    return evaluate(s,(np.sin(r)*np.cos(phi)/h)**2,h**2,(h/(2*np.tan(c)))**2,p,q,axis)


def flat(x,y,half=1.,p=1,q=None,axis=False):
    """Flat-sky limit in aperture units, with endpoints at ±half."""
    return evaluate(x*x+y*y,x*x,0.,.25/np.asarray(half)**2,p,q,axis)


def p1(s,x2,h2,kappa,q=5):
    """Independent compact expression for p=1, including curvature."""
    z=1-h2*s/2
    w=s-x2-h2*s*s/4
    b=1-s
    v=(z**2+4*kappa*(w-x2)-h2*w)*b**2-4*w*z*q*b+4*w**2*q*(q-1)/3
    return np.where(s<1,v*b**(q-2),0.)


def circles(c,H,radial,angle,side=1):
    """Points on true spherical circles about either endpoint, returned as s,x².

    side is ±1. Azimuth zero points away from the midpoint on the pair's great circle.
    """
    s,t=np.sin(c),np.cos(c)
    h=2*np.sin(H/2)
    u,v=np.sin(radial),np.cos(radial)
    x=side*(s*v+t*u*np.cos(angle))
    # 1 - cos(c) cos(r) computed without catastrophic cancellation.
    ds=2*np.sin(c/2)**2+2*t*np.sin(radial/2)**2+s*u*np.cos(angle)
    return 2*ds/h**2,(x/h)**2


def shell(c,H,radial,angle,side=1,p=1,q=None,axis=False):
    s,x2=circles(c,H,radial,angle,side)
    h=2*np.sin(H/2)
    return evaluate(s,x2,h*h,(h/(2*np.tan(c)))**2,p,q,axis)


@lru_cache(maxsize=8)
def nodes(nr=64,na=128):
    """An equal-solid-angle radial coordinate and periodic azimuth on a cap."""
    t,w=roots_legendre(nr)
    s=.5*(1+t[:,None])
    phi=np.arange(na)[None,:]*2*np.pi/na
    area=w[:,None]*np.pi/(2*na) # dOmega/h² = ds dphi/2
    return s,phi,area


def plane_nodes(nr=64,na=128):
    s,phi,area=nodes(nr,na)
    return np.sqrt(s)*np.cos(phi),np.sqrt(s)*np.sin(phi),area
