"""Flat ΛCDM, pressureless growth, and linear redshift-space multipoles in h units."""
from functools import lru_cache
import numpy as np
from scipy.special import hyp2f1,spherical_jn
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_simpson
from scipy.fft import fht,fhtoffset
from .fetch import raw

H=.6736
MATTER=(.02237+.12+.0006442)/H**2
C=2997.92458
BIAS=np.array([2.,1.2])


def hubble(z):
    return np.sqrt(1.+MATTER*((1.+z)**3-1.))


def growth(z):
    """Growing solution normalized at z=1 and its logarithmic derivative w.r.t. a."""
    a=1./(1.+np.asarray(z))
    ratio=(MATTER-1.)/MATTER
    x=ratio*a**3
    g=hyp2f1(1./3.,1.,11./6.,x)
    ref=.5*hyp2f1(1./3.,1.,11./6.,ratio/8.)
    f=1.+6./11.*x*hyp2f1(4./3.,2.,17./6.,x)/g
    return a*g/ref,f


@lru_cache(maxsize=1)
def radial():
    z=np.linspace(0.,3.,15001)
    return CubicSpline(z,cumulative_simpson(C/hubble(z),x=z,initial=0.),extrapolate=False)


def position(t):
    z=np.expm1(t)
    D,f=growth(z)
    return radial()(z),D,f


@lru_cache(maxsize=1)
def spectrum():
    k,p=np.loadtxt(raw('cosm000')).T
    if len(k)!=7328 or not ((p>0.).all() and (np.diff(k)>0.).all()):
        raise ValueError('Unexpected input power table')
    return CubicSpline(np.log(k),np.log(p),extrapolate=False)


def power(k):
    """Interpolate the published z=1 spectrum, in (Mpc/h)^3."""
    return np.exp(spectrum()(np.log(k)))


def variance(radius=8.):
    k=np.geomspace(3.e-7,60.,65536)
    return np.trapezoid(power(k)*k**2*(3.*spherical_jn(1,k*radius)/(k*radius))**2,k)/(2.*np.pi**2)


@lru_cache(maxsize=12)
def hankel(sigma,order,n=32768):
    """Coefficient including i^order. scipy.fft.fht uses the measure r dk."""
    k=np.geomspace(3.e-7,50.,n)
    dln=np.log(k[1]/k[0])
    shift=fhtoffset(dln,order+.5)
    r=np.exp(shift)/k[::-1]
    data=power(k)*np.exp(-.5*(sigma*k)**2)*k**1.5
    out=fht(data,dln,mu=order+.5,offset=shift)
    xi=(-1.)**(order//2)*np.sqrt(.5*np.pi)*out/(r**1.5*2.*np.pi**2)
    ok=(r>.03)&(r<1.e4)
    return CubicSpline(r[ok],xi[ok],extrapolate=False)


def integral(s,sigma,order,dk=1.e-4):
    """Separate direct quadrature for testing the log Hankel transform."""
    k=np.arange(dk*.5,12./sigma,dk)
    p=k*k*power(k)*np.exp(-.5*(sigma*k)**2)
    return (-1.)**(order//2)*np.array([np.sum(p*spherical_jn(order,k*r)) for r in s])*dk/(2.*np.pi**2)


def geometry(theta,midpoint,gap):
    """True comoving end-point distances with the angle bisector as line of sight."""
    a,u,f=position(midpoint-.5*gap)
    b,v,g=position(midpoint+.5*gap)
    ang=np.asarray(theta).reshape(-1,1)*.5
    s2=((a+b)*np.sin(ang))**2
    p2=((a-b)*np.cos(ang))**2
    s=np.sqrt(s2+p2)
    return s,p2/(p2+s2),u*v,f,g


def basis(s,mu2,growth_product,sigma):
    """Spatial kernels for b_i b_j, (b_i f_j + b_j f_i), f_i f_j."""
    u=growth_product*hankel(sigma,0)(s)
    v=growth_product*hankel(sigma,2)(s)*(.5*(3.*mu2-1.))
    w=growth_product*hankel(sigma,4)(s)*((35.*mu2**2-30.*mu2+3.)/8.)
    return u,(u+2.*v)/3.,u/5.+4.*v/7.+8.*w/35.


def model(theta,midpoint,gap,bi,bj,sigma=2.,vel=1.):
    s,mu2,growth_product,f,g=geometry(theta,midpoint,gap)
    a,b,c=basis(s,mu2,growth_product,sigma)
    return a*(bi*bj)+b*(vel*(bi*g+bj*f))+c*(vel**2*f*g)

