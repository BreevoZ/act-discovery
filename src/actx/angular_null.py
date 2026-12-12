"""Compact pair filter that nulls an arbitrary circular companion on the tangent plane.

All radii here are in *aperture* units (h), not R500. Positions are complex,
with x pointing along the pair. The three components include the factor two
of the usual real and imaginary angular amplitudes.
"""
from functools import lru_cache
import numpy as np
from scipy.special import roots_legendre
from .measure import R
from .aperture import H,NR,basis
from scipy.interpolate import CubicSpline


def radial(r,m=2,p=5):
    """Three real radial factors. Middle factor still needs division by separation."""
    r=np.asarray(r)
    t=r**2
    a=p/(m+1)
    s=2*r**m*np.maximum(0.,1-t)**(p-1)
    return np.stack((s*(1-(1+a)*t),-s*r*(1-t),s*t*a),axis=-1)


def potential(z,delta,m=2,p=5):
    """Compact function f such that rotation about (delta,0) gives the kernel."""
    return 2j*z**(m+1)*np.maximum(0.,1-abs(z)**2)**p/((m+1)*delta)


def components(z,m=2,p=5):
    return radial(abs(z),m,p)*np.exp(1j*np.angle(z)[...,None]*(m+np.arange(3)))


def combine(v,delta,phi=0.,m=2):
    """Input spin m, m+1, m+2 integrals in the unrotated basis, with no 1/delta factor."""
    c=np.asarray(v)*np.exp(-1j*np.asarray(phi)[...,None]*(m+np.arange(3)))
    return c[...,0]+c[...,1]/delta+c[...,2]


def kernel(z,delta,m=2,p=5):
    return combine(components(z,m,p),delta,m=m)


@lru_cache(maxsize=32)
def norm_terms(m=2,p=5):
    x,w=roots_legendre(m+2*p+2)
    r=(x+1)/2
    return (r*w*np.pi)@radial(r,m,p)**2


def noise_ratio(delta,m=2,p=5):
    a,b,c=norm_terms(m,p)
    return 1+c/a+b/(a*np.asarray(delta)**2)


@lru_cache(maxsize=12)
def targets(h=H,nr=NR,m=2,p=5):
    """Full-area moments of the three spin kernels in the mask-correction basis."""
    edges=np.linspace(0.,h,nr+1)
    x,w=roots_legendre(24)
    angles=np.arange(32)*np.pi/16
    aim=[]
    for lo,hi in zip(edges,edges[1:]):
        r=(hi+lo+(hi-lo)*x)/2
        z=(r[:,None]*np.exp(1j*angles)).ravel()
        area=np.repeat((hi-lo)*r*w*np.pi/len(angles),len(angles))
        mat=basis(abs(z),np.angle(z),lo,hi)
        aim.append(mat.T@(area[:,None]*components(z/h,m,p)))
    return edges,aim


def compensate(z,area,h=H,nr=NR,m=2,p=5):
    """Minimum-norm correction matching the D basis in eight annuli. Apply after D mask cuts."""
    edges,aim=targets(h,nr,m,p)
    r=abs(z)
    ph=np.angle(z)
    bins=np.searchsorted(edges,r,side='right')-1
    assert np.all((bins>=0)&(bins<nr))
    k=components(z/h,m,p)
    for j,(lo,hi) in enumerate(zip(edges,edges[1:])):
        use=np.flatnonzero(bins==j)
        b=basis(r[use],ph[use],lo,hi)
        bt=b.T*area[use]
        k[use]+=b@np.linalg.solve(bt@b,aim[j]-bt@k[use])
    return k


@lru_cache(maxsize=24)
def ring_op(h=H,m=2,p=5):
    """Pre-integrate interpolation on the measured ACT radius grid to a tiny matrix."""
    x,w=roots_legendre(12)
    r=(np.arange(40)[:,None]+(x+1)/2)*h/40
    area=(r*w*np.pi*h/80).ravel() # azimuthal C_m already includes factor 2
    r=r.ravel()
    knots=np.r_[-R[2::-1],R]
    op=np.empty((len(R),3))
    k=radial(r/h,m,p)
    for j in range(3):
        y=np.eye(len(R))
        ext=np.r_[(-1)**(m+j)*y[2::-1],y]
        op[:,j]=CubicSpline(knots,ext,axis=0)(r).T@(area*k[:,j])
    return op


def ring_components(c,h=H,m=2,p=5):
    op=ring_op(h,m,p)
    return np.einsum('...ij,ij->...j',c[...,m:m+3],op)
