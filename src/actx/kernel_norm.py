"""High-precision plane integrals for compact two-center polynomial kernels."""
from functools import lru_cache
import numpy as np
from numpy.polynomial import chebyshev as ch
from scipy.fft import dct
from scipy.integrate import quad
from .two_center import evaluate


def radial_polynomial(half,p,axis):
    """Chebyshev series first in 2s−1 then in cos(2φ), s=r² on 0≤r≤1."""
    nr,na=32,2*p+1+int(axis)
    s=.5*(1+np.cos((np.arange(nr)[:,None]+.5)*np.pi/nr))
    x2=s*.5*(1+np.cos((np.arange(na)[None,:]+.5)*np.pi/na))
    v=evaluate(s,x2,0.,.25/half**2,p,axis=axis)
    b=dct(dct(v,axis=0),axis=1)/(na*nr)
    b[0]*=.5
    b[:,0]*=.5
    return b


def positive_angle(a):
    """Integral of the positive part of sum a_j cos(jt) for t in [0,π]."""
    z=ch.chebroots(a)
    real=z.real[(abs(z.imag)<1.e-8)&(abs(z.real)<1)]
    angles=np.r_[0.,np.sort(np.arccos(real)),np.pi]
    j=np.arange(1,len(a))
    integ=a[0]*angles+np.sin(angles[:,None]*j)@(a[1:]/j)
    return np.maximum(np.diff(integ),0.).sum()


@lru_cache(maxsize=64)
def positive_area(half,p,axis=False):
    """The φ repeat factor cancels the 1/2 from the radial Jacobian."""
    b=radial_polynomial(half,p,axis)
    a,e=quad(lambda t: positive_angle(ch.chebval(2*t-1,b)),0.,1.,
             epsabs=2.e-11,epsrel=2.e-9,limit=500)
    if e>1.e-8*a:
        raise ArithmeticError('Unexpected uncertainty in area integral')
    return a
