"""Compact nulls on a spherical cap with unequal circular holes about two centers.

Series coefficients indexed by the two commuting directional derivatives.
No finite differencing. The input aperture radius is the full separation d.
"""
from math import comb,factorial
import numpy as np
from scipy.special import betainc


def multiply(p,*terms):
    """Convolution of Taylor coefficients, keeping powers <= p on each axis."""
    result={(0,0):1.}
    for poly in terms:
        a={}
        for (i,j),x in result.items():
            for (r,t),y in poly.items():
                if i+r<=p and j+t<=p:
                    key=i+r,j+t
                    a[key]=a.get(key,0.)+x*y
        result=a
    return result


def add(*terms):
    result={}
    for factor,poly in terms:
        for key,value in poly.items():
            result[key]=result.get(key,0.)+factor*value
    return result


def taper(p,u,start,end):
    """Normalized beta transition and its Taylor coefficients through order p+1."""
    if np.any(end<=start):
        raise ValueError('Taper must have nonzero support')
    t=np.clip((u-start)/(end-start),0.,1.)
    k=p+1
    a=[betainc(k+1,k+1,t)]
    C=factorial(2*k+1)/factorial(k)**2
    # dT/dt = C t^k (1-t)^k. Evaluate via Leibniz, avoiding extrapolation.
    for j in range(k):
        y=sum(comb(k,l)*comb(k,j-l)*(-1)**(j-l)*t**(k-l)*(1-t)**(k-j+l) for l in range(j+1))
        a.append(C*y/((j+1)*(end-start)**(j+1)))
    return a


def chord2(c,fraction):
    """Squared chord length of angle fraction*d relative to the chord of d=2c."""
    return (fraction*np.sinc(c*fraction/np.pi)/np.sinc(c/np.pi))**2


def evaluate(s,x,c,first,second,p=1,finish=.48,axis=False):
    """Two-center kernel with holes first*d around −X and second*d around +X.

    c is the half separation in radians, c=0 gives the small-angle limit.
    s and x are dimensionless coordinates defined in research/two_centers.md.
    first=None and second=None give the unmodified family for testing.
    """
    if p not in (1,2,3):
        raise ValueError('Use order 1, 2 or 3')
    s,x,c=map(np.asarray,(s,x,c))
    b=np.cos(c)
    h2=4*np.sin(c)**2
    w=np.maximum(0.,s-.25*h2*s*s-x*x)
    z=1-.5*h2*s
    h0=.5/(1+b)+b*s
    step=chord2(c,finish)
    def gate(u,hole,first):
        if hole is None:
            return {(0,0):1.},{(0,0):0.}
        if np.any(np.asarray(hole)<0):
            raise ValueError('Negative hole')
        values=taper(p,u,chord2(c,hole),step)
        powers=np.arange(p+1)
        g={}
        grad={}
        for j in powers:
            index=(j,0) if first else (0,j)
            g[index]=values[j]*(2*b)**j
            grad[index]=values[j+1]*(j+1)*(2*b)**j
        return g,grad
    U,Up=gate(h0+x,first,True)
    V,Vp=gate(h0-x,second,False)
    product=multiply(p,U,V)
    # w(s+t+u,x+b(t-u)), omitting its constant term.
    dw={(1,0):z-2*b*x,(0,1):z+2*b*x,(2,0):-1.,(0,2):-1.,(1,1):4*b*b-2}
    q=2*p+3
    G={(i,j):(-1)**(i+j)*comb(q,i+j)*comb(i+j,j)*(1-s)**(q-i-j)
       for i in range(p+1) for j in range(p+1)}
    # sqrt(w)*(w+dw)^(2p-1/2), with nonnegative powers of w even on the axis.
    coeff={(0,0):w**(2*p)}
    power={(0,0):1.}
    fall=1.
    for n in range(1,2*p+1):
        power=multiply(p,power,dw)
        fall*=2*p+.5-n
        coeff=add((1.,coeff),(fall/factorial(n)*w**(2*p-n),power))
    if axis:
        X={(0,0):x,(1,0):b,(0,1):-b}
        W={(0,0):w,**dw}
        delta=add((1.,multiply(p,Up,V)),(-1.,multiply(p,U,Vp)))
        product=add((1.,multiply(p,X,X,product)),(-1./(4*p+1),multiply(p,W,product)),
                    (-1./(4*p+1),multiply(p,X,W,delta)))
    final=multiply(p,G,product)
    center=sum(a*final.get((p-i,p-j),0.) for (i,j),a in coeff.items())
    return np.where((s>=0)&(s<1),center*factorial(p)**2/fall,0.)
