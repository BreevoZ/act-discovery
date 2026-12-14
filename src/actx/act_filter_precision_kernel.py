"""Z125. Exclude a low-degree model with integer arithmetic on native binary32 samples."""
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from math import factorial, isqrt
import numpy as np
from . import act_filter_strips as z

a=z.a
BITS=96
GRID=1<<24
# All finite binary32 samples, including their half-ulp radii, are integer multiples of 2^-150.
UNIT=1<<150
EDGES=(4000,11000,17000,19000,20000,20500,20750,21000,21250)
LENGTHS=(512,768)


def ceilratio(a,b):
    if b<=0 or a<0:
        raise ValueError('positive denominator and nonnegative numerator required')
    return (a+b-1)//b


def envelope(ell,grid=GRID):
    """Upper enclosure of sin^2(ell*pi/43200) on the rational grid."""
    if not isinstance(ell,int) or not 0<ell<=21500 or grid<4 or grid%2:
        raise ValueError('angular range')
    # pi < 355/113. Cosine is decreasing, use an odd truncation (lower bound).
    x=Fraction(ell*355,21600*113)
    low=sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(12))
    bound=grid*(1-low)/2
    r=ceilratio(bound.numerator,bound.denominator)
    if not 0<r<grid:
        raise ValueError('need finer grid')
    return r


@lru_cache(maxsize=3)
def coefficients(m,r,d=GRID):
    """Laurent coefficients of r^m T_m(((d-r)-d cos(omega))/r)."""
    if not 1<=m<=512 or not 0<r<d or d%2:
        raise ValueError('kernel degree or scale')
    last=[1]
    cur=[-d//2,d-r,-d//2]
    for _ in range(1,m):
        prev=[0,0]+last+[0,0]
        c=[0]+cur+[0]
        val=[2*(d-r)*v-d*(x+y)-r*r*l for l,v,x,y in
             zip(prev,c,[0,0]+cur,cur+[0,0],strict=True)]
        last,cur=cur,val
    if (len(cur)!=2*m+1 or cur!=cur[::-1] or sum(cur)!=(-r)**m or
            min(v*(-1)**abs(j-m) for j,v in enumerate(cur))<0):
        raise ArithmeticError('integer Chebyshev recurrence')
    return tuple(cur)


def scaled(x):
    """Exact integers for samples and conservative radii under one final rounding."""
    if x.dtype.kind!='f' or x.dtype.itemsize!=4 or not np.isfinite(x).all():
        raise ValueError('finite binary32 required')
    bits=np.ascontiguousarray(x,dtype=np.float32).view(np.uint32)
    e=(bits>>23)&255
    if np.any(e>=254):
        raise ValueError('extreme exponents not needed')
    mant=((bits&0x7fffff)+((e>0).astype(np.uint32)<<23)).astype(np.int64)
    mant[bits>>31==1]*=-1
    lut=np.array([1<<max(k-1,0) for k in range(255)],dtype=object)
    radius=lut[e]
    return (2*mant).astype(object)*radius,radius


@dataclass(frozen=True)
class Kernel:
    ell:int
    m:int
    r:int
    bits:int
    w:tuple
    norm:int
    leak:int

    def record(self):
        key=sha256(' '.join(map(str,self.w)).encode()).hexdigest()
        return dict(ell=self.ell,m=self.m,r=self.r,d=GRID,bits=self.bits,hash=key,
                    norm=str(self.norm),leak=str(self.leak),allowance=self.leak/(self.norm*UNIT))

    def evidence(self,integers,cap):
        """All terms are in 2^-150 units on the same unnormalized integer stencil."""
        y,e=integers
        if (not isinstance(cap,int) or cap<1 or y.ndim!=2 or y.shape!=e.shape
                or y.shape[1]!=len(self.w) or y.dtype!=object or e.dtype!=object):
            raise ValueError('integer input matrix')
        w=np.asarray(self.w,dtype=object)
        value=y@w
        rounding=e@abs(w)
        band=cap*self.leak
        return Evidence(value,rounding,band,self.norm*UNIT)


@lru_cache(maxsize=48)
def make(m,ell,bits=BITS):
    if not 32<=bits<=128:
        raise ValueError('fixed precision')
    r=envelope(ell)
    q=coefficients(m,r)
    c=1<<bits
    norm=sum(map(abs,q))
    # Quantize the normalized witness to dyadic numbers with an exact half-unit bound.
    w=tuple((2*v*c+norm)//(2*norm) for v in q)
    if any(2*abs(x*norm-v*c)>norm for x,v in zip(w,q,strict=True)):
        raise ArithmeticError('weight rounding')
    scale=sum(map(abs,w))
    # Exact low-band part by Parseval, plus an l1 error on the ideal weights.
    root=isqrt(2*ell)+1
    leak=ceilratio(UNIT*c*root*r**m,norm)+UNIT*(2*m+1)//2
    return Kernel(ell,m,r,bits,w,scale,leak)


@dataclass(frozen=True)
class Evidence:
    value:np.ndarray
    rounding:np.ndarray
    band:int
    scale:int

    def slack(self,rounds=1):
        if not isinstance(rounds,int) or rounds<0:
            raise ValueError('rounding count')
        return abs(self.value)-rounds*self.rounding-self.band

    def residual(self,rounds=1):
        return np.array([max(0,x)/self.scale for x in self.slack(rounds)])

    def one(self,i):
        return dict(signal=str(self.value[i]),radius=str(self.rounding[i]),budget=str(self.band),
                    divisor=str(self.scale),gap=str(self.slack()[i]))


def validate(m,ell,bits=BITS):
    """Rounding of known low modes and a Nyquist perturbation on a dyadic level."""
    k=make(m,ell,bits)
    angles=np.arange(-m,m+1)*np.pi/21600.
    # Bounded well below unity. Include several edge modes and mixtures.
    freqs=np.array([0,1,ell//2,ell-1,ell])[:,None]
    y=.04*np.cos(freqs*angles+.3)-.015*np.sin((ell-freqs)*angles-.25)
    y=np.vstack([y,y.sum(axis=0),np.zeros_like(angles)])
    obs=y.astype(np.float32)
    result=k.evidence(scaled(obs),1)
    if (result.slack()>0).any():
        raise ArithmeticError('false detection in simulated data')
    term=np.where(np.arange(len(angles))%2,1.,-1.)*2.**-16
    alt=k.evidence(scaled((y+term).astype(np.float32)),1)
    if np.any(alt.residual()>2.**-16+1.e-14):
        raise ArithmeticError('lower bound exceeds known perturbation')
    w=np.asarray(k.w,float)/float(k.norm)
    ref=obs.astype(float)@w
    delta=max(abs(r-v/result.scale) for r,v in zip(ref,result.value,strict=True))
    response=float(np.max(abs(np.exp(1j*freqs*angles)@w)))
    if delta>1.e-13 or response>k.leak/(k.norm*UNIT)+5.e-13:
        raise ArithmeticError('linear witness')
    return dict(**k.record(),checked=len(obs),false=int((result.slack()>0).sum()),
                inserted=2.**-16,detected=int((alt.slack()>0).sum()),
                smallest=alt.residual().min(),numerical_error=delta,mode=response)


def run():
    records=[]
    for n in LENGTHS:
        for ell in EDGES:
            for bits in (BITS,80):
                # Reuse integers for the alternative precision within each window.
                records.append(validate(n//2-1,ell,bits))
        print(n,'windows',len(records),flush=True)
    a.write('precision_kernel',records)


if __name__=='__main__':
    run()
