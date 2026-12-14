"""Z118. Controlled quadrature of circular, angular-band limited injections."""
from functools import lru_cache
import numpy as np
from scipy.special import roots_legendre,j0
from . import act_filter_native as a

RAD=a.im.ARCMIN
SIG=a.SIGMA*RAD
Q=76
ORDER=32
LIMITS=[2500,3000,3500,4000,4500,5000,6000,7000,8000,9000,10000,
        11000,12000,13000,14000,15000,16000,17000,18000,19000,20000,22000,25000]
GRID=[(limit,roll) for roll in [0.,.2] for limit in LIMITS]+[(50000,0.)]
TOP=[(4000,0.),(4000,.2),(11000,0.),(17000,0.),(17000,.2),(50000,0.)]


def taper(frac,roll):
    if not 0.<=roll<1.:
        raise ValueError('rolloff')
    if roll==0.:
        return np.asarray(frac<=1.,float)
    u=np.clip((frac-1.+roll)/roll,0.,1.)
    return .5*(1.+np.cos(np.pi*u))


@lru_cache(maxsize=64)
def nodes(limit,roll,n):
    x,w=roots_legendre(n)
    edge=np.array([0.,1.-roll,1.]) if roll else np.array([0.,1.])
    span=np.diff(edge)[:,None]/2.
    f=(edge[:-1,None]+span*(x+1.)).ravel()
    b=limit*SIG
    return f*b,(span*w).ravel()*taper(f,roll)*b


def radial(r,limit,roll=0.,n=Q,u=1.):
    """Nominal peak units at fixed total flux, and log-width derivative."""
    if limit<=0 or u<=0.:
        raise ValueError('scale')
    q,w=nodes(limit,roll,n)
    z=(u*q)**2
    b=w*q*np.exp(-.5*z)
    return j0(np.asarray(r)[...,None]/a.SIGMA*q)@np.stack([b,-b*z],axis=1)


def representation(grid=GRID):
    """Chebyshev polynomials in radius squared on the full aperture."""
    angle=np.pi*(np.arange(ORDER)+.5)/ORDER
    radius=a.CAP*np.cos(angle/2.)
    q=np.column_stack([radial(radius,*p) for p in grid])
    v=np.cos(np.outer(angle,np.arange(ORDER)))
    coeff=2.*(v.T@q)/ORDER
    coeff[0]/=2.
    return coeff


def polys(r):
    return np.polynomial.chebyshev.chebvander(
           2.*(np.minimum(r,a.CAP)/a.CAP)**2-1.,ORDER-1)


def moments(w,r):
    return w@polys(r)


def sphere(r,limit,roll):
    """Direct spherical sum at the same approximate last angular wavenumber."""
    ell=np.arange(limit,dtype=float)
    z=ell*(ell+1.)*SIG**2
    k=.5*SIG**2*(2.*ell+1.)*np.exp(-.5*z)*taper((ell+.5)/limit,roll)
    x=np.cos(r*RAD)
    prev=np.ones_like(r)
    cur=x
    amp=prev*k[0]+k[1]*cur
    deriv=-k[1]*z[1]*cur
    for l in range(2,limit):
        prev,cur=cur,((2*l-1)*x*cur-(l-1)*prev)/l
        amp+=k[l]*cur
        deriv-=z[l]*k[l]*cur
    return np.column_stack([amp,deriv])


def run():
    r=np.r_[np.linspace(0.,a.CAP,211),np.random.default_rng(118337).uniform(0.,a.CAP,111)]
    coeff=representation()
    interpolated=polys(r)@coeff
    rows=[]
    for i,(L,b) in enumerate(GRID):
        ref=radial(r,L,b,n=127)
        dense=radial(r,L,b)
        err=abs(interpolated[:,2*i:2*i+2]-ref).max(axis=0)
        step=1.e-5
        check=(radial(r,L,b,u=np.exp(step))[:,0]-radial(r,L,b,u=np.exp(-step))[:,0])/(2.*step)
        fd=abs(check-ref[:,1]).max()
        if max(err)>3.e-12 or fd>2.e-8:
            raise ArithmeticError('transfer interpolation')
        out=dict(limit=L,roll=b,central=ref[0,0],dcentral=ref[0,1],
                 finite=fd,quadrature=abs(dense-ref).max(),value=err[0],deriv=err[1])
        if (L,b) in TOP:
            val=abs(sphere(r[::5],L,b)-ref[::5]).max(axis=0)
            out.update(sphere=val[0],sphere_d=val[1])
            if max(val)>2.e-6:
                raise ArithmeticError('spherical limit')
            print(L,b,out,flush=True)
        rows.append(out)
    np.testing.assert_allclose(interpolated[:,-2:],a.basis(r)[:,:2],atol=3.e-12,rtol=0.)
    a.write('band_precision',rows)


if __name__=='__main__':
    run()
