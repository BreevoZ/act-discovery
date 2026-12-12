"""Compact spin-2 measurement, shear response and mask compensation."""
from functools import lru_cache
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import CubicSpline
from .measure import R
from .ellipticity import beam_sigma

H=1.3
NR=8


def radial(r,h=H):
    """Return q and the s^0 and s^2 terms of the integrated shear response kernel."""
    t=np.minimum((r/h)**2,1)
    q=t*(1-t)**4
    qt=(1-t)**3*(1-5*t)
    qtt=-4*(1-t)**2*(2-5*t)
    return q,2*(q+t*qt),-4*(2*qt+t*qtt)/h**2


def kernels(z,h=H):
    r=np.abs(z)
    q,u,v=radial(r,h)
    spin=2*q*np.exp(2j*np.angle(z))
    return np.column_stack((spin.real,spin.imag,u,v))


def basis(r,ph,lo,hi):
    g=(2*r-hi-lo)/(hi-lo)
    b=[np.ones_like(r),g,(3*g**2-1)/2]
    for m in range(1,5):
        c=np.cos(ph*m)
        s=np.sin(ph*m)
        b.extend([c,s])
        if m<=2:
            b.extend([g*c,g*s])
    return np.asarray(b).T


@lru_cache(maxsize=32)
def targets(h=H,nr=NR):
    """Integrals of B^T K over every complete annulus and K^T K over the aperture."""
    t,w=leggauss(16)
    edges=np.linspace(0,h,nr+1)
    targets=[]
    norm=np.zeros((4,4))
    phi=np.arange(16)*np.pi/8
    for a,b in zip(edges,edges[1:]):
        r=(b+a+(b-a)*t)/2
        weight=(b-a)/2*r*w*2*np.pi/len(phi)
        z=(r[:,None]*np.exp(1j*phi)).ravel()
        mat=basis(abs(z),np.angle(z),a,b)
        k=kernels(z,h)
        wk=k*np.repeat(weight,len(phi))[:,None]
        targets.append(mat.T@wk)
        norm+=k.T@wk
    return edges,targets,norm


def compensate(z,area,visible,sigma,h=H,nr=NR):
    """Project each masked kernel to reproduce complete-aperture basis integrals.

    The correction has minimum area-weighted L2 norm. Indices refer to flattened
    input arrays. Only retained pixels are returned. Exposure weighting is done
    afterwards, so all geometric operators are independent of the image counts
    conditional on the selected center and mask.
    """
    edges,target,norm=targets(h,nr)
    z,area,visible=(np.ravel(x) for x in (z,area,visible))
    r=abs(z)
    use=np.flatnonzero((r<h)&visible)
    zone=np.searchsorted(edges,r[use],side='right')-1
    coverage=np.bincount(zone,weights=area[use],minlength=nr)/(np.pi*np.diff(edges**2))
    stats=dict(coverage=coverage.min(),mean_coverage=area[use].sum()/(np.pi*h*h),
               cond=np.nan,var_x=np.nan,var_u=np.nan,reason='coverage')
    if coverage.min()<.5:
        return None,None,stats
    k=kernels(z[use],h)
    angle=np.angle(z[use])
    cond=0.
    for j in range(nr):
        q=np.nonzero(zone==j)[0]
        idx=use[q]
        mat=basis(r[idx],angle[q],edges[j],edges[j+1])
        bt=mat.T*area[idx]
        gram=bt@mat
        cond=max(cond,np.linalg.cond(gram))
        if cond>1.e10:
            stats.update(cond=cond,reason='singular')
            return None,None,stats
        residual=target[j]-bt@k[q]
        k[q]+=mat@np.linalg.solve(gram,residual)
    noise=k.T@(k*area[use,None])
    resp=np.array([0,0,1,sigma**2])
    fx=(noise[0,0]+noise[1,1])/(norm[0,0]+norm[1,1])
    fu=(resp@noise@resp)/(resp@norm@resp)
    stats.update(cond=cond,var_x=fx,var_u=fu,reason='variance' if max(fx,fu)>2 else 'ok')
    if stats['reason']!='ok':
        return None,None,stats
    return use,k,stats


def y_moments(a,c,h=H,sigma=None,interp=True):
    """Same aperture on ACT data. Integrate the linearly interpolated sky modes.

    Use a cubic spline in radius on the existing measurements, reflecting even
    modes about r=0. A 16-point quadrature within each of 24 intervals suffices.
    """
    if sigma is None:
        sigma=beam_sigma(a,interp)
    x,w=leggauss(16)
    r=(np.arange(24)[:,None]+(x+1)/2)*h/24
    area=(w[None,:]*np.pi*h/24*r).ravel()
    r=r.ravel()
    q,u,v=radial(r,h)
    radius=np.r_[-R[2::-1],R]
    def interp_mode(m):
        val=c[:,:,m]
        return CubicSpline(radius,np.c_[val[:,2::-1],val],axis=1)(r)
    y=interp_mode(2)@(q*area)
    f=interp_mode(0).real
    return y,f@(u*area)+sigma**2*(f@(v*area))


def poisson_terms(n,x,u):
    """Pairs of distinct photons in a binned Poisson or multinomial image."""
    X=n@x
    RX=n@u
    bias_a=n@np.abs(x)**2
    bias_b=n@(u*x.conj())
    return X,RX,np.abs(X)**2-bias_a,RX*X.conj()-bias_b
