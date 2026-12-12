"""Radial response for a PSF described by a positive mixture of circular Gaussians.

For G_i*I = F_i, F = sum_i a_i F_i. In the beam term of the integrated
response replace s^2 F by sum_i a_i s_i^2 F_i = K * F. Move K onto the
radial kernel. The Fourier multiplier K is bounded between the smallest
and largest component variances. No deconvolution of the image is needed.
"""
import numpy as np
import pandas as pd
from scipy.special import j0,roots_legendre
from .aperture import radial,H
from .fetch import DERIVED,ROOT

GRID=np.linspace(0,2.,1001)
THETA=np.linspace(2.5,12.,191)


def quadrature(a,b,n):
    x,w=roots_legendre(n)
    return (a+b+(b-a)*x)/2,w*(b-a)/2


def transfer(k,sigma,frac):
    """K(k) minus the high-k limit for all theta and k."""
    s2=np.asarray(sigma)**2
    floor=s2.min(axis=1)
    d=s2-floor[:,None]
    p=np.exp(-.5*d[:,:,None]*k[None,None,:]**2)*frac[None,:,None]
    return (p*d[:,:,None]).sum(axis=1)/p.sum(axis=1),floor


def make_kernel(theta,s_arcsec,frac,h=H,grid=GRID,maximum=1500.,nk=3000,nr=1320):
    """Hankel pair for radial functions. Include the high-frequency asymptote analytically."""
    k,wk=quadrature(0,maximum,nk)
    r,wr=quadrature(0,h,nr)
    ub=radial(r,h)[2]
    ubk=j0(np.outer(k,r))@(ub*r*wr)
    nonzero=frac>0
    s=s_arcsec[nonzero][None,:]/(60*theta[:,None])
    ratio,floor=transfer(k,s,frac[nonzero])
    reg=(ratio*(k*wk*ubk))@j0(np.outer(k,grid))
    return reg+floor[:,None]*radial(grid,h)[2]


def gaussian_check(theta,s_arcsec,frac,w):
    """Compare to the derivative of a sheared intrinsic Gaussian blurred component by component."""
    result=[]
    for j,scale in enumerate(theta):
        s=(s_arcsec/(60*scale))
        for width in [.08,.2,.4,.8,1.5]:
            var=width**2+s**2
            f=frac[:,None]*width**2/var[:,None]*np.exp(-.5*GRID[None,:]**2/var[:,None])
            q,u,v=radial(GRID)
            truth=(f*(GRID[None,:]**2*width**2/var[:,None]**2)).sum(axis=0)
            exact=np.trapezoid(GRID*q*truth,GRID)
            # Truncate at 2 R500. Force zero response to a constant by subtracting the
            # mean over the outer 1.6-2 R500 ring.
            mean=(GRID>=1.6)
            mean_bg=np.trapezoid(GRID[mean]*f.sum(axis=0)[mean],GRID[mean])/np.trapezoid(GRID[mean],GRID[mean])
            profile=f.sum(axis=0)-mean_bg
            for name,beam in [('empirical',w[j]),('gaussian',v*(.5/(2.354820045*scale))**2),('none',0.)]:
                value=np.trapezoid(GRID*(u+beam)*profile,GRID)
                result.append(dict(theta=scale,width=width,model=name,truth=exact,estimate=value,error=value/exact-1))
    return pd.DataFrame(result)


def main():
    fit=pd.read_csv(ROOT/'results/psf_mixture.csv')
    models=['catalog','bright']
    kernel={}
    tests=[]
    for label in models:
        t=fit[fit['sample']==label]
        s=t.sigma_arcsec.values
        frac=t.fraction.values
        w=make_kernel(THETA,s,frac)
        kernel[label]=w
        j=[0,30,70,190]
        tests.append(gaussian_check(THETA[j],s,frac,w[j]).assign(profile=label))
    out=pd.concat(tests,ignore_index=True)
    print(out.groupby(['profile','model']).error.agg(['min','max']).to_string())
    out.to_csv(ROOT/'results/psf_injections.csv',index=False,float_format='%.10g')
    np.savez(DERIVED/'psf_kernels.npz',theta=THETA,grid=GRID,**kernel)


if __name__=='__main__':
    main()
