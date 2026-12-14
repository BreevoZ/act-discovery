"""Estimate an angular translation with a smooth, locally background-subtracted kernel.

Fit residual shifts in RA coordinate (positive west) and Dec, in arcsec. Move
each displaced control by exactly transporting the original tangent basis.
"""
import numpy as np
from . import registration as r

SEC=r.g.ARCMIN/60.


def observation(t,z):
    """Invariant source coordinates for both kinds of input."""
    if 'ra' in z:
        return z['ra'],z['dec']
    a,d=r.p.positions(t.ra.values,t.dec.values)
    k=z['center'],z['slot']
    vec=z['west']+1j*z['north']
    return r.g.destination(a[k],d[k],abs(vec)/60.,np.angle(vec))


def kernel(ra,dec,slot,u,v,shift,sigma=14.):
    """Value, gradient, Hessian of a Gaussian of chord length.

    Use the (radial in the equatorial plane, east, polar axis) basis at
    the shifted longitude. Distances and partials use arcsec as units.
    """
    da=np.deg2rad(u-ra)+shift[0]*SEC
    d=np.deg2rad(dec)+shift[1]*SEC
    lat=np.deg2rad(v)
    src=np.array([np.cos(lat)*np.cos(da),np.cos(lat)*np.sin(da),np.sin(lat)])
    theta=(slot-1)*(2.*np.pi/r.p.NCTRL)
    rad=(slot!=0)*r.p.FIRST*r.g.ARCMIN
    m=np.cos(rad)
    east=-np.sin(rad)*np.cos(theta)
    north=np.sin(rad)*np.sin(theta)
    h=m*np.cos(d)-north*np.sin(d)
    z=m*np.sin(d)+north*np.cos(d)
    # Center coordinates, then their exact derivatives wrt angular increments.
    diff=src-np.array([h,east,z])
    k=np.exp(-.5*np.sum(diff**2,axis=0)/(sigma*SEC)**2)
    a,b,c=src
    dw=(east*a-h*b)/(sigma**2*SEC)
    dn=(h*c-z*a)/(sigma**2*SEC)
    ww=-(h*a+east*b)/sigma**2
    wn=z*b/sigma**2
    nn=-(h*a+z*c)/sigma**2
    return np.stack([k,k*dw,k*dn,k*(dw*dw+ww),k*(dw*dn+wn),k*(dn*dn+nn)],axis=-1)


def prep(t,z,which,threshold=0.):
    base=which[z['center']]
    if threshold>0.:
        base&=z['cts']>=threshold
    u,v=observation(t,z)
    i=z['center'][base]
    s=z['slot'][base]
    k=np.flatnonzero(which)
    return np.searchsorted(k,i),np.where(s==0,1.,-1./r.p.NCTRL),(
             t.ra.values[i],t.dec.values[i],s,u[base],v[base])


def hess(x):
    return np.stack([x[...,3],x[...,4],x[...,4],x[...,5]],axis=-1).reshape(x.shape[:-1]+(2,2))


def fit(t,z,which,blocks,sigma=14.,threshold=0.):
    """Local maximum starting at half a step, with scores grouped by sky."""
    ids,pw,args=prep(t,z,which,threshold)
    cells,code=np.unique(blocks[which],return_inverse=True)
    if len(cells)<3:
        raise ValueError('support')
    shift=np.array([15.,15.])
    for epoch in range(15):
        terms=kernel(*args,shift,sigma)*pw[:,None]
        total=terms.sum(axis=0)
        curvature=-hess(total)
        if np.linalg.eigvalsh(curvature).min()<=0.:
            raise ArithmeticError('flat data')
        step=np.linalg.solve(curvature,total[1:3])
        if np.linalg.norm(step)<1.e-7:
            break
        shift+=step
        if np.linalg.norm(shift)>36.:
            raise ArithmeticError('outside extracted support')
    else:
        raise ArithmeticError('mode did not converge')
    b=len(cells)
    blocksums=np.zeros((b,6))
    np.add.at(blocksums,code[ids],terms)
    score=blocksums[:,1:3]
    psi=score@np.linalg.inv(curvature)
    cov=psi.T@psi*b/(b-1.)
    if np.linalg.eigvalsh(cov).min()<=0.:
        raise ArithmeticError('block covariance')
    residue=shift-15.
    chi=residue@np.linalg.solve(cov,residue)
    return dict(ra_west=shift[0],dec_north=shift[1],se_w=np.sqrt(cov[0,0]),se_n=np.sqrt(cov[1,1]),
       covariance=cov[0,1],fields=which.sum(),blocks=b,active=np.count_nonzero(blocksums[:,0]),
       steps=epoch,score=total[0]/which.sum(),chi2=chi,chi_p=np.exp(-chi/2),
       largest_influence=np.linalg.norm(psi,axis=1).max())
