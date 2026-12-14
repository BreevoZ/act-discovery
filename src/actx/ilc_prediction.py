"""Covariance identities for a pair of minimum-variance linear outputs."""
import numpy as np


def right(a,b):
    """Compute A B^{-1} with a solve, including stacked matrices."""
    return np.linalg.solve(b.swapaxes(-2,-1),a.swapaxes(-2,-1)).swapaxes(-2,-1)


def constrained(cov,k,scalar=False):
    """Predict unit first response and null second from the two unconstrained outputs.

    cov is the covariance of [B,Y] only. No target column or response matrix
    is available here. The result acts on contrasts, so no intercept is needed.
    """
    if cov.shape[-2:]!=(2*k,2*k) or k<=0 or not np.isfinite(cov).all():
        raise ValueError('covariance')
    np.linalg.cholesky(cov)
    b,g,y=cov[...,:k,:k],cov[...,:k,k:],cov[...,k:,k:]
    if scalar:
        select=np.eye(k)
        b,g,y=select*b,select*g,select*y
    slope=right(g,y)
    p=b-slope@g.swapaxes(-2,-1)
    gain=right(b,p)
    return np.concatenate([gain,-gain@slope],axis=-1)


def covariance(raw):
    """Uncentered cross products of [1,B,T,Y] at individual controls."""
    n=raw[...,:1,:1]
    if np.any(n<=0.):
        raise ValueError('mass')
    m=raw[...,1:,:1]/n
    out=raw[...,1:,1:]/n-m@m.swapaxes(-2,-1)
    return .5*(out+out.swapaxes(-2,-1))


def indices(k):
    return np.r_[:k,2*k:3*k],np.arange(k,2*k)


def regressions(cov,k):
    """Compare B, diagonal and full covariance predictions and a supervised fit."""
    if cov.shape[-2:]!=(3*k,3*k):
        raise ValueError('shape')
    x,y=indices(k)
    u=cov[...,x,:][...,x]
    target=cov[...,y,:][...,x]
    full=constrained(u,k)
    basic=np.broadcast_to(np.eye(k,2*k),full.shape)
    return np.stack([basic,constrained(u,k,True),full,right(target,u)],axis=-3)


def diagnostics(cov,k):
    """Normal-equation discrepancies standardized by observed marginal rms."""
    b,t,y=np.split(np.sqrt(np.diag(cov)),3)
    cross=cov[k:2*k,2*k:]/np.outer(t,y)
    unit=(cov[k:2*k,:k]-cov[:k,:k])/np.outer(t,b)
    x,_=indices(k)
    g=cov[x,:][:,x]
    scales=np.sqrt(np.diag(g))
    return dict(condition=np.linalg.cond(g/np.outer(scales,scales)),
            ty_rms=np.sqrt(np.mean(cross**2)),ty_max=np.max(abs(cross)),
            tb_rms=np.sqrt(np.mean(unit**2)),tb_max=np.max(abs(unit)))
