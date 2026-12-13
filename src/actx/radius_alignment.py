"""Z28. Matched-radius contrasts and a two-dimensional intersection-union test."""
import numpy as np
from numpy.polynomial import polynomial as poly
from scipy.stats import t as student

RADII=np.array([8.,12.,16.])
BINS=np.array([0.,.2,.6,.8,1.,1.2])
FILTERS={'edge':np.array([0.,0.,-.5,1.,-.5]),
         'broad':np.array([.5,-2./3.,-1./3.,.5,0.])}
Q=np.array([[1.,-1.,0.],[1.,1.,-2.]]).T/np.sqrt([2.,6.])
TRACE=.5*(Q@Q.T)
PAIRS=np.array([[1.,-1.,0.],[1.,0.,-1.],[0.,1.,-1.]])/np.sqrt(2.)
WEIGHTS={'trace':TRACE,**{f'pair{k}':np.outer(x,x)
                        for k,x in zip(['8_12','8_16','12_16'],PAIRS)}}


def projected(matrix):
    """Return the coefficients of (1,t) D (1,t)^T for D = Q^T matrix Q."""
    d=Q.T@matrix@Q
    return np.stack([d[...,0,0],d[...,0,1]+d[...,1,0],d[...,1,1]],axis=-1)


def eigenvalues(matrix):
    d=Q.T@matrix@Q
    return np.linalg.eigvalsh((d+np.swapaxes(d,-1,-2))*.5)


def roots(a):
    """Real interior roots on a bounded chart. Always evaluate endpoints."""
    a=np.asarray(a,float)
    scale=np.max(abs(a),initial=0.)
    if scale==0.:
        return np.array([])
    z=poly.polyroots(poly.polytrim(a/scale,1.e-14))
    return z.real[(abs(z.imag)<2.e-6)&(abs(z.real)<=1.)]


def polynomial_variance(cov):
    # p(t)' cov p(t) for p=(1,t,t^2), no symmetry approximation needed.
    return np.array([np.diagonal(cov[:,::-1],offset=i).sum() for i in (2,1,0,-1,-2)])


def candidate(estimate,cov):
    """Stationary t ratios with both bars nonnegative on the projective charts.

    A chart is (1,x), |x| <= 1. Swap the axes for the second chart. A
    zero directional variance anywhere invalidates this test conservatively.
    """
    variance=polynomial_variance(cov)
    vprime=poly.polyder(variance)
    check=np.r_[-1.,0.,1.,roots(vprime)]
    size=np.max(abs(variance),initial=0.)
    if poly.polyval(check,variance).min()<=size*2.e-13:
        return None
    # d(n / sqrt(w)) / dx = (2n'w - nw') / (2 w^(3/2)).
    stationary=poly.polysub(2.*poly.polymul(poly.polyder(estimate),variance),
                             poly.polymul(estimate,vprime))
    # Highest (fifth) power vanishes exactly. Avoid artificial far roots.
    t=np.r_[-1.,0.,1.,roots(stationary[:5])]
    ratio=poly.polyval(t,estimate)/np.sqrt(poly.polyval(t,variance))
    j=ratio.argmin()
    return ratio[j],t[j]


def directions(matrix,influence,check=False):
    """Test the union null that some zero-sum scale contrast has response <= 0.

    Matrix and influences are on the original mean scale. The minimizing
    direction is selected. Its intervals and standard errors would not by
    themselves provide calibrated post-selection inference.
    """
    matrix=np.asarray(matrix,float)
    influence=np.asarray(influence,float)
    g=len(influence)
    if matrix.shape!=(3,3) or influence.shape!=(g,3,3) or g<2 or (
            not np.isfinite(matrix).all() or not np.isfinite(influence).all()):
        raise ValueError('expected a matrix and grouped matrix influences')
    estimate=projected(matrix)
    part=projected(influence)
    cov=part.T@part*(g/(g-1.))
    lo,hi=eigenvalues(matrix)
    ans=dict(small=lo,large=hi,groups=g)
    matches=[]
    for reverse in [False,True]:
        c=candidate(estimate[::-1],cov[::-1,::-1]) if reverse else candidate(estimate,cov)
        if c is None:
            return dict(**ans,defined=False,one=1.,value=np.nan,se=np.nan,stat=np.nan,
                        w8=np.nan,w12=np.nan,w16=np.nan)
        stat,t=c
        v=np.array([t,1.]) if reverse else np.array([1.,t])
        matches.append((stat,v/np.hypot(*v)))
    stat,v=min(matches,key=lambda pair:pair[0])
    w=Q@v
    value=w@matrix@w
    se=np.linalg.norm(w@influence@w)*np.sqrt(g/(g-1.))
    if not np.isclose(value/se,stat,atol=1.e-9,rtol=1.e-9):
        raise ArithmeticError('projected variance')
    if check:
        angle=np.arange(4096)*np.pi/4096.
        grid=np.column_stack([np.cos(angle),np.sin(angle)])@Q.T
        num=np.einsum('ni,ij,nj->n',grid,matrix,grid)
        # Cross-check in 9 dimensions directly, without the polynomial.
        q=np.einsum('ni,nj->nij',grid,grid).reshape(-1,9)
        p=influence.reshape(g,9)
        err=np.sqrt(((q@(p.T@p))*q).sum(axis=1)*g/(g-1.))
        if (err<=0.).any() or stat>(num/err).min()+1.e-8*max(1.,abs(stat)):
            raise ArithmeticError('angular grid')
    return dict(**ans,defined=True,one=student.sf(stat,g-1),value=value,se=se,
                stat=stat,w8=w[0],w12=w[1],w16=w[2])


def matrices(totals,sizes):
    """Pool sums and return centered area influences and leave-one matrices."""
    n=np.asarray(sizes,float)
    a=np.asarray(totals,float)
    if (a.shape[:1]!=n.shape or n.ndim!=1 or (n<=0).any() or len(n)<2 or
        a.shape[-2:]!=(3,3) or not np.isfinite(a).all() or not np.isfinite(n).all()):
        raise ValueError('area contributions')
    z=n.reshape((-1,)+(1,)*(a.ndim-1))
    estimate=a.sum(axis=0)/n.sum()
    u=(a-z*estimate)/n.sum()
    leave=(a.sum(axis=0)-a)/(n.sum()-z)
    return estimate,u,leave
