"""Z24g. Gaussian exposure model and deterministic bounds on a fixed sign reference."""
from functools import lru_cache
from math import comb,log,sqrt,pi,exp,log1p
import numpy as np
from scipy.special import roots_legendre
from scipy.stats import t as student,binom
from scipy.optimize import brentq


def validate(d):
    d=np.asarray(d,dtype=float)
    if (d.ndim!=1 or not np.isfinite(d).all() or np.count_nonzero(d)<3
            or (d<0.).any() or abs(d.sum()-1.)>1.e-10):
        raise ValueError('normalized exposures')
    return d/d.sum()


@lru_cache(maxsize=8)
def nodes(n):
    x,w=roots_legendre(n)
    return np.sin((x+1.)*(pi/4))**2,w*.5


def tail(d,cut,nodes_count=96):
    """Two-sided tail of the observed statistic with independent N(0,d) contributions."""
    d=validate(d)
    if cut<0. or not np.isfinite(cut):
        raise ValueError('threshold')
    d=d[d>0.]
    g=len(d)
    v,w=nodes(nodes_count)
    k=(cut**2*g/(g-1.))/v
    a=k[:,None]*d
    logdet=np.log1p(a).sum(axis=1)+np.log((d/(1.+a)).sum(axis=1))
    return float(w@np.exp(-.5*logdet))


def effective_floor(d,cut):
    """From AM-GM on the nonzero residual eigenvalues."""
    d=validate(d)
    g=np.count_nonzero(d)
    return 2*student.sf(cut*sqrt((1.-d@d)*g/(g-1.)),g-1)


def quantile(d,risk):
    if not 0.<risk<1.:
        raise ValueError('tail probability')
    hi=4.
    while tail(d,hi)>risk:
        hi*=2.
        if hi>1.e12:
            raise ArithmeticError('very long tail')
    return brentq(lambda x: tail(d,x)-risk,0.,hi,xtol=1.e-11)


def quadratic(d,cut,nodes_count=144):
    """Independent eigenvalue calculation. Also E[(ZZ' - I) 1_event]."""
    d=validate(d)
    nz=np.flatnonzero(d)
    h=d[nz]
    g=len(h)
    a=np.sqrt(h)
    p=np.eye(g)-np.outer(a,a)
    val,vec=np.linalg.eigh((p*h)@p)
    if abs(val[0])>1.e-10 or val[1]<=0. or not np.isfinite(cut) or cut<0.:
        raise ArithmeticError('residual spectrum')
    v,w=nodes(nodes_count)
    k=(cut**2*g/(g-1.))/v
    x=k[:,None]*val[1:]
    weight=w*np.exp(-.5*np.log1p(x).sum(axis=1))
    neg=-weight@(x/(1.+x))
    sub=(vec[:,1:]*neg)@vec[:,1:].T-neg.sum()*np.outer(a,a)
    matrix=np.zeros((len(d),len(d)))
    matrix[np.ix_(nz,nz)]=sub
    prob=weight.sum()
    if (abs(matrix.trace())>1.e-10 or (matrix**2).sum()*.5>prob*(1.-prob)+1.e-10):
        raise ArithmeticError('second Hermite term')
    return prob,matrix


def independent(p):
    """Union probability when columns are independent."""
    p=np.asarray(p)
    if p.ndim!=1 or (p<0).any() or (p>1.+1.e-13).any() or not np.isfinite(p).all():
        raise ValueError('probabilities')
    if np.max(p)>=1:
        return 1.
    return -np.expm1(np.log1p(-p).sum())


@lru_cache(maxsize=512)
def kleitman(n,diameter):
    """Number of cube vertices in a set with the stated diameter at most."""
    if not 0<=diameter<n:
        raise ValueError('diameter')
    r,o=divmod(diameter,2)
    return (1+o)*sum(comb(n-o,i) for i in range(r+1))


def reference(n,cut):
    """Upper bounds on P(|sum sign * centered contribution| > cut) with fixed error.

    Use a strict comparison to cut. An observed maximum above cut then has a
    tie-inclusive reference p no larger than this bound, in exact arithmetic.
    """
    if n<3 or cut<0. or not np.isfinite(cut):
        raise ValueError('groups or cutoff')
    if cut>sqrt(n-1.):
        return np.zeros(3)
    if cut==0.:
        return np.ones(3)
    x=cut*sqrt(n/(n-1.))
    u=min(1.,x/sqrt(n))
    # Sign sums of a unit vector. log cosh(t sqrt(x)) is concave.
    b=0. if u==1. else (1.-u)*log1p(-u)
    mgf=2*exp(-.5*n*((1.+u)*log1p(u)+b))
    diameter=min(n-1,int(max(0.,n-x*x+1.e-10)))
    count=2*kleitman(n,diameter)/(1<<int(n))
    # Jensen replacement by Gaussians for functions with convex second derivative.
    # Upper bound the shifted third moment by a tangent to the Gaussian log density.
    h=max(0.,x-3./x)
    a=8./(sqrt(h*h+16.)+h)
    third=12./sqrt(2.*pi)*exp(.5*(a*a-h*h))/(h+a)**4/(x-h)**3
    return np.minimum(1.,np.array([mgf,count,third])*(1.+1.e-11))


def union_reference(active,cut):
    sizes,counts=np.unique(active,return_counts=True)
    return min(1.,sum(c*reference(int(n),cut).min() for c,n in zip(counts,sizes)))


def cutoff(active,risk):
    """Positive threshold with reference tail at most risk for any nonzero residuals."""
    if not 0.<=risk<1. or np.min(active)<3:
        raise ValueError('reference')
    lo,hi=0.,sqrt(np.max(active)-1.)+1.e-9
    if risk==0.:
        return hi
    for _ in range(54):
        mid=(lo+hi)*.5
        if union_reference(active,mid)>risk:
            lo=mid
        else:
            hi=mid
    hi+=1.e-9
    if union_reference(active,hi)>risk:
        raise ArithmeticError('feasibility')
    return hi


def guarantee(risk,draws,alpha=.05):
    """Lower bound on rejection, given the observed maximum exceeds the threshold."""
    if not 0.<=risk<=1. or not 0.<alpha<1. or draws<0:
        raise ValueError('test details')
    if draws==0:
        return float(risk<=alpha)
    accepted=int(np.floor(alpha*(draws+1)))-1
    return binom.cdf(accepted,draws,risk)

def unique(d):
    if d.ndim!=2:
        raise ValueError('matrix')
    rows,inv=np.unique(d.T,axis=0,return_inverse=True)
    return rows,inv.ravel()


def combine(d,cut,corr=None):
    """Optical predictions. Optional Gaussian correlation shared across the rows."""
    rows,ix=unique(d)
    probs=np.array([tail(a,cut) for a in rows])
    lower=np.array([effective_floor(a,cut) for a in rows])
    equal=2*student.sf(cut,(d>0.).sum(axis=0)-1)
    p=probs[ix]
    if ((lower-probs>1.e-11).any() or (equal-lower[ix]>1.e-11).any()
        or p.min()<=0. or p.max()>=1.):
        raise ArithmeticError('Gaussian tail ordering')
    out=dict(independent=independent(p),leverage=independent(lower[ix]),equal=independent(equal),
             single=p.max(),avg=p.mean(),union=min(1.,p.sum()))
    if corr is None:
        return out
    if (corr.shape!=(len(p),len(p)) or not np.allclose(corr,corr.T)
        or not np.allclose(corr.diagonal(),1.) or np.linalg.eigvalsh(corr).min()<-1.e-8):
        raise ValueError('Gaussian correlation')
    pairs=[quadratic(a,cut) for a in rows]
    alt=np.array([u[0] for u in pairs])
    np.testing.assert_allclose(alt,probs,rtol=1.e-7,atol=1.e-18)
    h=np.stack([u[1].ravel() for u in pairs])
    cross=(h@h.T*.5)[np.ix_(ix,ix)]
    var=p*(1.-p)
    leftover=np.maximum(0.,var-cross.diagonal())
    common=np.outer(p,p)
    cap=np.minimum.outer(p,p)
    simple=np.minimum(cap,common+corr**2*np.sqrt(np.outer(var,var)))
    improved=np.minimum(cap,common+corr**2*cross+corr**4*np.sqrt(np.outer(leftover,leftover)))
    if (improved.min()<-1.e-10 or (improved-simple).max()>1.e-10):
        raise ArithmeticError('pair bounds')
    # Paley-Zygmund for a count and for each singleton.
    for label,matrix in [('rank2',simple),('rank4',improved)]:
        np.fill_diagonal(matrix,p)
        out[label]=max(p.max(),p.sum()**2/matrix.sum())
        if out[label]>out['union']+1.e-9:
            raise ArithmeticError('union bound')
    out['fraction2']=np.median(cross.diagonal()/var)
    return out
