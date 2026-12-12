"""W3b2. U-centered within-tracer quadratic forms, rectangular cross-power and linear variance.

All conditional variances assume uniform permutations of the complete vector of marks
over angles within a cell. They do not assume exchangeability for physical inference.
"""
from dataclasses import dataclass
import numpy as np
from .tracer_sky import bands


def responses(z,w,z0):
    """Centered mark per angular sample. The normalization is fixed across directions."""
    b=bands(z,z0)*w[:,None,None]
    total=b.sum(axis=2)
    size=total.sum(axis=0)
    mean=size/len(w)
    p=np.divide(b[:,:,0].sum(axis=0),size,out=np.zeros_like(size),where=size>0.)
    use=(mean>0.)&(p>0.)&(p<1.)
    x=(b[:,:,0]-p*total)/np.where(use,mean,1.)
    x[:,~use]=0.
    # Remove only numerical drift. For a valid anchor the analytical mean is zero.
    if abs(x.mean(axis=0)).max(initial=0.)>1.e-9:
        raise ValueError('Spectral marks failed centering')
    return x-x.mean(axis=0),use,p,mean


def normalize(W):
    """Make an aperture membership matrix row stochastic."""
    k=np.asarray(W.sum(axis=1)).ravel()
    if not (k>0).all():
        raise ValueError('Empty aperture')
    P=W.tocsr(copy=True).astype(float,copy=False)
    P.data*=np.repeat(1./k,np.diff(P.indptr))
    return P


def adjust(total,diag,trace,other,n):
    """Apply the U-centering identity for matrices with zero row and column sums."""
    if n<4:
        raise ValueError('At least four objects required')
    return total-n/(n-2)*diag+(trace/((n-1)*(n-2)))*other


def norm2(total,diagonal):
    """Squared norm of a U-centered kernel given its original norm and diagonal."""
    n=len(diagonal)
    tr=diagonal.sum()
    val=adjust(total,diagonal@diagonal,tr,tr,n)
    if val < -1.e-12*max(1.,total):
        raise ValueError('Negative squared projected norm')
    return max(0.,val)


@dataclass
class Aperture:
    """Sufficient geometry for a centered covariance over m uniform directions."""
    gram: np.ndarray
    diagonal: np.ndarray
    norm: float

    @classmethod
    def of(cls,P):
        m,n=P.shape
        v=np.asarray(P.mean(axis=0)).ravel()
        diag=np.asarray(P.multiply(P).sum(axis=0)).ravel()/m-v*v
        # Center the direction-by-direction Gram matrix, avoiding an n by n matrix.
        G=(P@P.T).toarray()
        avg=G.mean(axis=0)
        G=(G-avg-avg[:,None]+avg.mean())/m
        return cls(G,diag,norm2(np.einsum('ij,ij',G,G),diag))

    def auto(self,naive,X):
        square=X*X
        d=self.diagonal
        return adjust(naive,d@square,d.sum(),square.sum(axis=0),len(d))


def centered(Y):
    return Y-Y.mean(axis=0)


def sky_kernel(P,X,weights,geometry=None):
    """Two tracers, same directions. Return all anchor covariances and aggregate null variances."""
    if len(P)!=2 or len(X)!=2 or P[0].shape[0]!=P[1].shape[0]:
        raise ValueError('Expected two aligned samples')
    if geometry is None:
        geometry=[Aperture.of(p) for p in P]
    if len(weights)!=X[0].shape[1] or not np.isclose(weights.sum(),1.) or weights.min()<0.:
        raise ValueError('Invalid anchor weights')
    r,e=[centered(p@x) for p,x in zip(P,X)]
    rr=(r*r).mean(axis=0)
    re=(r*e).mean(axis=0)
    ee=(e*e).mean(axis=0)
    a,b=geometry
    t,u=X
    values=np.stack([a.auto(rr,t),re,b.auto(ee,u),rr,re,ee],axis=1)
    g=[x.T@x for x in X]
    w=np.outer(weights,weights)
    def variance(z,x,C):
        n=len(x)
        diagonal=(x*x)@weights
        size=norm2((C*C*w).sum(),diagonal)
        return 2.*z.norm*size/(n*(n-3))
    cross=np.einsum('ij,ij',a.gram,b.gram)*(g[0]*g[1]*w).sum()/((len(t)-1)*(len(u)-1))
    return values,np.array([variance(a,t,g[0]),cross,variance(b,u,g[1])])


def linear_variance(P,X,index,net):
    """Optical assignment variance. Joint across all redshift anchors and overlapping apertures."""
    f=np.zeros((len(net),X.shape[1]))
    f[np.arange(len(net)),index]=net
    C=centered(P.T@f)
    return ((C.T@C)*(X.T@X)).sum()/(len(X)-1)


def quadratic(A,x):
    """Independent dense projection for tests. Discard the self-pairs before U-centering."""
    h=A.copy()
    np.fill_diagonal(h,0.)
    n=len(h)
    u=h.sum(axis=0)/(n-2)
    Q=h-u-u[:,None]+u.sum()/(n-1)
    np.fill_diagonal(Q,0.)
    return x.T@Q@x
