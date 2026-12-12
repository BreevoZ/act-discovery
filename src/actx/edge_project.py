"""W3c. Match the angular window and eliminate additive endpoints on a restricted pair graph."""
import numpy as np
from scipy.sparse import csr_array
from .geometry import ARCMIN
from .ucenter_kernel import norm2

EDGES=np.r_[np.arange(3.,31.),np.arange(33.,61.,3.),np.arange(65.,121.,5.),np.inf]
BANDS=dict(total=(3.,30.),small=(3.,8.),middle=(8.,15.),large=(15.,30.),far=(30.,60.))


def area(low,high,edges=EDGES):
    left,right=np.where(edges==low)[0].item(),np.where(edges==high)[0].item()
    if high<=low or not np.isfinite(high):
        raise ValueError('Invalid band')
    w=np.zeros(len(edges)-1)
    # Area proportional to the difference of cosines. Use sin products for close edges.
    x=edges[left:right+1]*ARCMIN
    w[left:right]=np.sin((x[1:]+x[:-1])*.5)*np.sin(np.diff(x)*.5)
    return w/w.sum()


def contrast(low,high,edges=EDGES,ref=(60.,120.)):
    return area(low,high,edges)-area(*ref,edges)


def incidence(i,j,n):
    """Unoriented incidence, two ones per row. For cross pairs j carries the vertex offset."""
    i,j=np.asarray(i,int),np.asarray(j,int)
    if i.shape!=j.shape or (i==j).any() or i.min(initial=0)<0 or j.min(initial=0)<0 or \
            i.max(initial=0)>=n or j.max(initial=0)>=n:
        raise ValueError('Invalid endpoints')
    u=np.arange(0,2*len(i)+1,2)
    return csr_array((np.ones(2*len(i)),np.c_[i,j].ravel(),u),shape=(len(i),n))


def complete_solve(R,left):
    """Invert B^T B for the corresponding complete graph, in a fixed gauge."""
    n=len(R)
    if left is None:
        return (R-R.sum(axis=0)/(2.*(n-1)))/(n-2)
    right=n-left
    t=R[:left].sum(axis=0)
    return np.vstack((R[:left]/right,R[left:]/left))-t/(2.*left*right)


def complete_multiply(x,left):
    if left is None:
        return x*(len(x)-2)+x.sum(axis=0)
    a,b=x[:left],x[left:]
    return np.vstack((a*len(b)+b.sum(axis=0),b*len(a)+a.sum(axis=0)))


def solve(R,bad,left,limit=80):
    """Apply a stationary solve that only touches rejected edges. Verify the normal equations."""
    x=complete_solve(R,left)
    for it in range(limit):
        rhs=R+bad.T@(bad@x)
        delta=rhs-complete_multiply(x,left)
        err=abs(delta).max(initial=0.)/max(abs(R).max(initial=0.),1.)
        if err<1.e-13:
            return x,it,err
        x=complete_solve(rhs,left)
    raise ValueError(f'Excluded graph too dense for the complete-graph preconditioner ({err})')


class Projection:
    def __init__(self,degree,rejected,left=None):
        self.left=left
        self.degree=D=np.asarray(degree,float)
        self.bad=rejected
        self.n=len(D)
        self.count=m=D.sum(axis=0)*.5
        if not (D>=0.).all() or len(D)<4 or rejected.shape[1]!=len(D):
            raise ValueError('Invalid incidence')
        expected=self.n*(self.n-1)//2 if left is None else left*(self.n-left)
        if m.sum()+rejected.shape[0]!=expected:
            raise ValueError('Missing or repeated edges')
        U,self.iterations,self.error=solve(D,rejected,left)
        self.U=U
        G=np.diag(m)-D.T@U
        self.G=(G+G.T)*.5
        np.testing.assert_allclose(G.sum(axis=1)/m.sum(),0.,atol=1.e-11)
        # Equilibrate because the last bin can be much more populated than the first.
        root=np.sqrt(np.maximum(m,1.))
        e,v=np.linalg.eigh(self.G/np.outer(root,root))
        if e.min(initial=0.) < -1.e-9:
            raise ValueError('Projection has negative power')
        keep=e>1.e-10
        self.rank=int(keep.sum())
        self.condition=e[keep].max()/e[keep].min() if keep.any() else np.inf
        L=v[:,keep]/root[:,None]
        self.inv=(L/e[keep])@L.T

    def weights(self,g):
        h=self.inv@g
        if not np.allclose(self.G@h,g,atol=2.e-9,rtol=2.e-9):
            raise ValueError('Unsupported angular contrast')
        return h,self.U@h

    def project(self,raw,vertex):
        # Z^T M s from the unadjusted separation histogram and the endpoint sums.
        return raw-self.U.T@vertex

    def estimate(self,g,score):
        v,u=self.weights(g)
        return v@score,g@v


def vertex_scores(X,Y,alpha,bad):
    """Sum of s_ij along all allowed pairs incident on each endpoint. No centering assumption."""
    weighted=X*alpha
    if Y is None:
        z=weighted@(X.sum(axis=0))-(weighted*X).sum(axis=1)
        all_x=X
    else:
        z=np.r_[weighted@Y.sum(axis=0),Y@weighted.sum(axis=0)]
        all_x=np.vstack((X,Y))
    i,j=bad.indices.reshape(-1,2).T
    lost=(all_x[i]*all_x[j])@alpha
    return z-bad.T@lost


def mark_noise(X,Y,alpha):
    """Factor multiplying squared edge norm in the exact joint-assignment variance."""
    n=len(X)
    A=X.T@X
    w=np.outer(alpha,alpha)
    if Y is None:
        return norm2((A*A*w).sum(),(X*X)@alpha)/(n*(n-3))
    return (A*(Y.T@Y)*w).sum()/((n-1)*(len(Y)-1))
