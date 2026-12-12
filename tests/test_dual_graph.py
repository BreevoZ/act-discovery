from itertools import permutations
import numpy as np
import pytest
from actx.dual_radial import Radial,NEAR,REMOTE,TARGET,DISTANT,BINS
from actx.edge_project import Projection,incidence
from actx.proximity import accumulate,xyz,rejected
from actx.dual_fields import combine


def edges(n,m):
    return np.triu_indices(n,1) if m is None else np.indices((n,m)).reshape(2,-1)


def incidence_matrix(i,j,n,m):
    D=np.zeros((len(i),n if m is None else n+m))
    D[np.arange(len(i)),i]=1.
    D[np.arange(len(i)),j if m is None else n+j]=1.
    return D


@pytest.mark.parametrize('cross',[False,True])
def test_restricted_identity_and_derivative(cross):
    rng=np.random.default_rng(4027)
    n=6
    m=4 if cross else None
    x=np.array([.001,.009,.026,.044,.067,.111])
    y=np.array([.002,.025,.06,.09]) if cross else None
    zb=np.array([.015,.041,np.inf])
    g=np.array([[1.],[-1.]])
    u=rng.uniform(.3,1.5,n)
    v=rng.uniform(.3,1.5,m) if cross else None
    R=Radial(x,y,u,v,zb,g)
    i,j=edges(n,m)
    q=(R.weights(i,j))[:,0]
    Z=np.abs(x[i]-(x if y is None else y)[j])
    D=incidence_matrix(i,j,n,m)
    band=Z>=zb[0]
    V=np.c_[band&(Z<zb[1]),Z>=zb[1]].astype(float)
    np.testing.assert_allclose(D.T@q,0.,atol=1.e-10)
    np.testing.assert_allclose(V.T@q,g[:,0],atol=1.e-10)
    np.testing.assert_equal(q[~band],0.)
    np.testing.assert_allclose(R.norm[0,0],q@q)
    # Explicit weighted minimum in the radial graph.
    weight=np.sqrt(u[i]*(u if v is None else v)[j])
    B=np.c_[V,D][band]*weight[band,None]
    reference=np.linalg.lstsq(B.T,np.r_[g[:,0],np.zeros(D.shape[1])],rcond=None)[0]
    np.testing.assert_allclose(q[band],reference*weight[band],atol=1.e-10)
    # Arbitrary nontrivial angular graph with two forbidden edges.
    ok=np.arange(len(i))>1
    t=(rng.uniform(size=len(i))>.5)
    W=np.c_[t,~t].astype(float)
    A=Projection(D[ok].T@W[ok],incidence(i[~ok],j[~ok]+(n if cross else 0),D.shape[1]),n if cross else None)
    b,a=A.weights(g[:,0])
    h=(W@b-D@a)*ok
    np.testing.assert_allclose(D.T@h,0.,atol=1.e-10)
    np.testing.assert_allclose(W.T@h,g[:,0],atol=1.e-10)
    # Each permutation of vertices is different. Never permute individual edges.
    p=np.array(list(permutations(range(n))))
    if m is not None:
        r=np.array(list(permutations(range(m))))
        p,r=np.repeat(p,len(r),axis=0),np.tile(r,(len(p),1))
    else:
        r=p
    Q=np.zeros((n,m or n))
    L=np.zeros_like(Q)
    H=np.zeros_like(Q)
    Q[i,j]=q
    L[i,j]=V[:,0]
    H[i,j]=~band
    if m is None:
        Q=Q+Q.T
        L=L+L.T
        H=H+H.T
    left,right=p[:,i],r[:,j]
    T=R.dim*(Q[left,right]@h)
    sensitivity=L[left,right]@W[:,0]
    excluded=H[left,right]@W[:,0]
    arbitrary=(L[left,right]@(W[:,0]+D@rng.normal(size=D.shape[1])))
    np.testing.assert_allclose([T.mean(),T.var(),np.mean(T*sensitivity),np.mean(T*excluded),
                                np.mean(T*arbitrary)],[0.,R.dim*(q@q)*(h@h),1.,0.,1.],atol=1.e-9)


@pytest.mark.parametrize('cross',[False,True])
def test_fast_contraction(cross):
    rng=np.random.default_rng(915)
    def sample(n):
        a=xyz(rng.uniform(0.,2.,n),rng.uniform(0.,2.,n))
        w=rng.uniform(.3,2.,size=n)
        w[:4]=0.
        z=rng.uniform(.31,.53,n)
        return np.c_[a,z,w,w]
    x=sample(82)
    y=sample(103) if cross else None
    G,U,H,J=accumulate(x,y,edges=np.array([3.,45.,np.inf]),cuts=BINS[1:-1],min_z=REMOTE[0])
    n,m=len(x),len(y) if cross else None
    i,j=edges(n,m)
    bad=rejected(x[:,:3],None if not cross else y[:,:3])
    P=Projection(G,bad,n if cross else None)
    k=np.array([[1.],[-1.]])
    t=np.linalg.norm(x[i,:3]-(y if cross else x)[j,:3],axis=1)
    bin_id=np.searchsorted([3.,45.],np.rad2deg(2*np.arcsin(t*.5))*60.,side='right')-1
    W,D=P.weights(k[:,0])
    h=(W[bin_id]-D[i]-D[j+(n if cross else 0)])*(bin_id>=0)
    for bands,g,A in [(NEAR,TARGET,U),(REMOTE,DISTANT,J)]:
        R=Radial(x[:,3],y[:,3] if cross else None,x[:,4],y[:,4] if cross else None,bands,g)
        q=R.weights(i,j)
        v,var,_=combine(P,R,H[...,0],A[...,0],k)
        np.testing.assert_allclose(v[0],R.dim*(h@q),atol=1.e-10)
        np.testing.assert_allclose(R.norm,q.T@q,atol=1.e-13)
        np.testing.assert_allclose(var[0],R.dim*(h@h)*(q*q).sum(axis=0))
        assert abs(q[x[i,4]==0]).max()==0.
