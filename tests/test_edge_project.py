from itertools import permutations
import numpy as np
import pandas as pd
from scipy.sparse import csr_array
import pytest
from actx.edge_accumulate import inputs,accumulate,rejected,reduce_bins,FINE,ARCMIN
from actx.edge_project import Projection,vertex_scores,mark_noise,contrast,EDGES,BANDS
from actx.ucenter_kernel import normalize,centered,quadratic


def catalog(rng,n,rows=12):
    x=centered(rng.normal(size=(n,2)))
    y=centered(rng.normal(size=x.shape))
    # Deliberately remove at least one pair.
    h=pd.DataFrame(dict(ra=np.r_[.1,.11,rng.uniform(1.,4.,n-2)],dec=np.r_[.4,.4,rng.uniform(0.,1.,n-2)]))
    v=(rng.random(size=(rows,n))>.5).astype(float)
    v[np.arange(rows),np.arange(rows)%n]=1.
    return inputs(normalize(csr_array(v)),h,x,y)


@pytest.mark.parametrize('cross',[False,True])
def test_sweep_against_dense(cross):
    rng=np.random.default_rng(655)
    n=94
    first=catalog(rng,n)
    second=catalog(rng,59) if cross else first
    alpha=np.array([.21,.79])
    d,h=accumulate(first,second if cross else None,alpha)
    a,x,u=first
    b,y,v=second
    i,j=np.indices((n,len(y))).reshape(2,-1) if cross else np.triu_indices(n,1)
    chord=np.linalg.norm(x[i]-y[j],axis=1)
    t=2.*np.arcsin(chord*.5)/ARCMIN
    bin_id=np.searchsorted(FINE,t,side='right')-1
    V=np.zeros_like(d)
    np.add.at(V,(i,bin_id),1)
    np.add.at(V,(j+(n if cross else 0),bin_id),1)
    np.testing.assert_equal(V,d)
    Q=centered(a.toarray()).T@centered(b.toarray())/a.shape[0]
    G=Q if cross else 2.*quadratic(Q,np.eye(n))
    product=(u[i]*v[j]).reshape(-1,2,2)@alpha
    expected=np.zeros_like(h)
    np.add.at(expected,bin_id,np.c_[product,G[i,j],G[i,j]*product[:,0]])
    np.testing.assert_allclose(h,expected,atol=1.e-11)
    w,z=reduce_bins(d,h)
    assert w.sum()==2.*(t>=3.).sum()
    assert z.shape==(len(EDGES)-1,4)
    for limits in BANDS.values():
        g=contrast(*limits)
        np.testing.assert_allclose(g.sum(),0.,atol=1.e-13)
        np.testing.assert_allclose(abs(g).sum(),2.,atol=1.e-13)


@pytest.mark.parametrize('cross',[False,True])
def test_constrained_edges_and_noise(cross):
    rng=np.random.default_rng(563)
    n=5
    first=catalog(rng,n)
    second=catalog(rng,4) if cross else first
    a,x,u=first
    b,y,v=second
    alpha=np.array([.37,.63])
    d,h=accumulate(first,second if cross else None,alpha)
    i,j=np.indices((n,len(y))).reshape(2,-1) if cross else np.triu_indices(n,1)
    t=2.*np.arcsin(np.linalg.norm(x[i]-y[j],axis=1)*.5)/ARCMIN
    ok=t>=3.
    g=np.array([1.,-1.])
    cut=120. if cross else 30.
    Z=np.column_stack([t[ok]<cut,t[ok]>=cut]).astype(float)
    i,j=i[ok],j[ok]
    D,R=reduce_bins(d,h,edges=np.array([3.,cut,np.inf]))
    bad=rejected(x,y if cross else None)
    B=np.zeros((len(i),n+len(y) if cross else n))
    B[np.arange(len(i)),i]=1.
    B[np.arange(len(j)),j+(n if cross else 0)]=1.
    P=Projection(D,bad,n if cross else None)
    M=np.eye(len(i))-B@np.linalg.pinv(B)
    np.testing.assert_allclose(P.G,Z.T@M@Z,atol=1.e-10)
    potential,vertex=P.weights(g)
    W=Z@potential-B@vertex
    np.testing.assert_allclose(B.T@W,0.,atol=1.e-10)
    np.testing.assert_allclose(Z.T@W,g,atol=1.e-10)
    target=np.r_[g,np.zeros(B.shape[1])]
    np.testing.assert_allclose(W,np.linalg.lstsq(np.c_[Z,B].T,target,rcond=None)[0],atol=1.e-11)
    xi=np.array([.3,-.01])
    np.testing.assert_allclose(W@(Z@xi+B@rng.normal(size=B.shape[1])),g@xi,atol=1.e-10)
    X,Y=u[:,:2],v[:,:2]
    vertex=vertex_scores(X,Y if cross else None,alpha,bad)
    s=(X[i]*Y[j])@alpha
    np.testing.assert_allclose(vertex,B.T@s,atol=1.e-10)
    estimate,norm=P.estimate(g,P.project(R[:,0],vertex))
    np.testing.assert_allclose([estimate,norm],[W@s,W@W],atol=1.e-10)
    # The centered marks are assigned jointly across their two anchors.
    var=norm*mark_noise(X,Y if cross else None,alpha)
    out=[]
    for idx in permutations(range(n)):
        xx=X[list(idx)]
        if cross:
            for key in permutations(range(len(Y))):
                out.append(W@((xx[i]*Y[list(key)][j])@alpha))
        else:
            out.append(W@((xx[i]*xx[j])@alpha))
    np.testing.assert_allclose([np.mean(out),np.var(out)],[0.,var],atol=1.e-11)


def test_unsupported_graph_is_rejected():
    first=catalog(np.random.default_rng(563),5)
    d,h=accumulate(first,None,np.array([.37,.63]))
    D,R=reduce_bins(d,h,edges=np.array([3.,120.,np.inf]))
    assert D[:,1].sum()==0
    with pytest.raises(ValueError,match='Unsupported'):
        Projection(D,rejected(first[1],None)).weights(np.array([1.,-1.]))
