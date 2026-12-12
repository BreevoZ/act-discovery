import numpy as np
from actx.sky_fit import fit,NCOL,FOLDS,train,fold
from actx.sky_jack import coefficients,compress,covariance,fit_delete
from actx.bridge_stats import scores


def test_fit_with_correlations():
    rng=np.random.default_rng(9477)
    X=rng.normal(size=(800,NCOL))
    truth=rng.uniform(.2,3.,size=(NCOL,3))
    truth[:,2]-=1.2
    all_pixels=np.column_stack([X,X@truth])
    beta=fit(all_pixels.T@all_pixels)
    np.testing.assert_allclose(beta,truth,atol=2.e-7)
    X[:,0]*=-1
    flipped=np.column_stack([X,all_pixels[:,NCOL:]])
    signed=fit(flipped.T@flipped,'signed')
    pos=fit(flipped.T@flipped)
    assert signed[0,0]<0 and pos[0,0]==0
    tied=fit(flipped.T@flipped,'tied')
    np.testing.assert_equal(*np.split(tied,2))
    narrow=fit(flipped.T@flipped,'narrow')
    np.testing.assert_equal(narrow[2::3],0.)


def test_geographic_refit_vs_direct():
    rng=np.random.default_rng(658952)
    ra=np.arange(1,360,12.)
    blocks=np.arange(len(ra))//2
    cells=np.union1d(blocks,[36])
    A=rng.normal(size=(len(ra),180,NCOL+3))
    g=A.swapaxes(1,2)@A
    result=fit_delete(dict(gram=g,ra=ra),blocks,cells)
    for f in range(FOLDS):
        m=train(ra,f)
        assert not np.any(m&(fold(ra)==f))
        for b in [0,2,36]:
            direct=fit(g[m&(blocks!=b)].sum(axis=0),nmap=1)[:,0]
            idx=1+np.searchsorted(cells,b)
            np.testing.assert_allclose(result[idx,f],direct,atol=1.e-12)


def test_delete_one_balancing_vs_direct():
    rng=np.random.default_rng(79416)
    n=300
    labels=rng.integers(0,40,n)
    blocks=rng.integers(0,14,n)
    levels=np.unique(blocks)
    near=rng.uniform(size=n)>.3
    w=rng.uniform(.4,3.,size=n)
    y=rng.normal(size=(n,3))
    _,_,_,weight,_=scores(labels,near,w,y)
    s=dict(cell=labels,w=w,near=near,weight=weight)
    a=coefficients(s,blocks,levels)
    expected=[]
    for b in [-1,*levels]:
        use=blocks!=b
        x=np.unique(labels[use],return_inverse=True)[1]
        expected.append(scores(x,near[use],w[use],y[use])[0])
    np.testing.assert_allclose(a@y,expected,atol=1.e-15)
    X=rng.normal(size=(n,6,NCOL))
    folds=rng.integers(0,FOLDS,n)
    u=compress(X,folds,a)
    beta=rng.normal(size=(len(levels)+1,FOLDS,NCOL))
    out=np.einsum('bqfj,bfj->bq',u,beta)
    direct=np.asarray([r@np.einsum('iqj,ij->iq',X,b[folds]) for r,b in zip(a,beta)])
    np.testing.assert_allclose(out,direct,atol=1.e-12)
    np.testing.assert_allclose(covariance(out),np.cov(direct[1:].T)*(len(levels)-1)**2/len(levels))
