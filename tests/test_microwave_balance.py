import numpy as np
from actx import microwave_balance_stats as b


def test_all_ordered_pairs_of_distinct_fields():
    rng=np.random.default_rng(5752)
    ng=np.array([4,6,5,3])
    lab=np.repeat(np.arange(4),ng)
    n=ng.sum()
    plus=rng.normal(size=(n,3))
    minus=rng.normal(size=(n,3))
    totals=[]
    for j in range(4):
        z=minus if j==1 else plus
        totals.append(z[lab==j].sum(axis=0))
    alt=np.array([minus[lab==j].sum(axis=0) for j in [2,3]])
    for p in [(0.,0.),(.4,.4),(.5,0.),(0.,2.)]:
        w,x=b.local(ng[None,:,None].astype(float),np.array(totals)[None,:,None],
                    alt[None,:,None],p)
        a=np.array([1.,0.,-p[0],-p[1]])[lab]
        d=np.array([0.,1.,-p[0],-p[1]])[lab]
        pair=np.outer(a,d)
        np.fill_diagonal(pair,0.)
        expected=np.einsum('ij,ijk->k',pair,plus[:,None]-minus[None,:])/n
        np.testing.assert_allclose(w[0,0],pair.sum()/n,atol=1.e-12)
        np.testing.assert_allclose(x[0,0],expected,atol=1.e-12)


def test_constant_gradient_cancels():
    rng=np.random.default_rng(28713)
    n=rng.integers(1,22,(10,4,2)).astype(float)
    field=rng.normal(size=(10,1,2,10))
    sums=field*n[...,None]
    _,z=b.local(n,sums,sums[:,2:])
    np.testing.assert_allclose(z,0.,atol=1.e-13)


def test_rotations_of_reference_aperture():
    e=b.e
    col=np.array([1,14,43,25])
    row=np.array([222,7157,7560,10127])
    p=e.a.box(col,row)
    z=[np.random.default_rng(77).normal(size=len(p['j']))]
    v,odd=e.balanced_control(p,z,len(col))
    for ax in [0,1]:
        for sign in [-1.,1.]:
            raw=[]
            for cross in [-1.,1.]:
                x,y=(sign,cross) if ax==0 else (cross,sign)
                raw.append(e.a.measure(p,np.full(4,x),np.full(4,y),z)[...,1+ax])
            np.testing.assert_allclose(np.mean(raw,axis=0),v[...,ax]+sign*odd[...,ax+1],atol=1.e-12)
