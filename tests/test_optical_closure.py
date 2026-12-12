import numpy as np
import pandas as pd
from actx.optical_closure import reconcile,regress,features
from actx.matched_rank import groups


def test_overidentification_and_derivative():
    rng=np.random.default_rng(8107)
    X=np.array([[.14,0.,.21,.14],[0.,.09,.12,.17]])
    slope=rng.normal(size=(5,2))
    a=np.vstack([X,slope@X])
    perturb=rng.normal(size=(20,7,4))*.01
    b,db,r,s=reconcile(a,perturb)
    np.testing.assert_allclose(slope,b)
    np.testing.assert_allclose(r,0.,atol=3.e-16)
    a+=rng.normal(size=a.shape)*.03
    _,db,r,s=reconcile(a,perturb)
    for d,u,v in zip(perturb,db,s):
        p,x,j,y=reconcile(a+1.e-5*d,perturb)
        m,x,k,y=reconcile(a-1.e-5*d,perturb)
        np.testing.assert_allclose((p-m)/2.e-5,u,atol=1.e-10)
        np.testing.assert_allclose((j-k)/2.e-5,v,atol=1.e-10)


def test_regression_within_strata():
    rng=np.random.default_rng(8179)
    n=3500
    a=pd.DataFrame(dict(ra=rng.integers(0,20,n)*13.,dec=0.,source=rng.integers(1,3,n),
             z=.75+rng.uniform(-.005,.005,n),Ngal=rng.integers(6,12,n),
             bcg=rng.normal(size=n)+11.4,logM=rng.normal(size=n)*.2,logR=rng.normal(size=n)))
    b,g=groups(a)
    f=features(a)
    assert len(f)==21
    x=np.column_stack(list(f.values()))
    B=rng.normal(size=(x.shape[1],3))
    y=x@B+rng.normal(size=(g.max()+1,3))[g]
    t,s=regress(a,x,y,b,np.unique(b))
    np.testing.assert_allclose(t,B,atol=1.e-9)
    np.testing.assert_allclose(s,0.,atol=1.e-9)
