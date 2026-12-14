import numpy as np
import pandas as pd
import pytest
from actx import racs_survivor_score as s


def test_rank_selection_with_ties_and_folds():
    a=np.tile(np.arange(45.),(2,1))
    a[1]=1.
    f=np.arange(45)%2
    m=s.select(a,f,np.arange(45),[10,20])
    np.testing.assert_equal(np.flatnonzero(m[0,0]),[41,42,43,44])
    np.testing.assert_equal(np.flatnonzero(m[0,1]),[0,1,2,3])
    assert np.all(m[0]<=m[1])
    with pytest.raises(ValueError):
        s.select(a,f,np.arange(45),[0])


def test_exact_subset_means():
    rng=np.random.default_rng(824)
    pr=rng.normal(size=(3,100))
    y=rng.normal(size=(100,9))
    mask=s.select(pr,np.arange(100)%5,np.arange(100),[10,20])
    keep,removed=s.means(y,mask)
    for h,j in np.ndindex(mask.shape[:2]):
        np.testing.assert_allclose(keep[h,j],y[~mask[h,j]].mean(axis=0))
        np.testing.assert_allclose(removed[h,j],y[mask[h,j]].mean(axis=0))


def test_deleted_rows_do_not_change_ranking_or_mean():
    rng=np.random.default_rng(784)
    n=450
    y=rng.integers(0,2,n)
    w=pd.DataFrame(dict(y=y,F=rng.uniform(20,300,n),n_flux=rng.uniform(10,400,n),
                       r1=np.arange(n),D=rng.normal(size=n)))
    x=np.c_[np.ones(n),rng.normal(size=(n,6))]
    f=np.arange(n)%5
    use=y==0
    v=rng.normal(size=(use.sum(),14))
    ok=np.arange(n)%7!=0
    a=s.evaluate(w,use,v,'north',f,x,ok,[10])
    v[~ok[use]]+=100.
    w.loc[~ok,'y']=1-w.loc[~ok,'y']
    w.loc[~ok,'F']=1.e6
    x[~ok]*=20.
    b=s.evaluate(w,use,v,'north',f,x,ok,[10])
    np.testing.assert_allclose(np.stack(list(a.values())),np.stack(list(b.values())))
