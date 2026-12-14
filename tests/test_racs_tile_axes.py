import numpy as np
import pandas as pd
from actx import racs_tile_axes as a


def test_cell_average_after_deletion():
    rng=np.random.default_rng(62)
    n=48
    i,j=np.triu_indices(n,1)
    i,j=np.r_[i,j],np.r_[j,i]
    rad=rng.integers(0,9,len(j))
    tiles=rng.integers(0,4,n)
    same=tiles[i]==tiles[j]
    x=rng.normal(size=len(i))
    design,k=a.build(i,j,same,[rad],n)
    for keep in [np.ones(n,bool),tiles!=1,np.arange(n)%3!=1]:
        weight,number,cells=design.weights(keep)
        tab=pd.DataFrame(dict(i=i,s=rad,flag=same,raw=x))
        m=tab[keep[i]&keep[j]].groupby(['i','s','flag']).raw.mean().unstack().dropna()
        v=(m[True]-m[False]).groupby('i').mean()
        assert len(v)==number and len(m)==cells
        np.testing.assert_allclose(v.mean(),weight@x[k],atol=1.e-12)
        assert not np.any(weight[~(keep[i[k]]&keep[j[k]])])


def test_tile_constant_axes_equatorial_example():
    ra=np.array([0.,.3,.61,.91])
    w=pd.DataFrame(dict(ra=ra,dec=0.*ra,tile=[1,1,2,2]))
    p=a.d.pairs(w).directed()
    design,q=a.arrange(w,p)
    angle=np.array([1.,1.,-1.,-1.])
    wt,n,c=design.weights()
    assert n==2 and c==2
    np.testing.assert_allclose(wt@q.relative(angle),2.,atol=1.e-12)
    np.testing.assert_allclose(wt@q.relative(angle**2),0.,atol=1.e-12)
