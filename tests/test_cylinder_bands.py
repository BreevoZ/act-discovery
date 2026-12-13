import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from actx import cylinder_bands as m


def cluster():
    rng=np.random.default_rng(625)
    n=80
    ra=(.1+rng.normal(size=n)*.26)%360.
    return pd.DataFrame(dict(ra=ra,dec=rng.normal(size=n)*.15,chi=rng.uniform(1200,1250,n),
          weight=rng.uniform(.1,2.,n),id=np.arange(n),z=rng.uniform(.39,.53,n)))


def test_exact_parent_counts_and_spherical_bins():
    tab=cluster()
    grid=m.c.Grid(tab,tab.chi.min(),np.sqrt(1.2)*m.c.R,m.c.L)
    opt=m.observed(tab,grid,3)
    ref=m.c.coords(tab)
    z=tab.z.values
    cat=m.catalog(tab,cKDTree(ref[:,:3]),z)
    for i,row in enumerate(ref):
        np.testing.assert_array_equal(m.brute(row,ref),opt[i,:13])
        np.testing.assert_array_equal(m.brute(row,ref[:,:3],z[i],z),cat[i])
    t=m.c.Grid(tab,tab.chi.min()).evaluate(tab)
    np.testing.assert_array_equal(opt[:,1:11].sum(axis=1),t[:,0])
    np.testing.assert_array_equal(opt[:,0],t[:,6])
    np.testing.assert_allclose(opt[:,13],t[:,0]*t[:,1],atol=1.e-10)


def test_outer_and_inner_assignments():
    x=np.array([-.75,-.01,0.,.0001,.19999,.2,.79999,.8,.9999,1.,1.199999999,1.2])
    np.testing.assert_array_equal(m.band(x),[0,0,1,1,2,3,8,9,10,11,12,13])
    rings=m.area_variable(np.sqrt(m.INNER)*np.ones(5),np.arange(1000.,1005.))
    np.testing.assert_allclose(rings,0.,atol=1.e-12)


def test_middle_and_edge_contrast():
    import pytest
    from actx import cylinder_band_stats as s
    x=np.arange(13,dtype=float)**2
    y=s.combine(x)
    np.testing.assert_equal(y[-6:-3],[2.5,np.mean(x[3:9]),.5*(81.+100.)])
    np.testing.assert_equal(y[-2],x[3:9].mean()-x[[1,2,9,10]].mean())
    np.testing.assert_allclose(s.combine(x[1:11],False)[-5:],y[-6:-1])
    with pytest.raises(ValueError):
        s.combine(x[:11])


def test_ratio_and_empty_count_slices():
    from actx import cylinder_band_stats as s
    rng=np.random.default_rng(276)
    size=np.zeros((9,len(m.COUNTS)),int)
    size[:,-1]=rng.integers(6,17,len(size))
    size[3,-1]=0
    raw=rng.normal(size=(9,len(m.COUNTS),4,10))
    raw[3,-1]=0.
    data=dict(block=np.arange(9),size=size,raw=raw)
    rows=list(s.benchmark(data))
    assert len(rows)==15 and rows[0]['areas']==8
    n=size[:,-1].sum()
    np.testing.assert_allclose(rows[0]['change'],(raw[:,-1,2,0]-raw[:,-1,3,0]).sum()/n)
