import numpy as np
import pytest
from actx import radio_cluster as c


def test_nearest_spherical_wrap_and_redshift():
    src=c.Catalog(np.array([359.99,20.,18.]),np.array([0.,80.,30.]),np.array([.1,.35,.56]))
    target=c.Catalog(np.array([.01,20.1]),np.array([0.,80.]),np.array([.08,.7]))
    x=c.nearest(target,src)
    np.testing.assert_equal(x.row,[0,1])
    np.testing.assert_allclose(x.dz,[.02,.35])
    np.testing.assert_allclose(x.sep,[1.2,6.*np.cos(np.deg2rad(80))],atol=5.e-7)


def test_catalog_and_anchor_proximity_are_distinct():
    def near(r):
        return c.Closest(np.array(r),np.arange(len(r)),np.zeros(len(r)))
    west=np.array([True,True,True,True,False])
    x=near([10.,9.,1.,10.0001,1.])
    a=near([11.,10.,11.,.1,1.])
    pair=near([5.,6.,6.,4.,2.])
    b=c.regions(west,x,a,pair)
    np.testing.assert_equal(b['X_in']|b['X_out'],west)
    np.testing.assert_equal(b['ACT_in']|b['ACT_out'],west)
    np.testing.assert_equal(b['X_only']|b['X_both'],b['X_in'])
    np.testing.assert_equal(np.flatnonzero(b['X_only']),[1,2])
    np.testing.assert_equal(np.flatnonzero(b['X_strict']),[2])


def test_unmatched_all_anchor_statistics():
    rng=np.random.default_rng(2839)
    n=1331
    b=rng.integers(0,10,n)
    k,d,a=rng.random((3,n))<.42
    y=rng.normal(size=n)
    r=c.all_lrg('test',k,b,d,a,y)[-1]
    def diff(i):
        return y[i&~d].mean()-y[i&~a].mean()
    loo=[diff(k&(b!=j)) for j in np.unique(b)]
    np.testing.assert_allclose(r['value'],diff(k))
    np.testing.assert_allclose(r['se'],3.*np.std(loo))


def test_region_ratios_sparse_cells_use_same_resample_and_separate_denominators():
    rng=np.random.default_rng(4100)
    cells=10000+np.arange(26)
    groups={}
    for k in ['X_in','X_only','X_out']:
        v=rng.uniform(1.,5.,26)
        u=rng.normal(size=26)
        i=rng.choice(26,22,replace=False)
        groups[k]=cells[i],v[i],u[i]
    joint=np.unique(np.concatenate([g[0] for g in groups.values()]))
    n=len(joint)
    rows=c.inference(groups,reps=211,signs=989)
    draws=np.random.default_rng(c.rs.SEED).multinomial(n,np.full(n,1./n),size=211)

    def estimate(key,mult):
        if key is None:
            return 0.
        b,w,t=groups[key]
        cnt=mult[np.searchsorted(joint,b)]
        return cnt@t/(cnt@w)

    for j,((a,b),row) in enumerate(zip(c.PAIRS,rows,strict=True)):
        def diff(mult):
            return estimate(a,mult)-estimate(b,mult)
        value=diff(np.ones(n))
        loo=[diff(joint!=q) for q in joint]
        p=[diff(r) for r in draws]
        np.testing.assert_allclose([row['value'],row['se']],[value,np.sqrt(n-1.)*np.std(loo)])
        np.testing.assert_allclose([row['lo95'],row['hi95']],np.percentile(p,[2.5,97.5]))
        assert 0.<row['p']<=row['holm']<=1.
        assert row['occupied']==22
        assert row['blocks']==n
    with pytest.raises(ValueError):
        c.inference({k:tuple(y[:2] for y in v) for k,v in groups.items()},reps=5,signs=5)
