import numpy as np
import pandas as pd
import pytest
from actx import cylinder as c


def table(seed=26):
    rng=np.random.default_rng(seed)
    k=300
    return pd.DataFrame(dict(id=np.arange(k)+10**9,block=np.arange(k)//150,
        ra=rng.normal(size=k)*.52%360.,dec=70.+.2*rng.normal(size=k),
        chi=rng.uniform(1000.,1160.,k),weight=rng.uniform(.5,2.,k)))


@pytest.mark.parametrize('r,l,a',[(12.,24.,3.),(6.,12.,0.),(18.,36.,7.5)])
def test_cartesian_candidates(r,l,a):
    t=table()
    grid=c.Grid(t,1000.,r,l)
    observed=grid.evaluate(t,angle=a,workers=2)
    xy=c.coords(t)
    ref=np.stack([c.brute(x,xy,r,l,a) for x in xy])
    np.testing.assert_allclose(observed,ref,rtol=1.e-10,atol=2.e-10)
    np.testing.assert_array_equal(observed,grid.evaluate(t,angle=a,workers=1))
    use=observed[:,0]>=3
    scores=c.evaluate(observed[use])
    assert scores.shape==(use.sum(),3) and np.isfinite(scores).all()


def test_self_and_core():
    df=table().iloc[:5].copy()
    df['chi']=[1000.,1001.,998.,1024.,1030.]
    df['ra']=[0.,.01,359.9,.1,359.95]
    df['dec']=0.
    t=c.Grid(df,998.)
    v=t.evaluate(df.iloc[:1])
    # The object at exactly L is excluded. The inner companion is recorded separately.
    assert list(v[0,[0,6,7]])==[1.,1.,1.]
    u=t.evaluate(df.iloc[:1],same=False)
    assert list(u[0,[0,6,7]])==[1.,2.,1.]
    with pytest.raises(ArithmeticError):
        t.evaluate(df.iloc[:1].assign(id=1))
    with pytest.raises(ValueError):
        c.Grid(df.assign(id=5),998.)


def test_area_support():
    tab=table()
    t=c.Grid(tab,1000.).evaluate(tab)
    mask=np.arange(len(t))<210
    keep,b=c.subset(tab,t,mask=mask,minimum=120)
    np.testing.assert_array_equal(b,[0])
    assert np.all(t[keep,0]>=3)
    assert tab.block.values[keep].max()==0
