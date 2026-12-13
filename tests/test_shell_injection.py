import numpy as np
from actx import shell_injection as z
from actx.inference import holm


def test_holm():
    rng=np.random.default_rng(5326)
    p=rng.uniform(0,.15,(100,4))
    np.testing.assert_array_equal(z.decisions(p),np.stack([holm(r)<=.05 for r in p]))


def test_grids():
    rng=np.random.default_rng(14305)
    n=rng.integers(10,300,size=(25,4))
    y=rng.normal(size=(25,3,4))*1.e-4
    a=np.ones((25,6,3,4))
    a[:,0]=0.
    t=z.simulate(n,a,y,256)
    assert (t.loc[t.scenario!='null','all_rejection']==1).all()
    assert (t.loc[t.scenario=='null','any_rejection']<.13).all()
