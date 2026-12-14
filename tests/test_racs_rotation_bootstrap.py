import numpy as np
from actx import racs_rotation_bootstrap as b


def test_block_multiplicity():
    rng=np.random.default_rng(5144)
    xy=rng.normal(size=(100,6))
    cell=np.arange(100)%11
    group=np.arange(100)%9
    mult=np.array([1,2,0,1,0,1,3,0,1])
    idx=np.repeat(np.arange(100),mult[group])
    obs=b.refit(cell,xy,11,idx)
    scale=np.sqrt(mult[group])
    direct=np.c_[xy[:,:-1],np.eye(11)[cell]]
    want=np.linalg.lstsq(direct*scale[:,None],xy[:,-1]*scale,rcond=None)[0][0]
    np.testing.assert_allclose(obs,want,atol=1.e-11)
    t=b.draws(cell,xy,group,rng,12)
    assert np.isfinite(t).all() and t.std()>0.
