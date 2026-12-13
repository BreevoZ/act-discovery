import numpy as np
import pandas as pd
from actx import cmass_project as cp


def test_exact_groups_and_offsets():
    rng=np.random.default_rng(58)
    n=1200
    d=pd.DataFrame(dict(block=np.repeat([11040,11041],600),north=True,ntile=rng.integers(1,5,n),
                        tracer=1,z=rng.uniform(1.21,1.58,n),C=rng.integers(1,5,n),fraction=.94))
    v,count,active,h=cp.cg.rl.lr.strata(d)
    x=rng.normal(size=(n,9))
    u=cp.centered(x,h)
    np.testing.assert_allclose(np.bincount(h,u[:,3]),0.,atol=1.e-12)
    a=cp.quantities(d,x)
    perturb=rng.normal(0,50.,size=(h.max()+1,9))[h]
    b=cp.quantities(d,x+perturb)
    np.testing.assert_allclose(a['scatter'],b['scatter'],atol=2.e-10)
    m=v-1.
    for i,k in enumerate(a['block']):
        ok=d.block.values==k
        np.testing.assert_allclose(a['scatter'][i,-1,:-1],m[ok]@x[ok])
        np.testing.assert_equal(a['sizes'][i,1],active[ok].sum())
