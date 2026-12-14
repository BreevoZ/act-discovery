import numpy as np
import pandas as pd
from actx import racs_survivor_score_fields as q


def test_withhold_fields_and_arbitrary_deletions():
    rng=np.random.default_rng(947)
    n=450
    y=rng.integers(0,2,n)
    a=pd.DataFrame(dict(ra=rng.uniform(0.,360.,n),tile=np.arange(n)%33,p_field=np.arange(n)%25,
               y=y,r1=np.arange(n),F=rng.uniform(20.,300.,n),n_flux=rng.uniform(12.,400.,n)))
    x=np.c_[np.ones(n),rng.normal(size=(n,7))]
    use=y==0
    values=rng.normal(size=(use.sum(),14))
    for case in ['tile','p_field']:
        fold=q.folds(a,case)
        for field in np.unique(a[case]):
            assert len(np.unique(fold[a[case]==field]))==1
        ok=a.tile.values!=4
        res=q.contrast(a,use,values,'north',fold,x,ok)
        u=q.s.evaluate(a,use,values,'north',fold,x,ok,[10])
        np.testing.assert_allclose(res[0]-res[1],u[10,'full','F'][1],atol=1.e-12)
