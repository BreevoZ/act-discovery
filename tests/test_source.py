import numpy as np
import pandas as pd
from actx.source_test import stats
from actx.measure import sky_blocks


def test_difference_cluster_score():
    rng=np.random.default_rng(8151)
    n=800
    ra=rng.integers(0,30,n)*7.1+.4
    x=rng.normal(size=(n,2))
    ok=rng.random(n)<.5
    ok[ra==max(ra)]=True
    a=pd.DataFrame(dict(ra=ra,dec=1.,z=.81+.035*rng.random(n),source=1,logM=x[:,0],logN=x[:,1]))
    f=pd.DataFrame(rng.normal(size=(n,2)),columns=['t','r'])
    f['t']+=ok*x[:,0]*2.
    A,B,D=stats(a,f,ok)
    blocks=sky_blocks(a.ra.values,a.dec.values)
    # Small independent check with a single dense interacted fit.
    H=np.eye(len(np.unique(ra)))[np.unique(ra,return_inverse=True)[1].ravel()]
    X=np.column_stack([x,a.z.values,H])
    design=np.column_stack([X,X*ok[:,None]])
    coef=np.linalg.pinv(design)@f.values
    resid=f.values-design@coef
    w=np.linalg.pinv(design)[X.shape[1]:X.shape[1]+2].T
    ww=resid[:,:,None]*w[:,None,:]
    score=np.array([ww[blocks==b].sum(axis=0).ravel() for b in np.unique(blocks)])
    np.testing.assert_allclose(D['B'],coef[X.shape[1]:X.shape[1]+2].T,atol=1.e-10)
    np.testing.assert_allclose(D['score'],score,atol=1.e-10)
    np.testing.assert_allclose(D['cov'],score.T@score*len(score)/(len(score)-1),atol=1.e-11)
    assert 1.6<D['B'][0,0]<2.4
