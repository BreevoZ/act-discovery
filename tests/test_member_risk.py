import numpy as np
import pandas as pd
from actx.member_risk import crossfit,features,MODELS,PENALTY
from actx.sky_fit import fold,train,FOLDS


def test_exact_train_test_deletions():
    rng=np.random.default_rng(992)
    n=1200
    a=pd.DataFrame(dict(ra=rng.random(n)*360,z=rng.uniform(.7,1.1,n),source=rng.integers(1,3,n),
                        logM=rng.uniform(0,.5,n),Ngal=rng.integers(6,25,n),S=rng.normal(-.15,.05,n),
                        bcg=rng.normal(11.6,.12,n)))
    a['logN']=np.log10(a.Ngal)
    Y=rng.normal(size=(n,2))
    blocks=(a.ra.values//24).astype(int)
    for name in ['base','extended','full']:
        mse,pred=crossfit(a,Y,blocks,name)
        x=features(a,MODELS[name])
        for k,cell in enumerate(np.r_[-1,np.unique(blocks)]):
            u=blocks!=cell
            expected=np.zeros_like(Y)
            for source in [1,2]:
                for f in range(FOLDS):
                    use=(a.source.values==source)&u
                    s=use&train(a.ra.values,f)
                    take=use&(fold(a.ra.values)==f)
                    mat=x[s].T@x[s]
                    pen=np.eye(len(mat))*s.sum()*PENALTY
                    pen[0,0]=0.
                    beta=np.linalg.solve(mat+pen,x[s].T@Y[s])
                    expected[take]=x[take]@beta
            np.testing.assert_allclose(mse[k],np.mean((Y[u]-expected[u])**2,axis=0),atol=1.e-12)
            if k==0:
                np.testing.assert_allclose(expected,pred,atol=1.e-11)
