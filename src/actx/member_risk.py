"""Honest geographic regression and exact deletion of training/test sufficient statistics."""
from itertools import combinations
import numpy as np
import pandas as pd
from .sky_fit import FOLDS,fold,train
from .measure import sky_blocks
from .neighbor_stats import summary

MODELS={'base':'zm','count':'zn','extended':'zmn','full':'zmnrb'}
PENALTY=1.e-4


def features(a,variables):
    columns={'z':(a.z.values-.9)/.2,'m':(a.logM.values-.2)/.25,
             'n':(a.logN.values-1.2)/.5,'r':(a.S.values+.15)/.05,
             'b':(a.bcg.values-11.6)/.4}
    X=[np.ones(len(a))]
    terms=[columns[k] for k in variables]
    X.extend(t**p for p in [1,2,3] for t in terms)
    X.extend(x*y for x,y in combinations(terms,2))
    if 'n' in variables:
        X.append((a.Ngal.values==6).astype(float))
    return np.stack(X,axis=1)


def partial(G,indices,groups,ncells):
    """Return the total Gram and all exact leave-cell-out Grams."""
    X=G[indices]
    b=groups[indices]
    order=np.argsort(b,kind='stable')
    X=X[order]
    counts=np.bincount(b,minlength=ncells)
    offsets=np.r_[0,counts.cumsum()]
    hist=np.zeros((ncells+1,X.shape[1],X.shape[1]))
    for j in np.flatnonzero(counts):
        q=X[offsets[j]:offsets[j+1]]
        hist[j+1]=q.T@q
    return hist.sum(axis=0)-hist


def ridge(G,p,penalty):
    T=G[:,:p,:p].copy()
    j=np.arange(1,p)
    T[:,j,j]+=penalty*G[:,0,0,None]
    if not (G[:,0,0]>=p).all():
        raise ValueError('Insufficient training systems')
    return np.linalg.solve(T,G[:,:p,p:])


def crossfit(a,Y,blocks,which,penalty=PENALTY):
    X=features(a,MODELS[which])
    p=X.shape[1]
    Z=np.column_stack([X,Y])
    b,groups=np.unique(blocks,return_inverse=True)
    groups=groups.ravel()
    m=len(b)
    prediction=np.full_like(Y,np.nan,dtype=float)
    score=np.zeros((m+1,Y.shape[1]))
    n=np.zeros(m+1)
    ra=a.ra.values
    for f in range(FOLDS):
        for source in np.unique(a.source):
            keep=a.source.values==source
            test=keep&(fold(ra)==f)
            if not test.any():
                continue
            training=keep&train(ra,f)
            assert not (training&test).any()
            gram=partial(Z,training,groups,m)
            beta=ridge(gram,p,penalty)
            H=partial(Z,test,groups,m)
            prediction[test]=X[test]@beta[0]
            R=np.concatenate([beta,-np.broadcast_to(np.eye(Y.shape[1]),(m+1,Y.shape[1],Y.shape[1]))],axis=1)
            score+=np.einsum('ibj,ibj->ij',R,H@R)
            n+=H[:,0,0]
    assert np.isfinite(prediction).all() and np.all(n>0.)
    np.testing.assert_allclose(score[0]/n[0],np.mean((Y-prediction)**2,axis=0),rtol=1.e-11)
    np.testing.assert_allclose(n[1:]+np.bincount(groups),len(Y))
    return score/n[:,None],prediction


def risk(a,obs,tag='primary',width=6.,offset=0.,penalty=PENALTY):
    blocks=sky_blocks(a.ra.values,a.dec.values,width,offset)
    dof=len(np.unique(blocks))-1
    output={}
    prediction={}
    Y=obs.values
    for name in MODELS:
        output[name],prediction[name]=crossfit(a,Y,blocks,name,penalty)
    rows=[]
    for left,right in [('base','extended'),('base','count'),('count','extended'),
                       ('base','full'),('extended','full')]:
        A=output[left]
        B=output[right]
        for j,key in enumerate(obs):
            gap=A[:,j]-B[:,j]
            value=summary(gap,dof)
            frac=summary(gap/A[:,j],dof)
            corr=np.corrcoef(prediction[right][:,j],Y[:,j])[0,1]
            rows.append(dict(variant=tag,baseline=left,proposed=right,quantity=key,n=len(a),
                             blocks=dof+1,mse_base=A[0,j],mse_new=B[0,j],correlation=corr,
                             mean_prediction=prediction[right][:,j].mean(),
                             min_prediction=prediction[right][:,j].min(),
                             max_prediction=prediction[right][:,j].max(),
                             fraction=frac['estimate'],fraction_se=frac['se'],**value))
    return pd.DataFrame(rows),prediction
