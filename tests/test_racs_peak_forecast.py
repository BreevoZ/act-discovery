import numpy as np
from scipy.special import expit
from actx import racs_peak_forecast as a


def test_paired_gains_in_both_units():
    eta=np.array([[-1.,.1],[1.,.2],[0.,-.3],[.5,1.]])
    y=np.array([0,1,0,1])
    all_rows=np.ones(len(y),bool)
    direct=a.summarize(eta,y,[all_rows,y>0],[(1,0),(0,1)])
    p=expit(eta)
    loss=-np.log(np.where(y[:,None]>0,p,1.-p))
    for j,k in enumerate([all_rows,y>0]):
        want=[np.mean(loss[k,0]-loss[k,1]),np.mean((y[k]-p[k,0])**2-(y[k]-p[k,1])**2)]
        np.testing.assert_allclose(direct[j,0],np.array(want)*1000.)
        np.testing.assert_allclose(direct[j,0],-direct[j,1])


def test_test_labels_cannot_change_their_own_fold():
    rng=np.random.default_rng(12271)
    n=200
    x=np.c_[np.ones(n),rng.normal(size=(n,6))]
    y=rng.integers(2,size=n).astype(float)
    fold=np.arange(n)%5
    keep=np.arange(n)%11!=7
    pred,warm=a.f.predict([x],y,fold,keep)
    for g in range(5):
        y2=np.where(fold==g,1.-y,y)
        other,_=a.f.predict([x],y2,fold,keep,warm)
        test=fold[keep]==g
        np.testing.assert_allclose(other[test],pred[test],atol=1.e-7)
