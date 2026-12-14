"""Held-out identities using individual simulated sky positions."""
import numpy as np
import pytest
from actx import radio_predict as a


def example():
    rng=np.random.default_rng(4018)
    cells=np.r_[14000:14060,15000:15060,16000:16059]
    k=a.K
    groups=rng.integers(0,len(cells),3600)
    y=rng.normal(size=(len(groups),3*k))
    y[:,a.T]+=.8*y[:,:k]+.3*y[:,2*k:]
    gram=a.b.gram(y,groups,len(cells))
    n=gram[:,:1,0]
    s=a.Survey(cells,gram.copy(),{'ref':gram},n,gram[:,:1,1:],['low'])
    return s,groups,y


@pytest.mark.parametrize('guard',[0.,18.])
def test_separation_and_support(guard):
    s,g,y=example()
    f=a.Folds(s.cells,guard=guard)
    d=a.directions(s.cells)
    np.testing.assert_allclose(np.linalg.norm(d,axis=1),1.)
    np.testing.assert_equal(a.p.group(s.cells,(6,0)),s.cells)
    np.testing.assert_equal(f.test.sum(axis=0),1.)
    assert not (f.test*f.train).any()
    h=(f.test.T@f.train)>0
    assert (d@d.T)[h].max()<np.cos(np.deg2rad(guard))
    assert h[0,59]==(guard==0.)


def test_leakage():
    s,group,y=example()
    f=a.Folds(s.cells)
    keep=np.ones(len(s.cells))
    first=a.packed(s,f,keep)[1]
    mask=f.test[0,group].astype(bool)
    y[mask]*=11.
    s.training=a.b.gram(y,group,len(s.cells))
    second=a.packed(s,f,keep)[1]
    np.testing.assert_array_equal(first[0],second[0])
    assert abs(second[1:]-first[1:]).max()>.01
    y[:,a.T]*=17.
    s.training=a.b.gram(y,group,len(s.cells))
    third=a.packed(s,f,keep)[1]
    np.testing.assert_allclose(second[:,:3],third[:,:3])
    np.testing.assert_allclose(second[:,3]*17.,third[:,3])


@pytest.mark.parametrize('delete',[False,True])
def test_individual_loss_and_regression(delete):
    s,g,y=example()
    f=a.Folds(s.cells)
    keep=np.ones(len(s.cells))
    if delete:
        keep[:31]=0.
    weight=a.packed(s,f,keep)[1]
    err,truth,loss=a.scores(s,f,keep)
    residual=[]
    for j in range(len(weight)):
        test=y[(f.test[j,g]*keep[g]).astype(bool)]
        train=y[(f.train[j,g]*keep[g]).astype(bool)]
        target=train[:,a.T]
        co=np.linalg.lstsq(np.column_stack([np.ones(len(train)),train[:,a.IN]]),target,rcond=None)[0]
        np.testing.assert_allclose(weight[j,3],co[1:].T,atol=1.e-11)
        residual.append(test[:,None,a.T]-np.einsum('mkj,nj->nmk',weight[j],test[:,a.IN]))
    v=np.concatenate(residual)
    np.testing.assert_allclose((v**2).mean(axis=0),loss[0]**2,atol=1.e-13)
    np.testing.assert_allclose(v.mean(axis=0),err[0],atol=1.e-13)
    np.testing.assert_allclose(y[keep[g]>0][:,a.T].mean(axis=0),truth[0],atol=1.e-13)
