import numpy as np
import pandas as pd
import pytest
from actx import radio_act_transfer as h

a=h.a


def test_wraparound_and_held_id_audit():
    ra=np.array([359.95,359.75,.05,17.89,18.05,18.12,90.])
    k=a.trim(ra,0)
    np.testing.assert_equal(k,[False,True,False,False,False,True,False])
    np.testing.assert_equal(a.trim(ra,0,(6,0)),[False,True,False,True,True,True,True])
    c=type('Fake',(),{'row':np.arange(14).reshape(7,2)})
    v=pd.DataFrame(dict(sumss=[0],nvss=[3]))
    with pytest.raises(ValueError):
        a.verify_ids(c,k,v)
    a.verify_ids(c,~k&False,v)


def test_within_cell_estimate_matches_dummy_fit():
    rng=np.random.default_rng(461)
    cells=rng.integers(0,8,310)
    x=np.c_[rng.integers(0,2,len(cells)),rng.normal(size=len(cells))]
    x[cells==0,0]=1.
    y=np.c_[.01*cells+x[:,1]+.08*x[:,0],rng.normal(size=len(cells))]
    fit,stats=a.contrast(x,y,cells)
    truth=np.linalg.lstsq(np.c_[x,np.eye(8)[cells]],y,rcond=None)[0][0]
    np.testing.assert_allclose(fit,truth,atol=1.e-12)
    assert stats['supported']==np.sum(cells!=0)
    assert stats['shared']==7


def test_correct_sign_and_flux_scale():
    v=pd.DataFrame(dict(flux=[50.,50.],alpha=[-.7,-.6],odd=[1.,2.],area=['south','north']))
    g=np.array([0,1])
    cal={k:np.full(5,-.05) for k in ['sumss','paired','peak','compact','bright']}
    cal['nvss']=np.full(5,.02)
    cal['difference']=cal['sumss']-cal['nvss']
    x=h.design(v,g,cal)
    np.testing.assert_allclose(x['sumss'][:,3]-x['raw'][:,3],np.array([.05,-.05])/h.d.RATIO)
    np.testing.assert_allclose(x['both'][:,1],[.02,-.02])
    np.testing.assert_allclose(x['both'][:,3],x['difference'][:,3])
    np.testing.assert_allclose(x['joint'][:,3]-x['phase'][:,3],x['sumss'][:,3]-x['raw'][:,3])


def test_opposite_strip_forecasts_and_same_fold_exclusion():
    rng=np.random.default_rng(293681)
    n=800
    north=np.arange(n)%2==0
    fold=(np.arange(n)//2)%5
    y=rng.integers(0,2,n).astype(float)
    v=pd.DataFrame(dict(flux=rng.uniform(20.,90.,n),alpha=rng.normal(size=n),
                 odd=rng.normal(size=n),area=np.where(north,'north','south')))
    cal={k:np.zeros(5) for k in ['sumss','paired','peak','compact','bright','difference','nvss']}
    x=h.design(v,fold,cal)
    eta=h.forecast(x,north,fold,y)
    diff=h.score(eta,y)[:,:,0]
    np.testing.assert_array_equal(diff[[0,1,2,-1]],0.)
    y[(~north)&(fold==2)]=1.
    alt=h.forecast(x,north,fold,y)
    test=north&(fold==2)
    np.testing.assert_allclose(alt[-1,test],eta[-1,test],atol=1.e-12)
    assert abs(alt[0,test]-eta[0,test]).max()>.05
