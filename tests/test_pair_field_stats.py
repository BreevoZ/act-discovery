import numpy as np
import pandas as pd
import pytest
from actx import pair_field_stats as s


def test_linear_windows():
    rng=np.random.default_rng(757)
    data=rng.normal(size=(13,5,2,2,8,3,3))
    full=(data.mean(axis=0),data-data.mean(axis=0),data)
    short=tuple(np.stack([x[...,0,0:1,:,:,:,:]+x[...,1,0:1,:,:,:,:],
                 x[...,4,0:1,:,:,:,:]],axis=int(i!=0)) for i,x in enumerate(full))
    for key in s.MAIN:
        for a,b in zip(s.mode(full,key),s.mode(short,key)):
            np.testing.assert_allclose(a,b,atol=1.e-13)
    np.testing.assert_allclose(s.mode(full,'r24_48',1)[2],data[:,2,1])
    with pytest.raises(ValueError):
        s.mode(short,'r24_48')


def test_account():
    x=np.arange(6*4).reshape(4,6)
    z={'n':x}
    np.testing.assert_array_equal(s.select(z,'high','n'),x[:,0]-x[:,4])
    np.testing.assert_array_equal(s.select(z,'deep','n'),x[:,-1])


def test_families():
    rng=np.random.default_rng(8526)
    entries=[]
    for w,o in s.a.GEO:
        for field in s.p.FIELDS:
            for k in s.MAIN:
                for f in s.p.FILTERS:
                    entries.append(dict(width=w,offset=o,test='trace',kernel='quadratic',
                          field=field,window=k,filter=f,one=rng.random(),two=rng.random()))
    t=pd.DataFrame(entries)
    s.adjust(t)
    assert len(t[t.family=='controls'])==len(s.a.GEO)*16
    assert len(t[t.family=='clusters'])==len(s.a.GEO)*4
    assert len(t[t.family=='maps'])==len(s.a.GEO)*8
    assert t.adjusted.dropna().between(0.,1.).all()
    with pytest.raises(ValueError):
        s.adjust(t[t.field!='T'].copy())
