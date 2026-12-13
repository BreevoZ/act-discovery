import numpy as np
import pandas as pd
import pytest
from actx import pair_reference as r


def test_matched():
    u=np.array([1,2,3,4,5,5,1,4,4]*40)
    v=np.array([1,1,2,2,3,3,3,4]*33)
    w,tab=r.depth_weights(u,v)
    np.testing.assert_allclose(w.sum(axis=0),[len(u),len(u),len(v)])
    np.testing.assert_allclose(tab[:,2].sum(),len(u))
    assert tab[5,0]==80 and tab[5,1]==0 and len(set(w[:,0]))==4
    with pytest.raises(ValueError):
        r.depth_weights(u,np.array([],int))
    a=pd.DataFrame(dict(tile=[1,12,3,14],kind=[21,12,3,34]))
    np.testing.assert_array_equal(r.classes(a),[1,2,4,5])


def test_collected():
    rng=np.random.default_rng(671)
    n=40
    a=pd.DataFrame(dict(block=np.arange(n)%2,tile=np.ones(n,int),kind=np.ones(n,int)))
    b=pd.DataFrame(dict(block=(np.arange(n)%2)*3,ra=rng.uniform(1.,1.11,n),
                        dec=rng.uniform(2.,2.13,n),level=np.zeros(n,int)))
    with pytest.raises(ValueError):
        r.collect(a,b)
    b['block']=np.arange(n)%2
    z=r.collect(a,b)
    for k in ('angular','pairs'):
        for i in [1,2]:
            np.testing.assert_allclose(z[k][:,0],z[k][:,i])
    assert np.all(z['count'][:,0]>0)
    np.testing.assert_allclose(z['count'][:,0],z['count'][:,2])


def test_archive(tmp_path):
    p=tmp_path/'geometry.npz'
    a=r.cached(p,'a',lambda:dict(t=np.arange(4)))
    b=r.cached(p,'a',lambda:1/0)
    np.testing.assert_array_equal(a['t'],b['t'])
    with pytest.raises(ValueError):
        r.cached(p,'wrong',lambda:1/0)
    np.savez(p,version='a',digest='bad',t=a['t'])
    with pytest.raises(ValueError):
        r.cached(p,'a',lambda:1/0)
