import numpy as np
import pytest
from actx import magnitude_shift_data as ms


def mock():
    rng=np.random.default_rng(15628)
    n=823
    q=rng.normal(size=n)
    h=rng.integers(0,7,n)
    valid=rng.random((n,len(ms.sky.RA)))<.9
    valid[:,0]=True
    strict=valid&(rng.random(valid.shape)<.68)
    z=np.broadcast_to(q[:,None,None,None],(*valid.shape,ms.NR,ms.NF)).copy()
    nuisance=3.*(q>0)+h+.32*np.floor(abs(q)/.2)
    z[:,0]*=2.76
    z[:,1:]*=-.695
    z+=nuisance[:,None,None,None]
    z[~valid]=np.nan
    return q,h,z,valid,strict


def test_rematch():
    q,h,z,valid,strict=mock()
    data=ms.reduce_cell(q,h,.2,z,valid,strict,True)
    slope=data['total']/data['den'][...,None,None,None]
    np.testing.assert_allclose(slope[:,:,0],2.76,atol=1.e-12)
    np.testing.assert_allclose(slope[:,:,1],-.695,atol=1.e-12)
    for m,mask in enumerate([valid,strict]):
        for j,(start,end,minimum) in enumerate([(1,11,4),(11,33,6)]):
            check=(mask[:,0]&(mask[:,start:end].sum(axis=1)>=minimum)).sum()
            assert data['count'][m,j-2,0]==check
    assert (data['count'].max(axis=1)[:,0]<=len(q)).all()


def test_invalid_support():
    q,h,z,valid,strict=mock()
    z[3,0,1,2]=np.nan
    with pytest.raises(ValueError):
        ms.reduce_cell(q,h,.2,z,valid,strict)
