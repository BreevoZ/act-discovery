import numpy as np
import pytest
from actx import exclusion_cover as z,exclusion_decode as d


def test_exact():
    rng=np.random.default_rng(3719)
    subsets=np.arange(1024)[:,None]>>np.arange(10)&1
    seen=0
    for _ in range(400):
        a=rng.random((13,10))<rng.uniform(.2,.8)
        if np.any(a.sum(axis=1)==0):
            continue
        ref=(subsets@a.T>0).all(axis=1)
        chosen,counts=z.solve(a)
        assert len(chosen)==subsets[ref].sum(axis=1).min()
        seen+=counts['branches']
    assert seen>10


def test_factor_and_tie():
    tri=np.ones((3,3),bool)^np.eye(3,dtype=bool)
    mat=np.kron(np.eye(12,dtype=bool),tri)
    cols,info=z.solve(mat)
    assert len(cols)==24 and info['splits']==1
    with pytest.raises(ValueError):
        z.solve(np.zeros((1,3),bool))


def test_codec():
    codes=np.array([201*d.NX,2*d.STRIDE+900*d.NX+30],dtype='<u4')
    n,y,x=d.unpack(codes)
    np.testing.assert_array_equal(n,[3,10])
    np.testing.assert_array_equal(y,[201,900])
    np.testing.assert_array_equal(x,[0,30])
    for err in [codes[::-1],np.repeat(codes,2),codes.astype(float),np.zeros(1,dtype='<u4')]:
        with pytest.raises(ValueError):
            d.unpack(err)
