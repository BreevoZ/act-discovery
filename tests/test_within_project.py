import numpy as np
import pytest
from actx import within_project as p


def test_scatter_deletions_match_direct_normal_equations():
    rng=np.random.default_rng(10465)
    n=205
    cell=rng.integers(60,size=n)
    cell[:5]=[60,60,61,62,62]
    region=rng.integers(11,size=n)
    region[:5]=[0,0,1,1,2]
    x=rng.normal(size=(n,6))*[1.,1.,.2,3.,.05,10.]
    y=rng.normal(size=(n,3))+x[:,:3]
    m=p.fit(cell,x,y)
    ids,num,h,*_=m.blocks(region)
    for group,nr,row in zip(ids,num,h,strict=True):
        keep=region!=group
        assert nr==(~keep).sum()
        _,j=np.unique(cell[keep],return_inverse=True)
        design=np.column_stack([x[keep],np.eye(j.max()+1)[j]])
        exact=np.linalg.lstsq(design,y[keep],rcond=None)[0][0]
        np.testing.assert_allclose(row,exact,atol=1.e-10)
    # Arbitrary cell-specific shifts of both design and response must cancel.
    u=np.random.default_rng(71).normal(size=(63,9))[cell]
    z=p.fit(cell,x+u[:,:6],y+u[:,6:])
    np.testing.assert_allclose(h,z.blocks(region)[2],atol=1.e-11)
    assert m.weight[2]==0.


def test_one_column_and_rank_failure():
    x=np.arange(8.)[:,None]
    code=np.repeat([0,2,4,6],2)
    y=3.*x+code[:,None]
    m=p.fit(code,x,y)
    np.testing.assert_allclose(m.value,3.)
    np.testing.assert_allclose(m.blocks(code)[2],3.)
    with pytest.raises(p.Unsupported):
        p.fit(code,np.c_[x,x],y)
    with pytest.raises(p.Unsupported):
        p.fit(x[:,0],x,y)
    # Only one cell carries conditional predictor variation.
    x[2:]=0.
    with pytest.raises(p.Unsupported):
        p.fit(code,x,y).blocks(code)
