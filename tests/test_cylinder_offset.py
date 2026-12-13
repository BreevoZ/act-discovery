import numpy as np
import pandas as pd
import pytest
from scipy.spatial import cKDTree
from actx import cylinder_offset as d


def test_uneven_opposite_pairs_and_quadratic():
    ra=d.OFFSET.astype(float)
    field=np.broadcast_to((.17+ra**2*.02-ra*.012)[None,:,None],(4,11,2)).copy()
    flag=np.ones((4,11),bool)
    flag[1,5:]=False
    flag[2,0]=False
    flag[3,[3,7,10]]=False
    field[~flag]=np.nan
    take,y,n=d.paired(flag,field)
    np.testing.assert_array_equal(take,[True,False,False,True])
    assert n==7
    np.testing.assert_allclose(y[:,0],.17)
    np.testing.assert_allclose(y[:,3],.17)
    np.testing.assert_allclose(y[1,1],.17+.02*(18.**2+36.**2)/2.)
    np.testing.assert_allclose(y[1,2],-.012*27.)
    assert d.paired(flag[1:3],field[1:3])[2]==0
    with pytest.raises(ValueError):
        d.paired(flag[:,:10],field[:,:10])


def test_displaced_catalog_ra_wrap_and_clearance():
    tab=pd.DataFrame(dict(ra=[.1,0.,22.],dec=[0.,0.,0.]))
    xyz=d.c.points(np.array([359.8]),np.array([0.]))
    flag=np.ones((3,11),bool)
    flag[2,4]=False
    hit,clear=d.angular(cKDTree(xyz),tab,flag)
    assert hit[0,1]==1. and hit[0,0]==0.
    assert hit[1,1]==0. and not clear[1,1]
    assert not clear[0,0] and clear[0,2]
    assert not clear[2,4] and np.isnan(hit[2,4])
    assert (clear&~flag).sum()==0


def test_shared_center_contrasts():
    from actx import cylinder_offset_stats as s
    rng=np.random.default_rng(2384)
    p=rng.uniform(.7,1.4,size=(9,2))
    p[:,1]*=.3
    y=rng.normal(size=(9,2,4,5))
    p[0,1]=0.
    y[0,1]=0.
    parent,b,u,loo=s.matrices(p,y)
    np.testing.assert_allclose(b[-1],b[0]-parent)
    np.testing.assert_allclose(b[4],b[0]-b[1])
    np.testing.assert_allclose(b[5],b[0]-b[3])
    np.testing.assert_allclose(u.sum(axis=0),0.,atol=1.e-12)
    for g in range(9):
        use=np.arange(9)!=g
        np.testing.assert_allclose(loo[g],s.matrices(p[use],y[use])[1])
