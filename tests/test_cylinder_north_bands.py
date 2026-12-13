import numpy as np
import pandas as pd
import pytest
from actx import cylinder_north_bands as m


@pytest.mark.parametrize('unit',[False,True])
def test_repeated_and_shared_labels(unit):
    i=np.array([0,1,1,3,2,2])
    j=np.array([72,72,12,12,12,8])
    k=np.array([0,2,9,8,4,5])
    y,v,inv,count=m.contributions(4,i,j,k,unit)
    np.testing.assert_equal(count,[1,3,2])
    x=np.array([.4,.1,-.22,.34])
    deletion=x@y-m.group_sum(x[i,None]*v,j)
    for h,key in enumerate(np.unique(j)):
        z=j!=key
        repeat=m.contributions(4,i[z],j[z],k[z],unit)
        np.testing.assert_allclose(deletion[h],x@repeat[0],atol=1.e-12)
    with pytest.raises(ValueError):
        m.rows(np.array([10]))


def test_spherical_annulus_limits():
    tab=pd.DataFrame(dict(ra=[0.,45.],dec=[0.,0.],chi=[1500.,1500.]))
    xyz=m.c.points(np.array([359.96,.06,.13,.5]),np.zeros(4))
    ref=m.cx.xr.Sources(xyz,*[np.ones(4) for _ in range(3)])
    i,j,k=m.sources(tab,ref)
    np.testing.assert_array_equal(i,[0,0])
    np.testing.assert_array_equal(j,[1,2])
    np.testing.assert_array_equal(k,[0,0])
