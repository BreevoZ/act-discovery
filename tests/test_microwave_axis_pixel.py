import numpy as np
import pytest
from actx import microwave_axis_pixel as m


class Uniform:
    def __init__(self,value):
        self.value=value

    def __getitem__(self,idx):
        return np.full(len(idx[0]),self.value)


def test_shared_site_and_rejected_labels():
    x=np.array([43199,0,4,4,21600,21599])
    y=np.array([22,22,321,320,7561,7561])
    z,axis,s=m.common(x,y)
    np.testing.assert_equal(z[::2],z[1::2])
    np.testing.assert_equal(z[0],[0.,22.5])
    np.testing.assert_equal(axis,[0,0,1,1,0,0])
    np.testing.assert_equal(s,[-1,1,1,-1,1,-1])
    for a in [0,1]:
        with pytest.raises(ValueError):
            m.common(np.array([a]),np.array([a]))


def test_exact_meridian_boundaries_and_zero_dipole():
    site=np.array([[0.,7561.5],[1.5,7560.],[0.,100.5],[21601.5,1191.]])
    masks=[Uniform(1.),Uniform(128),Uniform(128)]
    z,valid,count,edge=m.fit(site,masks,[Uniform(1.)]*4)
    assert valid.all() and (count>=50).all()
    np.testing.assert_equal(edge[[0,2]],np.full((2,4),2))
    np.testing.assert_equal(edge[[1,3]],np.zeros((2,4)))
    np.testing.assert_allclose(z[:,:,:,1:],0.,atol=1.e-8)
    r,w,n,lat,v,u=m.positions(site,True,40,19)
    keep=(r>=4.)&(r<8.)
    for i in range(len(site)):
        for j in range(4):
            sel=keep[i]&(r[i]>=4+j)&(r[i]<5+j)
            assert sel.sum()==count[i,j]
    masks[1]=Uniform(129)
    z,valid,count,edge=m.fit(site,masks,[Uniform(1.)]*4)
    assert not valid.any() and not z.any()
