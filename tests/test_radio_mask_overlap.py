import numpy as np
import pytest
from actx import radio_mask_overlap as m


def test_native_pixel_seams_and_circles_without_common_pixel():
    x=np.array([0,21599,0,0,43200,2])
    y=np.full(len(x),7560)
    # Along a meridian, 2.97' gives a furthest pixel 2.5' away.
    ra=np.array([179.999,.5/60.,180.,180.,-179.999,-180.])
    dec=np.array([0.,0.,6.19,6.23,0.,0.])/60.
    np.testing.assert_equal(m.raster(x,y,ra,dec,True),[1,1,1,0,1,1])


def test_island_matches_are_position_specific():
    p=np.array([0,0,0,1,2,2,3])
    k=np.array([1,1,2,1,3,3,8])
    r=np.array([20,51,130,55,18,44,30])
    hit=m.Hits(p,k,r,r,np.arange(len(p))!=6,np.zeros(len(p),bool),5,10)
    z=m.parts(hit,'main')
    np.testing.assert_equal(z['fail'],[1,1,1,1,0])
    np.testing.assert_equal(z['found'],[1,0,1,1,0])
    np.testing.assert_equal(z['background'],[1,1,1,0,0])
    np.testing.assert_equal(z['overlap'],[1,0,1,0,0])
    np.testing.assert_equal(m.parts(hit,'island')['background'],[1,1,0,0,0])
    np.testing.assert_equal(m.parts(hit,'retain')['unique'],[0,0,0,0,0])
    np.testing.assert_equal(m.parts(hit,'larger')['unique'],[0,1,1,1,0])


def test_chance_omits_own_slot_and_anchor():
    good=np.array([[True,True,True,True,False],[True,True,False,True,False]])
    fail=np.array([[True,True,True,False,False],[False,True,False,False,False]])
    val=m.chance(fail,fail,good)
    np.testing.assert_allclose(val,[[1/3,.5,.5,0.,0.],[0.,1.,0.,0.,0.]])
    with pytest.raises(ValueError):
        m.chance(fail,fail,~good)
