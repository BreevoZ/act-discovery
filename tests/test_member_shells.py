import numpy as np
import pandas as pd
import pytest
from actx import member_shells as m


def header():
    return dict(CRPIX1=21601.,CRPIX2=2400.5,CRVAL1=0.,CRVAL2=0.,
          NAXIS1=43200,NAXIS2=4800,
          CDELT1=-1./120.,CDELT2=1./120.,CTYPE1='RA---CAR',CTYPE2='DEC--CAR')


@pytest.mark.parametrize('x0',[-19,21578,8234,43059])
@pytest.mark.parametrize('y0',[0,2341,4750])
def test_angular(x0,y0):
    rng=np.random.default_rng(683)
    h=header()
    shape=(47,105)
    n=450
    x=rng.uniform(-249,327,n)
    y=rng.uniform(-189,269,n)
    x[:3]=[-4.1,110.9,55.83]
    y[:3]=[.5,4.9,-1.]
    sources=pd.DataFrame(dict(ra=(180.-(x+x0)/120.)%360.,dec=(y+y0-2399.5)/120.,
         z=rng.choice([.4001,.575,.75,.92,1.09],n),weight=rng.uniform(.22,4.,n)))
    patch=m.cell.Patch(None,None,(y0-2399.5)*m.cell.STEP,np.ones(shape),None,(y0,x0))
    catalog=m.Sources(h,sources)
    layer=catalog.select(patch)
    test=np.r_[[0,0,46,46],rng.integers(0,47,120)]
    col=np.r_[[0,104,0,104],rng.integers(0,105,120)]
    direct=catalog.brute(patch,col,test)
    val=np.concatenate([layer.band(0,14),layer.band(14,30),layer.band(44,3)])
    np.testing.assert_allclose(val[test,col],direct,atol=5.e-12)
    np.testing.assert_array_equal(layer.band(0,47),val)
    assert val.min()>=-5.e-12
    count=val.reshape(*shape,*m.SHAPE)[:,:,:,0]
    np.testing.assert_array_equal(count,np.rint(count))


def test_separate_radii():
    v=np.array([[21.,6.1,0.,1.],[21.,6.1,2.,3.]])
    layer=m.Layer.make(v,[[1.,3.],[2.,6.]],3,(15,45),-.12)
    a=layer.band(0,15).reshape(15,45,3,2)
    np.testing.assert_array_equal(a[6,21],[[1,0],[0,0],[3,0]])
    np.testing.assert_array_equal(a[6,24],[[0,1],[0,0],[3,0]])
    np.testing.assert_array_equal(a[6,29],[[0,0],[0,0],[0,3]])
    empty=m.Layer.make(np.empty((0,4)),[1.,2.],3,(15,45),-.12)
    assert not empty.band(0,15).any()


def test_sizes():
    v=np.ones((1,5))
    for a in [[.5,0.],[2.,1.],[np.nan]]:
        with pytest.raises(ValueError):
            m.Layer.make(v,a,3,(8,8),0.)
    with pytest.raises(ValueError):
        m.Layer.make(v,[3.],1,(8,8),0.)
    with pytest.raises(ValueError):
        m.Layer.make(v,[3.],2,(8,8),0.).band(4,6)
