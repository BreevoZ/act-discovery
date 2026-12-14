import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy import units as u
from actx import radio_direct as a


def test_angular_positions():
    x=np.array([0.,180.,41.,279.])
    y=np.array([-60.,-59.,-15.,5.])
    t=SkyCoord(x,y,unit='deg')
    goal=t[:,None].directional_offset_by([270,0,90,180]*u.deg,12*u.arcmin)
    h=SkyCoord(*a.b.positions(x,y),unit='deg')
    assert t.separation(h[:,0]).arcsec.max()<1.e-8
    assert goal.separation(h[:,1:]).arcsec.max()<1.e-7


def test_s_and_i_selection_and_controls():
    # F, three S radii and three I radii.
    bits=np.array([255,127,63,39,7,3,1,0],np.uint8)
    np.testing.assert_equal(np.flatnonzero(a.b.clear(bits)),[0,1,2,3])
    np.testing.assert_equal(np.flatnonzero(a.b.clear(bits,1)),[0,1])
    np.testing.assert_equal(np.flatnonzero(a.b.clear(bits,2)),[0])
    data=dict(channel=np.array([[255,39,39,3,7],[39,255,3,0,1],[255,127,127,127,127],
                                [3,255,255,255,255]],np.uint8))
    ok,v=a.selection(data)
    np.testing.assert_equal(ok,[True,False,True,False])
    ok,v=a.selection(data,1)
    np.testing.assert_equal(ok,[False,False,True,False])


def test_measurement_and_block_error_with_varying_coverage():
    rng=np.random.default_rng(6143)
    field=rng.normal(size=(315,5,4,3))
    cell=rng.integers(0,12,len(field))
    v=rng.random((len(field),4))>.4
    v[:,2]=True
    y=a.matched(field,v)
    measured=np.stack([t[0]-t[1:][k].mean(axis=0) for t,k in zip(field,v,strict=True)])
    np.testing.assert_allclose(y[:,2],measured,atol=1.e-14)
    z=field[:,1:]
    z[~v]=1.e12
    np.testing.assert_allclose(a.matched(field,v),y)
    x=np.ones(len(field))
    rows,_=a.profile('south','low',cell,y,x,x,x)
    target=next(q for q in rows if q['map']=='tsznull' and q['radius']==2.1)
    loo=np.array([measured[cell!=k,1,1].mean() for k in np.unique(cell)])
    np.testing.assert_allclose(target['value'],measured[:,1,1].mean())
    np.testing.assert_allclose(target['se'],np.sqrt(11.)*loo.std())
    with pytest.raises(ValueError):
        a.matched(field,v&False)


def test_flux_labels_nonoverlap_and_thresholds():
    x=np.array([1.,4.999,5.,10.,19.,20.,49.9,50.,100.,200.,500.,1000.,1300.])
    parts=np.stack([k for name,k in a.bands(x)])
    np.testing.assert_equal(parts.sum(axis=0),1)
    np.testing.assert_equal(parts[0],x<5.)
    np.testing.assert_equal(parts[4:].any(axis=0),x>=50.)
