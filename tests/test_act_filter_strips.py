import numpy as np
from astropy.coordinates import SkyCoord
from actx import act_filter_strips as z


def test_strips_coordinates():
    for area in z.DEC:
        for direction in z.DIRECTIONS:
            u,v,clean,step=z.strips(area,direction,512)
            i=slice(None,None,211)
            coords=SkyCoord((21600-u[i])%43200/120.,(v[i]-7559.5)/120.,unit='deg')
            np.testing.assert_array_equal(clean[i],(abs(coords.galactic.b.deg)>20.).all(axis=1))
            ang=coords[:,0].separation(coords[:,1]).rad
            np.testing.assert_allclose(ang,step[i],rtol=1.e-8)


def test_density_energy_and_leakage():
    rng=np.random.default_rng(512)
    v=rng.normal(size=(20,512))
    delta=np.full(len(v),z.im.STEP)
    tab,p=z.spectrum(v+3.,delta,8)
    w=np.sin((np.arange(512)+.5)*np.pi/512)**8
    y=v-(v@w/w.sum())[:,None]
    np.testing.assert_allclose(p.sum(axis=1)/(delta*512),((y*w)**2).sum(axis=1)/(w@w))
    np.testing.assert_allclose(z.spectrum(v,delta,8)[0],tab,atol=1.e-14)
    for mode in [45.,45.333]:
        x=np.cos(2.*np.pi*mode*np.arange(512)/512.)
        _,raw=z.spectrum(x[None],delta[:1],8)
        assert raw.argmax() in [45,46]
        assert raw[0,65:].sum()<1.e-13*raw.sum()
