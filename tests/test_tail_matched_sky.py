import numpy as np
import pytest
from actx import tail_matched_sky as m


def test_synthetic_car_orientation():
    maximum = 24
    rng = np.random.default_rng(711)
    n = (maximum+1)*(maximum+2)//2
    x = rng.normal(size=n)+1j*rng.normal(size=n)
    x[:maximum+1] = x[:maximum+1].real
    first = 5412
    field = m.synthesize(x,maximum,first,first+13)
    check = m.audit(field,x,maximum,first,direct=True)
    assert check[2] < 1.e-7 and check[4] < 1.e-7 and check[3] == 6
    with pytest.raises(ValueError):
        m.synthesize(x,maximum,1,0)


def test_simple_coverage():
    nside = 128
    hp = m.ducc0.healpix.Healpix_Base(nside,'RING')
    mask = np.ones(12*nside*nside,bool)
    loc = m.L.loc(np.array([359.9,5.,180.,90.]), np.zeros(4))
    near = m.L.loc(np.array([.1]),np.zeros(1))
    mask[hp.ang2pix(near)] = False
    k = m.full_caps(mask,loc,.02,nside)
    np.testing.assert_array_equal(k,[False,True,True,True])
    # Independent enumeration of all pixel centers, with the same sufficient bound.
    v = hp.pix2vec(np.arange(len(mask)))
    for r,ok in zip(m.ducc0.healpix.ang2vec(loc),k):
        assert mask[(v@r)>=np.cos(.02+hp.max_pixrad())].all()==ok
    with pytest.raises(ValueError):
        m.full_caps(mask,loc,.02,256)


def test_unknown_reconstruction():
    with pytest.raises(ValueError):
        m.coeff({}, 'bad')
