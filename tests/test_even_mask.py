import numpy as np
import pytest
from actx import even_mask as m


def unit(a,b):
    a,b=np.deg2rad(a),np.deg2rad(b)
    return np.column_stack([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)])


def test_rigid_rotation_and_seam():
    ra=np.array([0.,.05,359.99,36.,183.,240.])
    dec=np.array([0.,-52.,61.,89.,-87.,18.])
    x=unit(ra,dec)
    for phi in [0.,47.,90.,172.5,180.]:
        triad=[x]
        orig=[x]
        for r in [-60,18,60]:
            lon,lat=m.rotate(ra,dec,r,phi)
            triad.append(unit(lon,lat))
            orig.append(unit(ra+r/60.,dec))
            if r==60 and phi==90.:
                assert np.isclose(lat[0],1.)
        a,b=(np.stack(q).transpose(1,0,2) for q in [triad,orig])
        np.testing.assert_allclose(a@a.transpose(0,2,1),b@b.transpose(0,2,1),atol=1.e-11)
        if phi==0.:
            np.testing.assert_allclose(a,b,atol=1.e-10)


def test_near_eligibility_and_round_trip():
    rng=np.random.default_rng(655)
    v=rng.random((9001,33))<.8
    v[:,0]=True
    q=m.eligibility(v[:,1:11])
    np.testing.assert_array_equal(q,m.off.select(v,'near')[0])
    u=np.column_stack([q,q&v[:,13]])
    b=m.bits(u)
    np.testing.assert_array_equal(m.decode(b,len(v)),u)
    b[-1,-1]|=1
    with pytest.raises(ValueError):
        m.decode(b,len(v))
