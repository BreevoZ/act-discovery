import numpy as np
from actx import astrometry_synthetic as m


def test_round_and_floor_bias():
    rng=np.random.default_rng(387)
    lat=np.full(16000,3.)
    for method,shift in [('round',0.),('floor',.5),('continuous',0.)]:
        z=m.render(lat,0.,method,rng)
        a=m.compute(z,shift,60.)
        assert abs(a['mw'])<.35 and abs(a['mn'])<.35
        assert a['single']==len(lat)==a['hits']
        if method=='floor':
            b=m.compute(z,0.,60.)
            assert abs(b['mw']-15.)<.35 and abs(b['mn']-15.)<.35


def test_orientation_independent_of_true_positions():
    rng=np.random.default_rng(6507)
    z=m.independent(rng.uniform(-55.,15.,50000),rng)
    v=m.compute(z,.5,40.)
    assert abs(v['narrow'])<6.
    assert abs(v['total_gain'])<8.
