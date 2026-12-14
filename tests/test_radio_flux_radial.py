import numpy as np
from actx import radio_flux_radial as r


def test_outer_pairs_partition():
    rng=np.random.default_rng(17754)
    n=1000
    v=r.pd.DataFrame(dict(field=np.arange(n)//4,ra=10.*(np.arange(n)//80),dec=np.full(n,-14.),
          rad=rng.uniform(0.,90.,n),act=rng.choice([-4,5],n),flux=rng.uniform(0.,50.,n),
          slot=np.arange(n)%4,sgn=np.where(np.arange(n)%4==0,1.,-.125)))
    w=r.sideband(v)
    parts=r.components(v,w['offset'])
    np.testing.assert_allclose(sum(parts.values()),r.paired(v,w['offset']))
    np.testing.assert_allclose(w['offset']-w['background'],w['difference'])
    assert np.max(abs(w['local'][v.slot!=0]))==0.
    assert np.isclose(r.area(40.)/(r.area(90.)-r.area(60.)),16./45.)
