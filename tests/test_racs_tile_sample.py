from itertools import combinations
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from actx import racs_tile_sample as a


def test_direct_edge_set_and_reversed_phase():
    w=pd.DataFrame(dict(ra=[359.97,359.85,.26,.88,5.,4.99,55.],dec=[-42.,-42.,-42.1,-41.9,-40.,-41.,-50.]))
    x=SkyCoord(w.ra,w.dec,unit='deg')
    p=a.pairs(w)
    ref={(i,j) for i,j in combinations(range(len(w)),2) if .2<=x[i].separation(x[j]).deg<1.2}
    assert set(zip(p.i,p.j,strict=True))==ref
    assert (0,2) in ref and (0,1) not in ref
    a.check(w,p)
    z=np.exp(2.j*np.arange(len(w)))
    y=p.directed().relative(z)
    np.testing.assert_allclose(y[:len(ref)],y[len(ref):].conj(),atol=1.e-12)


def test_primary_limits_with_faint_flux_cut():
    w=pd.DataFrame(dict(flux=[10.,9.,14.99,15.,11.,11.,11.,12.],ratio=[1.]*7+[1.12],
        near=[95.]*4+[90.]+[120.]*3,n=[1]*5+[2,1,1],lat=[25.]*6+[20.,25.],dec=[-55.]*8))
    assert list(a.select(w,'main').flux)==[10.,14.99]
    assert list(a.select(w,'wide').flux)==[12.]
