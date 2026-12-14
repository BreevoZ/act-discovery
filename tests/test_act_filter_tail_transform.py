import numpy as np
import pytest
from actx import act_filter_tail_transform as m


def test_pair_accumulator_against_legendre_and_harmonic():
    rng=np.random.default_rng(124031)
    for n in [9,131,302]:
        loc=m.k.w.loc(rng.uniform(0.,360.,n),rng.uniform(-89.,89.,n))
        y=rng.normal(size=(n,4))
        loc[-1]=loc[0]
        loc[-2]=[np.pi-loc[0,0],(loc[0,1]+np.pi)%(2.*np.pi)]
        p,err,diag,ncells=m.transform(loc,y,256)
        assert len(p)==256 and err.max()<1.e-12
        np.testing.assert_array_equal(m.transform(loc,y,256,threads=1)[0],p)
        sel=[0,1,3,34,156,255]
        for j in [0,2]:
            z=m.k.direct(loc,y[:,j:j+2],sel)
            g=m.k.gram(loc,y[:,j:j+2],limit=255,threads=1)
            np.testing.assert_allclose(p[:,j:j+2],g[:-1,:2],atol=1.e-9,rtol=1.e-9)
            np.testing.assert_allclose(p[sel,j:j+2],z[:,:2],atol=1.e-8,rtol=1.e-9)


def test_high_degree_tight_and_antipodal_pairs():
    L=m.k.w.loc(np.array([0.,.00001,90.,179.99999,180.]),np.zeros(5))
    w=np.arange(20).reshape(-1,4)-10.
    p,err,diag,n=m.transform(L,w,4200)
    ix=[14,234,958,3044,4099]
    ref=m.k.direct(L,w[:,:2],ix)
    np.testing.assert_allclose(p[ix,:2],ref[:,:2],atol=5.e-7,rtol=5.e-8)
    with pytest.raises(ValueError):
        m.transform(L,w[:,:2],4200)
    with pytest.raises(ValueError):
        m.radial_grid(2,200,4.)
