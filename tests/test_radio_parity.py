import numpy as np
import pytest
from actx import radio_parity as h


@pytest.mark.parametrize('metric',h.b.p.TRANSFORM)
def test_angle_reflection_and_period(metric):
    rng=np.random.default_rng(991156)
    ra=rng.uniform(0.,360.,600)
    dec=rng.uniform(-40.,-30.,600)
    x,y,j=h.b.template(ra,dec,metric)
    u,v,k=h.b.template((h.b.p.PERIOD-ra)%360.,dec,metric)
    np.testing.assert_allclose(x,-u,atol=1.e-10)
    np.testing.assert_allclose(y,v,atol=1.e-10)
    np.testing.assert_equal(j,k)
    u,v,_=h.b.template(np.zeros_like(ra),dec,metric)
    np.testing.assert_allclose(u,0.,atol=1.e-10)


def test_fixed_flux_and_sky_exclusions():
    f=np.array([18.,45.,29.999,30.,80.,50.])
    v=dict(n_lat=np.array([21.,21.,20.,20.,12.,22.]),n_ra=f,n_dec=np.full(6,-30.2),
          n_flux=f,s_flux=np.full(6,30.),sep=np.array([15.,10.,3.,6.,3.,2.]),
          n_near=np.array([92.,200.,230.,100.,100.,84.]),s_near=np.full(6,204.))
    for key,j in zip(h.b.SETS,[1,0,3,2],strict=True):
        np.testing.assert_equal(h.b.positions(v,key),[j])


def test_injected_odd_term_even_trend_and_arbitrary_block():
    rng=np.random.default_rng(333)
    n=1800
    ra=rng.uniform(0.,360.,n)
    dec=rng.uniform(-40.,-30.,n)
    x,e,row=h.b.template(ra,dec)
    u=rng.normal(size=n)
    labels=h.s.region(ra)*100+np.floor(dec*2)
    y=.123*x+.18*e+u+u*u+(labels%13)
    z=.23*x-.24*e-1.8*u
    tab=h.b.Table(np.arange(n),ra,dec,row,labels,np.column_stack([x,e,u,u*u]),
        np.column_stack([y,z,z-y]),['alpha','peak','size'])
    fit=h.estimate(tab,(12,6))
    np.testing.assert_allclose(fit.delete[:,0],.123,atol=1.e-10)
    np.testing.assert_allclose(fit.value,[.123,.23,.107],atol=1.e-10)
    t={'main':[],'grid':[],'delete':[]}
    h.analyze(tab,'lower','main',t)
    assert sum(k['primary'] for k in t['main'])==2
